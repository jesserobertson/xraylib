//! Fluorescence cross sections from jump factors, and from Kissel's partial
//! photoionisation cross sections with or without cascades.

use crate::atomic::*;
use crate::attenuation::{barns, cs_compt, cs_photo, cs_rayl};
use crate::constants::AVOGADRO;
use crate::layout::{CASCADE_SOURCES, SHELLS, SHELLS_KISSEL};
use crate::tables::tables;
use crate::{CosterKronig, Error, Line, Result, Shell};

/// Fluorescence cross section of a whole shell, K to L3, from jump factors (cm²/g).
pub fn cs_fluor_shell(z: u32, shell: Shell, energy: f64) -> Result<f64> {
    element(z)?;
    positive_energy(energy)?;
    if shell > Shell::L3 {
        return Err(Error::InvalidShell);
    }
    let factor = jump_fraction(z, shell, energy)?;
    if factor == 0.0 {
        return Ok(0.0);
    }
    Ok(cs_photo(z, energy)? * factor)
}

/// Photons emitted from `shell` per photoelectric absorption.
/// See Brunetti et al. 2004, Spectrochim. Acta B 59, 1725.
fn jump_fraction(z: u32, shell: Shell, energy: f64) -> Result<f64> {
    let above = |s| edge_energy(z, s).is_ok_and(|edge| energy > edge);
    let jump = |s| jump_factor(z, s).map_err(|_| Error::UnavailableJumpFactor);
    let fluorescence = || fluor_yield(z, shell).map_err(|_| Error::UnavailableFluorYield);
    let ck = |t| coster_kronig(z, t).unwrap_or(0.0);

    if shell == Shell::K {
        if energy <= edge_energy(z, Shell::K)? {
            return Err(Error::BelowEdge);
        }
        let j = jump(Shell::K)?;
        return Ok((j - 1.0) / j * fluorescence()?);
    }

    // The fraction of absorptions that reach the L shells.
    let mut left = if above(Shell::K) { 1.0 / jump(Shell::K)? } else { 1.0 };
    // The fraction that ionises each of L1, L2 and L3, up to the shell asked for.
    let mut ionised = [0.0; 3];
    let subshells = [Shell::L1, Shell::L2, Shell::L3];
    let wanted = shell as usize - 1;
    let highest = subshells[..=wanted].iter().position(|s| above(*s)).ok_or(Error::BelowEdge)?;
    for i in highest..=wanted {
        let j = jump(subshells[i])?;
        ionised[i] = left * (j - 1.0) / j;
        left /= j;
    }
    let [l1, l2, l3] = ionised;
    let (f12, f23) = (ck(CosterKronig::F12), ck(CosterKronig::F23));
    let f13 = ck(CosterKronig::F13) + ck(CosterKronig::FP13);
    let needed = match shell {
        Shell::L2 => l1 == 0.0 || f12 > 0.0,
        Shell::L3 => {
            ((l1 == 0.0 && l2 == 0.0) || f23 > 0.0) && (l1 == 0.0 || (f13 > 0.0 && f12 > 0.0))
        }
        _ => true,
    };
    if !needed {
        return Err(Error::UnavailableCosterKronig);
    }
    let vacancies = match shell {
        Shell::L1 => l1,
        Shell::L2 => l2 + l1 * f12,
        _ => l3 + l2 * f23 + l1 * (f13 + f12 * f23),
    };
    Ok(vacancies * fluorescence()?)
}

/// Fluorescence cross section of a K or L line, from jump factors (cm²/g).
///
/// [`cs_fluor_line_kissel`] also covers M lines and includes cascades.
pub fn cs_fluor_line(z: u32, line: Line, energy: f64) -> Result<f64> {
    element(z)?;
    positive_energy(energy)?;
    if line == Line::LB {
        return sum_lb(|line| cs_fluor_line(z, line, energy));
    }
    match line.fluorescing_shell() {
        Some(shell) if shell <= Shell::L3 => {
            Ok(rad_rate(z, line)? * cs_fluor_shell(z, shell, energy)?)
        }
        _ => Err(Error::InvalidLine),
    }
}

/// Adds up the Lβ lines that are excited.
fn sum_lb(cs: impl Fn(Line) -> Result<f64>) -> Result<f64> {
    match LB_LINES.iter().filter_map(|(line, _)| cs(*line).ok()).sum() {
        0.0 => Err(Error::BelowEdge),
        sum => Ok(sum),
    }
}

/// [`cs_fluor_shell`] in barn/atom.
pub fn csb_fluor_shell(z: u32, shell: Shell, energy: f64) -> Result<f64> {
    barns(z, cs_fluor_shell(z, shell, energy)?)
}

/// [`cs_fluor_line`] in barn/atom.
pub fn csb_fluor_line(z: u32, line: Line, energy: f64) -> Result<f64> {
    barns(z, cs_fluor_line(z, line, energy)?)
}

/// Number of electrons in a shell, according to Kissel.
pub fn electron_config(z: u32, shell: Shell) -> Result<f64> {
    match tables().kissel[element(z)?].electrons[shell as usize] {
        n if n > 0.0 => Ok(n),
        _ => Err(Error::InvalidShell),
    }
}

/// The energy above which a shell takes part in photoionisation.
///
/// xraylib 4.3.0 has no edges for the Q shells and reads past the end of its table for them,
/// which finds an edge of the next element. This does the same. See the README.
fn ionisation_threshold(z: usize, shell: usize) -> f64 {
    let edges = &tables().edge;
    if shell < SHELLS {
        edges.get(z, shell)
    } else {
        edges.get(z + 1, shell - SHELLS)
    }
}

/// Kissel photoionisation cross section of a shell, per electron (barn/electron).
pub fn csb_photo_partial(z: u32, shell: Shell, energy: f64) -> Result<f64> {
    let z = element(z)?;
    let shell = shell as usize;
    positive_energy(energy)?;
    let kissel = &tables().kissel[z];
    if kissel.electrons[shell] < 1e-6 {
        return Err(Error::InvalidShell);
    }
    let threshold = ionisation_threshold(z, shell);
    if threshold <= 0.0 {
        return Err(Error::InvalidShell);
    }
    if threshold > energy {
        return Err(Error::BelowEdge);
    }
    let spline = &kissel.shells[shell];
    let ln_energy = energy.ln();
    let &[x0, x1, ..] = spline.x.as_slice() else {
        return Err(Error::InvalidShell);
    };
    let ln_cs = if ln_energy < x0 {
        // Kissel's edge can lie above ours: extrapolate, with a limited slope.
        let slope = (spline.y[1] - spline.y[0]) / (x1 - x0);
        spline.y[0] + slope.clamp(-1.0, 1.0) * (ln_energy - x0)
    } else {
        spline.at(ln_energy)?
    };
    Ok(ln_cs.exp())
}

/// Kissel photoionisation cross section of a shell (cm²/g).
pub fn cs_photo_partial(z: u32, shell: Shell, energy: f64) -> Result<f64> {
    let per_electron = csb_photo_partial(z, shell, energy)?;
    Ok(per_electron * electron_config(z, shell)? * AVOGADRO / atomic_weight(z)?)
}

/// Kissel photoionisation cross section of all shells (barn/atom).
pub fn csb_photo_total(z: u32, energy: f64) -> Result<f64> {
    let index = element(z)?;
    positive_energy(energy)?;
    if tables().kissel[index].shells.iter().all(|s| s.x.is_empty()) {
        return Err(Error::ZOutOfRange);
    }
    let electrons = &tables().kissel[index].electrons;
    let sum = (0..SHELLS_KISSEL)
        .filter(|s| electrons[*s] > 1e-6)
        .filter_map(|s| Some(csb_photo_partial(z, Shell::ALL[s], energy).ok()? * electrons[s]))
        .sum();
    match sum {
        0.0 => Err(Error::UnavailablePhotoCrossSection),
        sum => Ok(sum),
    }
}

/// Kissel photoionisation cross section of all shells (cm²/g).
pub fn cs_photo_total(z: u32, energy: f64) -> Result<f64> {
    Ok(csb_photo_total(z, energy)? * AVOGADRO / atomic_weight(z)?)
}

/// Kissel photoionisation, Rayleigh and Compton cross sections added together (cm²/g).
pub fn cs_total_kissel(z: u32, energy: f64) -> Result<f64> {
    Ok(cs_photo_total(z, energy)? + cs_rayl(z, energy)? + cs_compt(z, energy)?)
}

/// [`cs_total_kissel`] in barn/atom.
pub fn csb_total_kissel(z: u32, energy: f64) -> Result<f64> {
    barns(z, cs_total_kissel(z, energy)?)
}

/// Which decays of K and L vacancies add vacancies to the shells above them.
/// Coster-Kronig transitions within the L and within the M shell always count.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, Default)]
pub enum Cascade {
    None,
    Radiative,
    NonRadiative,
    #[default]
    Full,
}

/// Probability that a vacancy moves between two subshells of the same shell, L or M.
fn coster_kronig_between(z: u32, from: Shell, to: Shell) -> f64 {
    use CosterKronig::*;
    let transitions: &[CosterKronig] = match (from, to) {
        (Shell::L1, Shell::L2) => &[F12],
        (Shell::L1, Shell::L3) => &[F13, FP13],
        (Shell::L2, Shell::L3) => &[F23],
        (Shell::M1, Shell::M2) => &[FM12],
        (Shell::M1, Shell::M3) => &[FM13],
        (Shell::M1, Shell::M4) => &[FM14],
        (Shell::M1, Shell::M5) => &[FM15],
        (Shell::M2, Shell::M3) => &[FM23],
        (Shell::M2, Shell::M4) => &[FM24],
        (Shell::M2, Shell::M5) => &[FM25],
        (Shell::M3, Shell::M4) => &[FM34],
        (Shell::M3, Shell::M5) => &[FM35],
        (Shell::M4, Shell::M5) => &[FM45],
        _ => &[],
    };
    transitions.iter().map(|t| coster_kronig(z, *t).unwrap_or(0.0)).sum()
}

/// Vacancies in `to` made by the decay of one vacancy in `from`, a K or L shell below it.
fn cascade_between(z: u32, from: Shell, to: Shell, cascade: Cascade) -> f64 {
    let radiative = || {
        fluor_yield(z, from).unwrap_or(0.0) * rad_rate(z, Line::between(from, to)).unwrap_or(0.0)
    };
    let auger = || {
        let column = to as usize * CASCADE_SOURCES + from as usize;
        tables().auger_cascade.get(z as usize, column)
    };
    match cascade {
        Cascade::None => 0.0,
        Cascade::Radiative => radiative(),
        Cascade::NonRadiative => auger(),
        Cascade::Full => radiative() + auger(),
    }
}

/// Cross section for making a vacancy in `shell`, K to M5, directly or through decays (cm²/g).
fn vacancies(z: u32, shell: Shell, energy: f64, cascade: Cascade) -> Result<f64> {
    let target = shell as usize;
    // Must be ionised directly: decays alone do not count, as in xraylib.
    let direct = cs_photo_partial(z, shell, energy)?;
    let first_subshell = |s: usize| match s {
        0 => 0,
        1..=3 => 1,
        _ => 4,
    };
    let start = if cascade == Cascade::None { first_subshell(target) } else { 0 };
    let mut made = [0.0; 9];
    for s in start..=target {
        let to = Shell::ALL[s];
        made[s] = if s == target {
            direct
        } else {
            match cs_photo_partial(z, to, energy) {
                Ok(cs) => cs,
                Err(_) => continue,
            }
        };
        for from in start..s {
            if made[from] > 0.0 {
                let source = Shell::ALL[from];
                made[s] += made[from]
                    * if from < first_subshell(s) {
                        cascade_between(z, source, to, cascade)
                    } else {
                        coster_kronig_between(z, source, to)
                    };
            }
        }
    }
    Ok(made[target])
}

/// Fluorescence cross section of a shell, K to M5, from Kissel's data with the given
/// cascade (cm²/g).
pub fn cs_fluor_shell_kissel_with(
    z: u32,
    shell: Shell,
    energy: f64,
    cascade: Cascade,
) -> Result<f64> {
    element(z)?;
    positive_energy(energy)?;
    if shell > Shell::M5 {
        return Err(Error::InvalidShell);
    }
    Ok(fluor_yield(z, shell)? * vacancies(z, shell, energy, cascade)?)
}

/// Fluorescence cross section of a K, L or M line, from Kissel's data with the given
/// cascade (cm²/g).
pub fn cs_fluor_line_kissel_with(z: u32, line: Line, energy: f64, cascade: Cascade) -> Result<f64> {
    element(z)?;
    positive_energy(energy)?;
    if line == Line::LB {
        return sum_lb(|line| cs_fluor_line_kissel_with(z, line, energy, cascade));
    }
    let shell = line.fluorescing_shell().ok_or(Error::InvalidLine)?;
    Ok(rad_rate(z, line)? * cs_fluor_shell_kissel_with(z, shell, energy, cascade)?)
}

/// Fluorescence cross section of a shell, K to M5, with the full cascade (cm²/g).
pub fn cs_fluor_shell_kissel(z: u32, shell: Shell, energy: f64) -> Result<f64> {
    cs_fluor_shell_kissel_with(z, shell, energy, Cascade::Full)
}

/// Fluorescence cross section of a K, L or M line, with the full cascade (cm²/g).
pub fn cs_fluor_line_kissel(z: u32, line: Line, energy: f64) -> Result<f64> {
    cs_fluor_line_kissel_with(z, line, energy, Cascade::Full)
}

/// [`cs_fluor_shell_kissel_with`] in barn/atom.
pub fn csb_fluor_shell_kissel_with(
    z: u32,
    shell: Shell,
    energy: f64,
    cascade: Cascade,
) -> Result<f64> {
    barns(z, cs_fluor_shell_kissel_with(z, shell, energy, cascade)?)
}

/// [`cs_fluor_line_kissel_with`] in barn/atom.
pub fn csb_fluor_line_kissel_with(
    z: u32,
    line: Line,
    energy: f64,
    cascade: Cascade,
) -> Result<f64> {
    barns(z, cs_fluor_line_kissel_with(z, line, energy, cascade)?)
}

/// [`cs_fluor_shell_kissel`] in barn/atom.
pub fn csb_fluor_shell_kissel(z: u32, shell: Shell, energy: f64) -> Result<f64> {
    barns(z, cs_fluor_shell_kissel(z, shell, energy)?)
}

/// [`cs_fluor_line_kissel`] in barn/atom.
pub fn csb_fluor_line_kissel(z: u32, line: Line, energy: f64) -> Result<f64> {
    barns(z, cs_fluor_line_kissel(z, line, energy)?)
}
