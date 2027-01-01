//! Tabulated properties of atoms, shells and lines.

use crate::fluorescence::cs_fluor_line;
use crate::layout::{SHELLS, SHELLS_AUGER, ZMAX};
use crate::names::ELEMENTS;
use crate::tables::{tables, Grid};
use crate::{Auger, CosterKronig, Error, Line, Result, Shell};

/// Checks an atomic number and turns it into an index.
pub(crate) fn element(z: u32) -> Result<usize> {
    match z as usize {
        z @ 1..=ZMAX => Ok(z),
        _ => Err(Error::ZOutOfRange),
    }
}

pub(crate) fn positive_energy(energy: f64) -> Result<()> {
    if energy <= 0.0 {
        return Err(Error::NonPositiveEnergy);
    }
    Ok(())
}

fn positive(value: f64, error: Error) -> Result<f64> {
    if value > 0.0 {
        Ok(value)
    } else {
        Err(error)
    }
}

fn by_shell(grid: &Grid, z: u32, shell: Shell, shells: usize) -> Result<f64> {
    let z = element(z)?;
    if shell as usize >= shells {
        return Err(Error::InvalidShell);
    }
    positive(grid.get(z, shell as usize), Error::InvalidShell)
}

/// Chemical symbol of element `z`, up to bohrium (107).
pub fn atomic_number_to_symbol(z: u32) -> Result<&'static str> {
    let index = (z as usize).checked_sub(1).ok_or(Error::ZOutOfRange)?;
    ELEMENTS.get(index).copied().ok_or(Error::ZOutOfRange)
}

/// Atomic number of a chemical symbol.
pub fn symbol_to_atomic_number(symbol: &str) -> Result<u32> {
    let index = ELEMENTS.iter().position(|s| *s == symbol);
    index.map(|i| i as u32 + 1).ok_or_else(|| Error::UnknownName(symbol.to_owned()))
}

/// Atomic weight (g/mol).
pub fn atomic_weight(z: u32) -> Result<f64> {
    positive(tables().atomic_weight[element(z)?], Error::ZOutOfRange)
}

/// Density of the pure element (g/cm³).
pub fn element_density(z: u32) -> Result<f64> {
    positive(tables().density[element(z)?], Error::ZOutOfRange)
}

/// Absorption edge energy (keV).
pub fn edge_energy(z: u32, shell: Shell) -> Result<f64> {
    by_shell(&tables().edge, z, shell, SHELLS)
}

/// Natural width of an atomic level (keV).
pub fn atomic_level_width(z: u32, shell: Shell) -> Result<f64> {
    by_shell(&tables().level_width, z, shell, SHELLS)
}

/// Fluorescence yield: the chance that a vacancy in `shell` decays by emitting a photon.
pub fn fluor_yield(z: u32, shell: Shell) -> Result<f64> {
    by_shell(&tables().fluor_yield, z, shell, SHELLS)
}

/// Ratio of the photoelectric cross sections just above and just below an edge.
pub fn jump_factor(z: u32, shell: Shell) -> Result<f64> {
    by_shell(&tables().jump, z, shell, SHELLS)
}

/// Auger yield, without Coster-Kronig transitions, for shells K to M5.
pub fn auger_yield(z: u32, shell: Shell) -> Result<f64> {
    by_shell(&tables().auger_yield, z, shell, SHELLS_AUGER)
}

/// Rate of an Auger transition, as a fraction of all those from the same vacancy.
pub fn auger_rate(z: u32, transition: Auger) -> Result<f64> {
    let z = element(z)?;
    positive(tables().auger_rate.get(z, transition.code() as usize), Error::InvalidAuger)
}

/// Probability of a Coster-Kronig transition.
pub fn coster_kronig(z: u32, transition: CosterKronig) -> Result<f64> {
    let z = element(z)?;
    positive(tables().coster_kronig.get(z, transition as usize), Error::InvalidCosterKronig)
}

/// The rate of a single line, or 0 if there is none.
fn rate(z: usize, line: Line) -> f64 {
    line.column().map_or(0.0, |i| tables().rad_rate.get(z, i))
}

/// Radiative rate of a line, as a fraction of all lines from the same vacancy.
///
/// `LB` has no rate, because its lines come from three different shells.
pub fn rad_rate(z: u32, line: Line) -> Result<f64> {
    let z = element(z)?;
    let ka = || rate(z, Line::KL1) + rate(z, Line::KL2) + rate(z, Line::KL3);
    let value = match line {
        Line::KA => ka(),
        // Kα and Kβ add up to 1.
        Line::KB => match ka() {
            0.0 => 0.0,
            ka => 1.0 - ka,
        },
        Line::LA => rate(z, Line::L3M5) + rate(z, Line::L3M4),
        _ => rate(z, line),
    };
    positive(value, Error::InvalidLine)
}

/// The mean energy of two lines, weighted by rate if the rates are known.
fn pair_energy(z: u32, a: Line, b: Line) -> Result<f64> {
    let (energy_a, energy_b) = (line_energy(z, a).unwrap_or(0.0), line_energy(z, b).unwrap_or(0.0));
    let (rate_a, rate_b) = (rad_rate(z, a).unwrap_or(0.0), rad_rate(z, b).unwrap_or(0.0));
    let sum = energy_a * rate_a + energy_b * rate_b;
    if sum > 0.0 {
        Ok(sum / (rate_a + rate_b))
    } else {
        positive((energy_a + energy_b) / 2.0, Error::InvalidLine)
    }
}

/// The lines that make up Lβ, each with the shell it comes from.
pub(crate) const LB_LINES: [(Line, Shell); 13] = [
    (Line::LB1, Shell::L2),
    (Line::LB2, Shell::L3),
    (Line::LB3, Shell::L1),
    (Line::LB4, Shell::L1),
    (Line::LB5, Shell::L3),
    (Line::LB6, Shell::L3),
    (Line::LB7, Shell::L3),
    (Line::LB9, Shell::L1),
    (Line::LB10, Shell::L1),
    (Line::LB15, Shell::L3),
    (Line::LB17, Shell::L2),
    (Line::L3N6, Shell::L3),
    (Line::L3N7, Shell::L3),
];

/// Energy of a fluorescence line (keV).
///
/// A group of lines gives the mean energy, weighted by rate. For `LB`, the weight is each
/// line's fluorescence cross section 0.1 keV above its edge.
pub fn line_energy(z: u32, line: Line) -> Result<f64> {
    let index = element(z)?;
    let mean = |columns: std::ops::Range<usize>| {
        let (mut sum, mut total) = (0.0, 0.0);
        for i in columns {
            let rate = tables().rad_rate.get(index, i);
            sum += tables().line_energy.get(index, i) * rate;
            total += rate;
        }
        if total > 0.0 {
            Ok(sum / total)
        } else {
            Err(Error::InvalidLine)
        }
    };
    let column = |line: Line| line.column().unwrap();
    match line {
        Line::KA => mean(column(Line::KL1)..column(Line::KL3) + 1),
        Line::KB => mean(column(Line::KM1)..column(Line::KP5)),
        Line::LA => pair_energy(z, Line::L3M4, Line::L3M5),
        Line::LB => {
            let (mut sum, mut total) = (0.0, 0.0);
            for (line, shell) in LB_LINES {
                let energy = edge_energy(z, shell).unwrap_or(0.0) + 0.1;
                let weight = cs_fluor_line(z, line, energy).unwrap_or(0.0);
                sum += line_energy(z, line).unwrap_or(0.0) * weight;
                total += weight;
            }
            if total > 0.0 {
                Ok(sum / total)
            } else {
                Err(Error::InvalidLine)
            }
        }
        Line::L1N67 => pair_energy(z, Line::L1N6, Line::L1N7),
        Line::L1O45 => pair_energy(z, Line::L1O4, Line::L1O5),
        Line::L1P23 => pair_energy(z, Line::L1P2, Line::L1P3),
        Line::L2P23 => pair_energy(z, Line::L2P2, Line::L2P3),
        Line::L3O45 => pair_energy(z, Line::L3O4, Line::L3O5),
        // xraylib 4.3.0 uses the L3-O lines here, where L3-P lines must be meant. See the README.
        Line::L3P23 => pair_energy(z, Line::L3O4, Line::L3O5),
        Line::L3P45 => pair_energy(z, Line::L3P4, Line::L3P5),
        // These two have rates but no energies of their own.
        Line::KO => line_energy(z, Line::KO1),
        Line::KP => line_energy(z, Line::KP1),
        _ => positive(tables().line_energy.get(index, column(line)), Error::InvalidLine),
    }
}
