//! Crystals, Bragg angles and structure factors.

use std::f64::consts::TAU;
use std::sync::LazyLock;

use crate::atomic::positive_energy;
use crate::attenuation::{fi, fii};
use crate::constants::KEV_TO_ANGSTROM;
use crate::scattering::ff_rayl;
use crate::{Complex, Error, Result};

static CRYSTALS: LazyLock<Vec<Crystal>> = LazyLock::new(|| {
    let file = include_str!(concat!(env!("OUT_DIR"), "/crystals.dat"));
    Crystal::parse_file(file).expect("xraylib's own Crystals.dat is valid")
});

/// An atom in a unit cell.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct CrystalAtom {
    pub z: u32,
    /// Occupancy, normally 1.
    pub fraction: f64,
    /// Position, in fractions of the cell edges.
    pub position: [f64; 3],
}

#[derive(Clone, Debug, PartialEq)]
pub struct Crystal {
    pub name: String,
    /// Cell edges a, b and c (Å).
    pub edges: [f64; 3],
    /// Cell angles alpha, beta and gamma (degrees).
    pub angles: [f64; 3],
    pub atoms: Vec<CrystalAtom>,
}

/// How a term of the atomic scattering factor enters a structure factor.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Term {
    Zero,
    /// Use 1 in place of the value. Meant for f0, to get the geometric structure factor.
    One,
    Value,
}

impl Crystal {
    /// The crystals that come with xraylib, in order of name.
    pub fn all() -> &'static [Crystal] {
        &CRYSTALS
    }

    /// Finds one of xraylib's crystals, such as `"Si"`.
    pub fn get(name: &str) -> Result<&'static Crystal> {
        let found = Self::all().iter().find(|c| c.name == name);
        found.ok_or_else(|| Error::UnknownName(name.to_owned()))
    }

    /// Reads crystals from the text of a file laid out like xraylib's `Crystals.dat`.
    /// Returns them in order of name.
    pub fn parse_file(text: &str) -> Result<Vec<Crystal>> {
        let bad = |why: &str, name: &str| Error::InvalidCrystalFile(format!("{why} for {name}"));
        let mut crystals: Vec<Crystal> = Vec::new();
        let mut lines = text.lines().peekable();
        while let Some(line) = lines.next() {
            let Some(header) = line.strip_prefix("#S") else { continue };
            let name = header.split_whitespace().nth(1).ok_or_else(|| bad("no name", header))?;
            let mut cell: Option<Vec<f64>> = None;
            for line in lines.by_ref() {
                if line.starts_with("#L") {
                    break;
                }
                if let Some(values) = line.strip_prefix("#UCELL") {
                    if cell.replace(numbers(values)).is_some() {
                        return Err(bad("two #UCELL lines", name));
                    }
                }
            }
            let Some(&[a, b, c, alpha, beta, gamma, ..]) = cell.as_deref() else {
                return Err(bad("missing or malformed #UCELL", name));
            };
            let mut atoms = Vec::new();
            while let Some(line) = lines.next_if(|line| !line.starts_with('#')) {
                if line.trim().is_empty() {
                    continue;
                }
                let &[z, fraction, x, y, w] = numbers(line).as_slice() else {
                    return Err(bad("malformed atom", name));
                };
                atoms.push(CrystalAtom { z: z as u32, fraction, position: [x, y, w] });
            }
            crystals.push(Crystal {
                name: name.to_owned(),
                edges: [a, b, c],
                angles: [alpha, beta, gamma],
                atoms,
            });
        }
        crystals.sort_by(|a, b| a.name.cmp(&b.name));
        Ok(crystals)
    }

    /// Volume of the unit cell (Å³).
    pub fn volume(&self) -> f64 {
        let [a, b, c] = self.edges;
        a * b * c * self.unit_volume()
    }

    /// Volume of a cell with these angles and edges of length 1.
    fn unit_volume(&self) -> f64 {
        let [ca, cb, cg] = self.angles.map(|x| x.to_radians().cos());
        (1.0 - ca * ca - cb * cb - cg * cg + 2.0 * ca * cb * cg).sqrt()
    }

    /// Distance between lattice planes (Å).
    pub fn d_spacing(&self, miller: [i32; 3]) -> Result<f64> {
        if miller == [0, 0, 0] {
            return Err(Error::ZeroMillerIndices);
        }
        let [ca, cb, cg] = self.angles.map(|x| x.to_radians().cos());
        let [sa, sb, sg] = self.angles.map(|x| x.to_radians().sin());
        let [h, k, l]: [f64; 3] = std::array::from_fn(|i| f64::from(miller[i]) / self.edges[i]);
        let sum = (h * sa).powi(2)
            + (k * sb).powi(2)
            + (l * sg).powi(2)
            + 2.0 * h * k * (ca * cb - cg)
            + 2.0 * h * l * (ca * cg - cb)
            + 2.0 * k * l * (cb * cg - ca);
        Ok(self.unit_volume() * (1.0 / sum).sqrt())
    }

    /// Bragg angle (radians).
    pub fn bragg_angle(&self, energy: f64, miller: [i32; 3]) -> Result<f64> {
        positive_energy(energy)?;
        let sin = KEV_TO_ANGSTROM / energy / (2.0 * self.d_spacing(miller)?);
        if sin > 1.0 {
            return Err(Error::NoReflection);
        }
        Ok(sin.asin())
    }

    /// Scattering amplitude sin(θ)/λ (Å⁻¹), at `rel_angle` times the Bragg angle.
    pub fn q_scattering_amplitude(
        &self,
        energy: f64,
        miller: [i32; 3],
        rel_angle: f64,
    ) -> Result<f64> {
        positive_energy(energy)?;
        if miller == [0, 0, 0] {
            return Ok(0.0);
        }
        let angle = rel_angle * self.bragg_angle(energy, miller)?;
        Ok(energy * angle.sin() / KEV_TO_ANGSTROM)
    }

    /// Structure factor F_H, at `rel_angle` times the Bragg angle.
    pub fn structure_factor(
        &self,
        energy: f64,
        miller: [i32; 3],
        debye_factor: f64,
        rel_angle: f64,
    ) -> Result<Complex> {
        let terms = [Term::Value; 3];
        self.structure_factor_partial(energy, miller, debye_factor, rel_angle, terms)
    }

    /// Structure factor F_H from a choice of the terms f0, f′ and f″.
    pub fn structure_factor_partial(
        &self,
        energy: f64,
        miller: [i32; 3],
        debye_factor: f64,
        rel_angle: f64,
        terms: [Term; 3],
    ) -> Result<Complex> {
        let q = self.q_scattering_amplitude(energy, miller, rel_angle)?;
        let pick = |term, value| match term {
            Term::Zero => 0.0,
            Term::One => 1.0,
            Term::Value => value,
        };
        let mut computed: Vec<(u32, Complex)> = Vec::new();
        let mut sum = Complex { re: 0.0, im: 0.0 };
        for atom in &self.atoms {
            let f = match computed.iter().find(|(z, _)| *z == atom.z) {
                Some((_, f)) => *f,
                None => {
                    let [f0, f1, f2] = atomic_factors(atom.z, energy, q, debye_factor)?;
                    let re = pick(terms[0], f0) + pick(terms[1], f1);
                    let f = Complex { re, im: pick(terms[2], f2) };
                    computed.push((atom.z, f));
                    f
                }
            };
            let phase: f64 = (0..3).map(|i| f64::from(miller[i]) * atom.position[i]).sum();
            let (sin, cos) = (TAU * phase).sin_cos();
            sum.re += atom.fraction * (f.re * cos - f.im * sin);
            sum.im += atom.fraction * (f.re * sin + f.im * cos);
        }
        Ok(sum)
    }
}

/// The numbers at the start of a line.
fn numbers(line: &str) -> Vec<f64> {
    line.split_whitespace().map_while(|w| w.parse().ok()).collect()
}

/// Atomic scattering factors f0, f′ and f″, each times the Debye-Waller factor.
///
/// Here f″ is positive, unlike the value of [`fii`].
pub fn atomic_factors(z: u32, energy: f64, q: f64, debye_factor: f64) -> Result<[f64; 3]> {
    if debye_factor <= 0.0 {
        return Err(Error::NonPositiveDebyeFactor);
    }
    Ok([
        ff_rayl(z, q)? * debye_factor,
        fi(z, energy)? * debye_factor,
        -fii(z, energy)? * debye_factor,
    ])
}
