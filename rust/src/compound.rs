//! Chemical formulas, NIST compounds, and cross sections of both.

use std::collections::BTreeMap;

use crate::atomic::{atomic_weight, positive_energy, symbol_to_atomic_number};
use crate::{attenuation, fluorescence, scattering, Complex, Error, Result};

#[path = "nist_data.rs"]
mod nist_data;

/// A compound from the NIST database.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct NistCompound {
    pub name: &'static str,
    /// Atomic numbers.
    pub elements: &'static [u32],
    pub mass_fractions: &'static [f64],
    /// g/cm³
    pub density: f64,
}

impl NistCompound {
    /// Every compound, in the order of xraylib's `NIST_COMPOUND_*` macros.
    pub fn all() -> &'static [NistCompound] {
        nist_data::COMPOUNDS
    }

    /// Finds a compound by its exact name, such as `"Water, Liquid"`.
    pub fn get(name: &str) -> Result<&'static NistCompound> {
        let found = Self::all().iter().find(|c| c.name == name);
        found.ok_or_else(|| Error::UnknownName(name.to_owned()))
    }
}

/// One element of a [`Compound`].
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Component {
    pub z: u32,
    /// Atoms per formula unit.
    pub atoms: f64,
    pub mass_fraction: f64,
}

/// A parsed chemical formula, such as `Ca5(PO4)3F` or `Fe0.9Mg0.1O`.
#[derive(Clone, Debug, PartialEq)]
pub struct Compound {
    /// The elements, in order of atomic number.
    pub components: Vec<Component>,
    /// Mass of a formula unit (g/mol).
    pub molar_mass: f64,
    /// Atoms per formula unit.
    pub atoms: f64,
}

impl std::str::FromStr for Compound {
    type Err = Error;
    fn from_str(formula: &str) -> Result<Compound> {
        let mut parser = Parser { rest: formula };
        let counts = parser.group()?;
        if !parser.rest.is_empty() {
            return Err(invalid("brackets not matching"));
        }
        let mut components = Vec::with_capacity(counts.len());
        for (z, atoms) in counts {
            // The mass for now; divided by the total below.
            components.push(Component { z, atoms, mass_fraction: atomic_weight(z)? * atoms });
        }
        let molar_mass = components.iter().map(|c| c.mass_fraction).sum();
        for component in &mut components {
            component.mass_fraction /= molar_mass;
        }
        let atoms = components.iter().map(|c| c.atoms).sum();
        Ok(Compound { components, molar_mass, atoms })
    }
}

fn invalid(why: impl Into<String>) -> Error {
    Error::InvalidFormula(why.into())
}

struct Parser<'a> {
    rest: &'a str,
}

impl<'a> Parser<'a> {
    fn take_while(&mut self, accept: impl Fn(char) -> bool) -> &'a str {
        let end = self.rest.find(|c| !accept(c)).unwrap_or(self.rest.len());
        let (taken, rest) = self.rest.split_at(end);
        self.rest = rest;
        taken
    }

    /// Reads elements and brackets up to a closing bracket or the end.
    fn group(&mut self) -> Result<BTreeMap<u32, f64>> {
        let mut counts = BTreeMap::new();
        while let Some(c) = self.rest.chars().next() {
            if c == ')' {
                break;
            }
            let part = if c == '(' {
                self.rest = &self.rest[1..];
                let inner = self.group()?;
                self.rest =
                    self.rest.strip_prefix(')').ok_or_else(|| invalid("brackets not matching"))?;
                inner
            } else if c.is_ascii_uppercase() {
                BTreeMap::from([(self.element()?, 1.0)])
            } else {
                return Err(invalid(format!("unexpected {c:?}")));
            };
            let n = self.subscript()?;
            for (z, atoms) in part {
                *counts.entry(z).or_insert(0.0) += atoms * n;
            }
        }
        if counts.is_empty() {
            return Err(invalid("no elements found"));
        }
        Ok(counts)
    }

    fn element(&mut self) -> Result<u32> {
        let start = self.rest;
        self.rest = &self.rest[1..];
        let symbol = &start[..1 + self.take_while(|c| c.is_ascii_lowercase()).len()];
        symbol_to_atomic_number(symbol).map_err(|_| invalid(format!("unknown symbol {symbol}")))
    }

    fn subscript(&mut self) -> Result<f64> {
        let digits = self.take_while(|c| c.is_ascii_digit() || c == '.');
        if digits.is_empty() {
            return Ok(1.0);
        }
        match digits.parse::<f64>() {
            Ok(n) if n > 0.0 && n.is_finite() => Ok(n),
            _ => Err(invalid(format!("bad subscript {digits}"))),
        }
    }
}

/// Mass fractions of a material, from a chemical formula or the name of a NIST compound.
///
/// Parse the material once and call [`Material::average`] when evaluating many energies;
/// functions such as [`cs_total_cp`] parse it on every call.
///
/// ```
/// let pyrite: xraylib::Material = "FeS2".parse()?;
/// let mu = pyrite.average(|z| xraylib::cs_total(z, 18.5))?;
/// assert_eq!(mu, xraylib::cs_total_cp("FeS2", 18.5)?);
/// # Ok::<(), xraylib::Error>(())
/// ```
#[derive(Clone, Debug, PartialEq)]
pub struct Material {
    /// Atomic numbers and mass fractions.
    pub mass_fractions: Vec<(u32, f64)>,
    /// g/cm³; known for NIST compounds only.
    pub density: Option<f64>,
}

impl std::str::FromStr for Material {
    type Err = Error;
    fn from_str(name: &str) -> Result<Material> {
        if let Ok(compound) = name.parse::<Compound>() {
            return Ok(compound.into());
        }
        NistCompound::get(name).map(Material::from).map_err(|_| Error::UnknownCompound)
    }
}

impl From<Compound> for Material {
    fn from(compound: Compound) -> Material {
        let fractions = compound.components.iter().map(|c| (c.z, c.mass_fraction));
        Material { mass_fractions: fractions.collect(), density: None }
    }
}

impl From<&NistCompound> for Material {
    fn from(compound: &NistCompound) -> Material {
        let elements = compound.elements.iter().copied();
        Material {
            mass_fractions: elements.zip(compound.mass_fractions.iter().copied()).collect(),
            density: Some(compound.density),
        }
    }
}

impl Material {
    /// Averages a property of the elements, weighted by mass fraction.
    /// Fails if the property is missing for any of them.
    pub fn average(&self, property: impl Fn(u32) -> Result<f64>) -> Result<f64> {
        self.mass_fractions.iter().map(|(z, fraction)| Ok(property(*z)? * fraction)).sum()
    }
}

macro_rules! compound_functions {
    ($($name:ident = $module:ident::$of:ident($($arg:ident),*);)*) => { $(
        #[doc = concat!("[`", stringify!($of), "`](crate::", stringify!($of),
            ") of a compound, given as a chemical formula or a NIST name.")]
        pub fn $name(compound: &str, $($arg: f64),*) -> Result<f64> {
            compound.parse::<Material>()?.average(|z| $module::$of(z, $($arg),*))
        }
    )* };
}

compound_functions! {
    cs_total_cp = attenuation::cs_total(energy);
    cs_photo_cp = attenuation::cs_photo(energy);
    cs_rayl_cp = attenuation::cs_rayl(energy);
    cs_compt_cp = attenuation::cs_compt(energy);
    cs_energy_cp = attenuation::cs_energy(energy);
    csb_total_cp = attenuation::csb_total(energy);
    csb_photo_cp = attenuation::csb_photo(energy);
    csb_rayl_cp = attenuation::csb_rayl(energy);
    csb_compt_cp = attenuation::csb_compt(energy);
    cs_photo_total_cp = fluorescence::cs_photo_total(energy);
    csb_photo_total_cp = fluorescence::csb_photo_total(energy);
    cs_total_kissel_cp = fluorescence::cs_total_kissel(energy);
    csb_total_kissel_cp = fluorescence::csb_total_kissel(energy);
    dcs_rayl_cp = scattering::dcs_rayl(energy, theta);
    dcs_compt_cp = scattering::dcs_compt(energy, theta);
    dcsb_rayl_cp = scattering::dcsb_rayl(energy, theta);
    dcsb_compt_cp = scattering::dcsb_compt(energy, theta);
    dcsp_rayl_cp = scattering::dcsp_rayl(energy, theta, phi);
    dcsp_compt_cp = scattering::dcsp_compt(energy, theta, phi);
    dcspb_rayl_cp = scattering::dcspb_rayl(energy, theta, phi);
    dcspb_compt_cp = scattering::dcspb_compt(energy, theta, phi);
}

/// Complex refractive index of a compound, 1 - δ + iβ.
///
/// Without a density (g/cm³), uses the one that NIST gives, which exists only for compounds
/// named as in the NIST database.
pub fn refractive_index(compound: &str, energy: f64, density: Option<f64>) -> Result<Complex> {
    Ok(Complex {
        re: refractive_index_re(compound, energy, density)?,
        im: refractive_index_im(compound, energy, density)?,
    })
}

/// Real part of [`refractive_index`]. Covers a wider range of energies than the imaginary part.
pub fn refractive_index_re(compound: &str, energy: f64, density: Option<f64>) -> Result<f64> {
    /// δ for 1 electron/u at 1 keV and 1 g/cm³.
    const KD: f64 = 4.15179082788e-4;
    let (material, density) = dense_material(compound, energy, density)?;
    let delta = material.average(|z| {
        let electrons = f64::from(z) + attenuation::fi(z, energy)?;
        Ok(KD * electrons / atomic_weight(z)? / energy / energy)
    })?;
    Ok(1.0 - delta * density)
}

/// Imaginary part of [`refractive_index`].
pub fn refractive_index_im(compound: &str, energy: f64, density: Option<f64>) -> Result<f64> {
    /// Planck's constant times the speed of light, over 4π (keV cm).
    const HC_4PI: f64 = 9.8663479e-9;
    let (material, density) = dense_material(compound, energy, density)?;
    let attenuation = material.average(|z| attenuation::cs_total(z, energy))?;
    Ok(attenuation * density * HC_4PI / energy)
}

fn dense_material(compound: &str, energy: f64, density: Option<f64>) -> Result<(Material, f64)> {
    let material: Material = compound.parse()?;
    let density = density.or(material.density).filter(|d| *d > 0.0);
    positive_energy(energy)?;
    Ok((material, density.ok_or(Error::NonPositiveDensity)?))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn formulas() {
        let apatite: Compound = "Ca5(PO4)3F".parse().unwrap();
        let atoms: Vec<_> = apatite.components.iter().map(|c| (c.z, c.atoms)).collect();
        assert_eq!(atoms, [(8, 12.0), (9, 1.0), (15, 3.0), (20, 5.0)]);
        assert_eq!(apatite.atoms, 21.0);
        let nested: Compound = "((H2O)2Fe)0.5H".parse().unwrap();
        let atoms: Vec<_> = nested.components.iter().map(|c| (c.z, c.atoms)).collect();
        assert_eq!(atoms, [(1, 3.0), (8, 1.0), (26, 0.5)]);
    }

    #[test]
    fn bad_formulas() {
        for formula in [
            "", "()", "Ca(", "Ca)", "fe", "2H", "Xx", "Fe 2", "H1.2.3", "H0", "H.", "Fe-2",
            "(OH)a", "Abc", "Fé", "(", ")", "H2O)", "Al(OH", "C2a",
        ] {
            assert!(formula.parse::<Compound>().is_err(), "{formula:?}");
        }
    }
}
