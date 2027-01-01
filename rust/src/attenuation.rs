//! Attenuation cross sections and anomalous scattering factors.

use crate::atomic::{atomic_weight, element, positive_energy};
use crate::constants::AVOGADRO;
use crate::spline::Spline;
use crate::tables::tables;
use crate::{Error, Result};

/// Converts cm²/g to barn/atom.
pub(crate) fn barns(z: u32, cs: f64) -> Result<f64> {
    Ok(cs * atomic_weight(z)? / AVOGADRO)
}

/// Interpolates in a table of ln(cross section) against ln(energy in eV).
fn log_log(table: &[Spline], z: u32, energy: f64) -> Result<f64> {
    let spline = &table[element(z)?];
    if spline.x.is_empty() {
        return Err(Error::ZOutOfRange);
    }
    positive_energy(energy)?;
    Ok(spline.at((energy * 1000.0).ln())?.exp())
}

/// Photoelectric, Rayleigh and Compton cross sections added together (cm²/g).
pub fn cs_total(z: u32, energy: f64) -> Result<f64> {
    Ok(cs_photo(z, energy)? + cs_rayl(z, energy)? + cs_compt(z, energy)?)
}

/// Photoelectric absorption cross section (cm²/g).
pub fn cs_photo(z: u32, energy: f64) -> Result<f64> {
    log_log(&tables().photo, z, energy)
}

/// Rayleigh scattering cross section (cm²/g).
pub fn cs_rayl(z: u32, energy: f64) -> Result<f64> {
    log_log(&tables().rayleigh, z, energy)
}

/// Compton scattering cross section (cm²/g).
pub fn cs_compt(z: u32, energy: f64) -> Result<f64> {
    log_log(&tables().compton, z, energy)
}

/// Mass energy-absorption coefficient (cm²/g), for elements up to uranium.
pub fn cs_energy(z: u32, energy: f64) -> Result<f64> {
    let spline = &tables().energy[element(z)?];
    if spline.x.is_empty() {
        return Err(Error::ZOutOfRange);
    }
    positive_energy(energy)?;
    Ok(spline.at(energy.ln())?.exp())
}

/// [`cs_total`] in barn/atom.
pub fn csb_total(z: u32, energy: f64) -> Result<f64> {
    barns(z, cs_total(z, energy)?)
}

/// [`cs_photo`] in barn/atom.
pub fn csb_photo(z: u32, energy: f64) -> Result<f64> {
    barns(z, cs_photo(z, energy)?)
}

/// [`cs_rayl`] in barn/atom.
pub fn csb_rayl(z: u32, energy: f64) -> Result<f64> {
    barns(z, cs_rayl(z, energy)?)
}

/// [`cs_compt`] in barn/atom.
pub fn csb_compt(z: u32, energy: f64) -> Result<f64> {
    barns(z, cs_compt(z, energy)?)
}

fn linear(table: &[Spline], z: u32, energy: f64) -> Result<f64> {
    let spline = &table[element(z)?];
    positive_energy(energy)?;
    spline.at(energy)
}

/// Anomalous scattering factor f′.
pub fn fi(z: u32, energy: f64) -> Result<f64> {
    linear(&tables().fi, z, energy)
}

/// Anomalous scattering factor f″, which xraylib tabulates as a negative number.
pub fn fii(z: u32, energy: f64) -> Result<f64> {
    linear(&tables().fii, z, energy)
}
