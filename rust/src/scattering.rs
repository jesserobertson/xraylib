//! Form factors and differential scattering cross sections. Angles are in radians.

use std::f64::consts::PI;

use crate::atomic::{atomic_weight, element, positive_energy};
use crate::attenuation::barns;
use crate::constants::*;
use crate::tables::tables;
use crate::{Error, Result};

/// Momentum transfer sin(θ/2)/λ (Å⁻¹).
pub fn momentum_transfer(energy: f64, theta: f64) -> Result<f64> {
    positive_energy(energy)?;
    Ok(energy / KEV_TO_ANGSTROM * (theta / 2.0).sin())
}

/// Photon energy after Compton scattering (keV).
pub fn compton_energy(energy: f64, theta: f64) -> Result<f64> {
    positive_energy(energy)?;
    Ok(energy / (1.0 + energy / ELECTRON_REST_ENERGY * (1.0 - theta.cos())))
}

/// Atomic form factor for Rayleigh scattering, at momentum transfer `q` (Å⁻¹).
pub fn ff_rayl(z: u32, q: f64) -> Result<f64> {
    let spline = &tables().form_factor[element(z)?];
    if spline.x.is_empty() {
        return Err(Error::ZOutOfRange);
    }
    if q == 0.0 {
        return Ok(z.into());
    }
    if q < 0.0 {
        return Err(Error::NegativeMomentum);
    }
    spline.at(q)
}

/// Incoherent scattering function for Compton scattering, at momentum transfer `q` (Å⁻¹).
pub fn sf_compt(z: u32, q: f64) -> Result<f64> {
    let spline = &tables().scattering_function[element(z)?];
    if q <= 0.0 {
        return Err(Error::NegativeMomentum);
    }
    spline.at(q)
}

/// Thomson differential cross section (barn/sr).
pub fn dcs_thoms(theta: f64) -> f64 {
    let cos = theta.cos();
    ELECTRON_RADIUS_SQUARED / 2.0 * (1.0 + cos * cos)
}

/// Klein-Nishina differential cross section (barn/sr).
pub fn dcs_kn(energy: f64, theta: f64) -> Result<f64> {
    positive_energy(energy)?;
    let cos = theta.cos();
    let t1 = (1.0 - cos) * energy / ELECTRON_REST_ENERGY;
    let t2 = 1.0 + t1;
    Ok(ELECTRON_RADIUS_SQUARED / 2.0 * (1.0 + cos * cos + t1 * t1 / t2) / t2 / t2)
}

/// Total Klein-Nishina cross section (barn).
pub fn cs_kn(energy: f64) -> Result<f64> {
    positive_energy(energy)?;
    let a = energy / ELECTRON_REST_ENERGY;
    let b = 1.0 + 2.0 * a;
    let ln_b = b.ln();
    Ok(2.0
        * PI
        * ELECTRON_RADIUS_SQUARED
        * ((1.0 + a) / (a * a * a) * (2.0 * a * (1.0 + a) / b - ln_b) + 0.5 * ln_b / a
            - (1.0 + 3.0 * a) / (b * b)))
}

/// Thomson differential cross section for a polarised beam (barn/sr).
///
/// `phi` is the azimuth of the scattered photon from the plane of polarisation.
pub fn dcsp_thoms(theta: f64, phi: f64) -> f64 {
    let (sin, cos_phi) = (theta.sin(), phi.cos());
    ELECTRON_RADIUS_SQUARED * (1.0 - sin * sin * cos_phi * cos_phi)
}

/// Klein-Nishina differential cross section for a polarised beam (barn/sr).
pub fn dcsp_kn(energy: f64, theta: f64, phi: f64) -> Result<f64> {
    positive_energy(energy)?;
    let (sin, cos) = theta.sin_cos();
    let cos_phi = phi.cos();
    let k0_k = 1.0 + (1.0 - cos) * energy / ELECTRON_REST_ENERGY;
    let k_k0 = 1.0 / k0_k;
    Ok(ELECTRON_RADIUS_SQUARED / 2.0
        * (k_k0 * k_k0)
        * (k_k0 + k0_k - 2.0 * sin * sin * cos_phi * cos_phi))
}

/// Rayleigh scattering by an atom, per unit Thomson cross section (cm²/g per barn).
fn rayleigh(z: u32, energy: f64, theta: f64) -> Result<f64> {
    element(z)?;
    let f = ff_rayl(z, momentum_transfer(energy, theta)?)?;
    Ok(AVOGADRO / atomic_weight(z)? * f * f)
}

/// Compton scattering by an atom, per unit Klein-Nishina cross section (cm²/g per barn).
fn compton(z: u32, energy: f64, theta: f64) -> Result<f64> {
    element(z)?;
    let s = sf_compt(z, momentum_transfer(energy, theta)?)?;
    Ok(AVOGADRO / atomic_weight(z)? * s)
}

/// Differential Rayleigh cross section (cm²/g/sr).
pub fn dcs_rayl(z: u32, energy: f64, theta: f64) -> Result<f64> {
    Ok(rayleigh(z, energy, theta)? * dcs_thoms(theta))
}

/// Differential Compton cross section (cm²/g/sr).
pub fn dcs_compt(z: u32, energy: f64, theta: f64) -> Result<f64> {
    Ok(compton(z, energy, theta)? * dcs_kn(energy, theta)?)
}

/// Differential Rayleigh cross section for a polarised beam (cm²/g/sr).
pub fn dcsp_rayl(z: u32, energy: f64, theta: f64, phi: f64) -> Result<f64> {
    Ok(rayleigh(z, energy, theta)? * dcsp_thoms(theta, phi))
}

/// Differential Compton cross section for a polarised beam (cm²/g/sr).
pub fn dcsp_compt(z: u32, energy: f64, theta: f64, phi: f64) -> Result<f64> {
    Ok(compton(z, energy, theta)? * dcsp_kn(energy, theta, phi)?)
}

/// [`dcs_rayl`] in barn/atom/sr.
pub fn dcsb_rayl(z: u32, energy: f64, theta: f64) -> Result<f64> {
    barns(z, dcs_rayl(z, energy, theta)?)
}

/// [`dcs_compt`] in barn/atom/sr.
pub fn dcsb_compt(z: u32, energy: f64, theta: f64) -> Result<f64> {
    barns(z, dcs_compt(z, energy, theta)?)
}

/// [`dcsp_rayl`] in barn/atom/sr.
pub fn dcspb_rayl(z: u32, energy: f64, theta: f64, phi: f64) -> Result<f64> {
    barns(z, dcsp_rayl(z, energy, theta, phi)?)
}

/// [`dcsp_compt`] in barn/atom/sr.
pub fn dcspb_compt(z: u32, energy: f64, theta: f64, phi: f64) -> Result<f64> {
    barns(z, dcsp_compt(z, energy, theta, phi)?)
}

/// Compton profile of an atom at electron momentum `pz` (atomic units).
pub fn compton_profile(z: u32, pz: f64) -> Result<f64> {
    let profiles = &tables().profiles[element(z)?];
    if profiles.electrons.is_empty() {
        return Err(Error::ZOutOfRange);
    }
    if pz < 0.0 {
        return Err(Error::NegativeMomentum);
    }
    Ok(profiles.total.at((pz + 1.0).ln())?.exp())
}

/// Compton profile of one electron in a shell, at electron momentum `pz` (atomic units).
pub fn compton_profile_partial(z: u32, shell: crate::Shell, pz: f64) -> Result<f64> {
    electron_config_biggs(z, shell)?;
    if pz < 0.0 {
        return Err(Error::NegativeMomentum);
    }
    let profiles = &tables().profiles[z as usize];
    Ok(profiles.shells[shell as usize].at((pz + 1.0).ln())?.exp())
}

/// Number of electrons in a shell, from the Compton profile tables of Biggs.
pub fn electron_config_biggs(z: u32, shell: crate::Shell) -> Result<f64> {
    let profiles = &tables().profiles[element(z)?];
    if profiles.electrons.is_empty() {
        return Err(Error::ZOutOfRange);
    }
    match profiles.electrons.get(shell as usize) {
        Some(&electrons) if electrons > 0.0 => Ok(electrons),
        _ => Err(Error::InvalidShell),
    }
}
