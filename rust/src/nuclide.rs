use crate::{Error, Line, Result};

#[path = "nuclide_data.rs"]
mod nuclide_data;

/// A radionuclide used as an X-ray source.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct RadioNuclide {
    /// Mass number and symbol, such as `55Fe`.
    pub name: &'static str,
    pub z: u32,
    /// Mass number.
    pub a: u32,
    /// Number of neutrons.
    pub n: u32,
    /// Atomic number after the decay, which sets the energies of the X-ray lines.
    pub z_xray: u32,
    pub xray_lines: &'static [Line],
    /// Photons per disintegration, by line.
    pub xray_intensities: &'static [f64],
    /// keV
    pub gamma_energies: &'static [f64],
    /// Photons per disintegration, by gamma energy.
    pub gamma_intensities: &'static [f64],
}

impl RadioNuclide {
    /// Every nuclide, in the order of xraylib's `RADIO_NUCLIDE_*` macros.
    pub fn all() -> &'static [RadioNuclide] {
        nuclide_data::NUCLIDES
    }

    /// Finds a nuclide by name, such as `"55Fe"`.
    pub fn get(name: &str) -> Result<&'static RadioNuclide> {
        let found = Self::all().iter().find(|n| n.name == name);
        found.ok_or_else(|| Error::UnknownName(name.to_owned()))
    }
}
