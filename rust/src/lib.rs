//! X-ray interaction data and cross sections: a native Rust port of
//! [xraylib](https://github.com/tschoonj/xraylib) 4.3.0, with no C library underneath.
//!
//! Function names are xraylib's in snake case: `CS_FluorLine_Kissel` is
//! [`cs_fluor_line_kissel`]. Energies are in keV and angles in radians. `cs_` functions
//! return cm²/g, `csb_` functions barn/atom, and `_cp` functions take a chemical formula or
//! the name of a NIST compound. Where xraylib returns 0 and sets an error, these return
//! [`Err`].
//!
//! ```
//! use xraylib::{cs_fluor_line_kissel, cs_total_cp, edge_energy, line_energy, Line, Shell};
//!
//! // Iron K alpha from pyrite, excited at 18.5 keV.
//! assert!(edge_energy(26, Shell::K)? < 18.5);
//! let energy = line_energy(26, Line::KA)?;
//! let emission = cs_fluor_line_kissel(26, Line::KA, 18.5)?;
//! let escape = cs_total_cp("FeS2", energy)?;
//! println!("{energy:.3} keV, {emission:.1} cm2/g, attenuated at {escape:.1} cm2/g");
//! # Ok::<(), xraylib::Error>(())
//! ```
//!
//! The tables are part of the binary (about 14 MB) and are decoded on first use. Every
//! function can be called from any thread.

mod atomic;
mod attenuation;
mod compound;
pub mod constants;
mod crystal;
mod error;
mod fluorescence;
mod layout;
mod names;
mod nuclide;
mod scattering;
mod spline;
mod tables;
mod transitions;

pub use atomic::{
    atomic_level_width, atomic_number_to_symbol, atomic_weight, auger_rate, auger_yield,
    coster_kronig, edge_energy, element_density, fluor_yield, jump_factor, line_energy, rad_rate,
    symbol_to_atomic_number,
};
pub use attenuation::*;
pub use compound::*;
pub use crystal::*;
pub use error::{Error, Result};
pub use fluorescence::*;
pub use nuclide::RadioNuclide;
pub use scattering::*;
pub use transitions::{Auger, CosterKronig, Line, Shell};

/// A complex number.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Complex {
    pub re: f64,
    pub im: f64,
}
