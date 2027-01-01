//! Table sizes, shared by the build script and the library.

/// Tables have room for elements up to this atomic number.
pub const ZMAX: usize = 120;
/// Shells K to P5.
pub const SHELLS: usize = 28;
/// Shells K to Q3, for the Kissel photoionisation tables.
pub const SHELLS_KISSEL: usize = 31;
/// Shells K to M5, for Auger yields and cascades.
pub const SHELLS_AUGER: usize = 9;
/// Coster-Kronig transitions, with an unused entry 0.
pub const CK: usize = 15;
pub const AUGER_RATES: usize = 996;
/// Shells K to L3, whose vacancies cascade to higher shells.
pub const CASCADE_SOURCES: usize = 4;
