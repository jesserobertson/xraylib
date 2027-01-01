use std::fmt;

pub type Result<T> = std::result::Result<T, Error>;

/// Why a value is not available. The messages are xraylib's own.
#[derive(Clone, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub enum Error {
    /// No data for this atomic number.
    ZOutOfRange,
    NonPositiveEnergy,
    NonPositiveDensity,
    NonPositiveDebyeFactor,
    NegativeMomentum,
    /// The shell does not exist, or has no data, for this element.
    InvalidShell,
    /// The line does not exist, or has no data, for this element.
    InvalidLine,
    InvalidCosterKronig,
    InvalidAuger,
    UnavailableJumpFactor,
    UnavailableFluorYield,
    UnavailableCosterKronig,
    UnavailablePhotoCrossSection,
    /// The photon energy is below the absorption edge.
    BelowEdge,
    /// The argument is outside the tabulated range.
    Extrapolation,
    /// Neither a chemical formula nor a NIST compound name.
    UnknownCompound,
    /// A malformed chemical formula, and what is wrong with it.
    InvalidFormula(String),
    /// A name that is not in xraylib's tables.
    UnknownName(String),
    ZeroMillerIndices,
    /// The wavelength is too long for any Bragg angle.
    NoReflection,
    /// A crystal file that could not be parsed.
    InvalidCrystalFile(String),
}

impl fmt::Display for Error {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        let message = match self {
            Error::ZOutOfRange => "Z out of range",
            Error::NonPositiveEnergy => "Energy must be strictly positive",
            Error::NonPositiveDensity => "Density must be strictly positive",
            Error::NonPositiveDebyeFactor => "Debye-Waller factor must be strictly positive",
            Error::NegativeMomentum => "q or pz must be positive",
            Error::InvalidShell => "Invalid shell for this atomic number",
            Error::InvalidLine => "Invalid line for this atomic number",
            Error::InvalidCosterKronig => "Invalid Coster-Kronig transition for this atomic number",
            Error::InvalidAuger => "Invalid Auger transition for this atomic number",
            Error::UnavailableJumpFactor => "Jump factor unavailable for element and shell",
            Error::UnavailableFluorYield => {
                "Fluorescence yield unavailable for atomic number and shell"
            }
            Error::UnavailableCosterKronig => {
                "Coster-Kronig transition probability unavailable for this atomic number"
            }
            Error::UnavailablePhotoCrossSection => {
                "Photoionization cross section unavailable for atomic number and energy"
            }
            Error::BelowEdge => "The excitation energy is too low to excite the shell",
            Error::Extrapolation => "Spline extrapolation is not allowed",
            Error::UnknownCompound => {
                "Compound is not a valid chemical formula and is not in the NIST compound database"
            }
            Error::InvalidFormula(why) => return write!(f, "Invalid chemical formula: {why}"),
            Error::UnknownName(name) => return write!(f, "Unknown name: {name}"),
            Error::ZeroMillerIndices => "Miller indices cannot all be zero",
            Error::NoReflection => {
                "No Bragg reflection: the wavelength exceeds twice the d-spacing"
            }
            Error::InvalidCrystalFile(why) => return write!(f, "Invalid crystal file: {why}"),
        };
        f.write_str(message)
    }
}

impl std::error::Error for Error {}
