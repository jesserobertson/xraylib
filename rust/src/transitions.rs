//! Shells, fluorescence lines, Coster-Kronig and Auger transitions.

use std::fmt;
use std::str::FromStr;

use crate::names::{AUGER, LINES};
use crate::{Error, Result};

#[path = "line_names.rs"]
mod line_names;

macro_rules! named_enum {
    ($(#[$doc:meta])* $type:ident { $($name:ident = $value:literal),* $(,)? }) => {
        $(#[$doc])*
        #[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
        #[repr(u8)]
        pub enum $type { $($name = $value),* }

        impl $type {
            /// All of them, in the order of xraylib's C macros.
            pub const ALL: &'static [$type] = &[$($type::$name),*];

            /// The value of xraylib's C macro.
            pub fn code(self) -> i32 {
                self as i32
            }
            pub fn from_code(code: i32) -> Option<Self> {
                Self::ALL.iter().copied().find(|v| v.code() == code)
            }
            pub fn name(self) -> &'static str {
                match self { $($type::$name => stringify!($name)),* }
            }
        }

        impl fmt::Display for $type {
            fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
                f.pad(self.name())
            }
        }

        impl FromStr for $type {
            type Err = Error;
            fn from_str(s: &str) -> Result<Self> {
                let found = Self::ALL.iter().copied().find(|v| v.name() == s);
                found.ok_or_else(|| Error::UnknownName(s.to_owned()))
            }
        }
    };
}

named_enum! {
    /// An atomic shell.
    Shell {
        K = 0, L1 = 1, L2 = 2, L3 = 3, M1 = 4, M2 = 5, M3 = 6, M4 = 7, M5 = 8,
        N1 = 9, N2 = 10, N3 = 11, N4 = 12, N5 = 13, N6 = 14, N7 = 15,
        O1 = 16, O2 = 17, O3 = 18, O4 = 19, O5 = 20, O6 = 21, O7 = 22,
        P1 = 23, P2 = 24, P3 = 25, P4 = 26, P5 = 27, Q1 = 28, Q2 = 29, Q3 = 30,
    }
}

named_enum! {
    /// A Coster-Kronig transition: `F12` moves a vacancy from L1 to L2, `FM12` from M1 to M2.
    /// `FP13` is the radiative L1 to L3 transition.
    CosterKronig {
        F12 = 1, F13 = 2, FP13 = 3, F23 = 4, FM12 = 5, FM13 = 6, FM14 = 7, FM15 = 8,
        FM23 = 9, FM24 = 10, FM25 = 11, FM34 = 12, FM35 = 13, FM45 = 14,
    }
}

/// A fluorescence line, such as [`Line::KL3`] or, in Siegbahn notation, [`Line::KA1`].
///
/// [`Line::KA`], [`Line::KB`], [`Line::LA`] and [`Line::LB`] stand for whole groups of lines.
#[derive(Clone, Copy, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub struct Line(i16);

/// Groups of lines.
impl Line {
    pub const KA: Line = Line(0);
    pub const KB: Line = Line(1);
    pub const LA: Line = Line(2);
    pub const LB: Line = Line(3);
}

const GROUPS: [&str; 4] = ["KA", "KB", "LA", "LB"];

impl Line {
    /// Every single line; the four groups are left out.
    pub fn all() -> impl Iterator<Item = Line> {
        (1..=LINES.len() as i16).map(|i| Line(-i))
    }

    /// The value of xraylib's C macro: 0 to 3 for the groups, negative for single lines.
    pub fn code(self) -> i32 {
        self.0.into()
    }

    pub fn from_code(code: i32) -> Option<Line> {
        (-(LINES.len() as i32)..GROUPS.len() as i32).contains(&code).then_some(Line(code as i16))
    }

    /// The IUPAC name, or the name of the group.
    pub fn name(self) -> &'static str {
        match self.column() {
            Some(i) => LINES[i],
            None => GROUPS[self.0 as usize],
        }
    }

    /// The place of a single line in the tables.
    pub(crate) fn column(self) -> Option<usize> {
        (self.0 < 0).then(|| -(self.0 + 1) as usize)
    }

    /// The line from a K or L vacancy to a shell in a higher principal shell, up to M5.
    pub(crate) fn between(from: Shell, to: Shell) -> Line {
        let (first, first_to) = match from {
            Shell::K => (Line::KL1, Shell::L1),
            Shell::L1 => (Line::L1M1, Shell::M1),
            Shell::L2 => (Line::L2M1, Shell::M1),
            _ => (Line::L3M1, Shell::M1),
        };
        Line(first.0 - (to as i16 - first_to as i16))
    }

    /// The shell whose vacancy the line fills, if fluorescence cross sections cover the line:
    /// K and L lines, and M lines that end outside the M shell. `LB` mixes three shells.
    pub(crate) fn fluorescing_shell(self) -> Option<Shell> {
        match self {
            Line::KA | Line::KB => return Some(Shell::K),
            Line::LA => return Some(Shell::L3),
            Line::LB => return None,
            _ => {}
        }
        let name = self.name();
        match name.as_bytes() {
            [b'K', ..] => Some(Shell::K),
            [b'L', ..] => name[..2].parse().ok(),
            [b'M', _, outer, ..] if *outer != b'M' => name[..2].parse().ok(),
            _ => None,
        }
    }
}

impl fmt::Display for Line {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.pad(self.name())
    }
}

impl fmt::Debug for Line {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "Line::{}", self.name())
    }
}

/// Accepts IUPAC (`KL3`) and Siegbahn (`KA1`) names, and the groups (`KA`).
impl FromStr for Line {
    type Err = Error;
    fn from_str(s: &str) -> Result<Line> {
        if let Some(i) = LINES.iter().position(|n| *n == s) {
            return Ok(Line(-(i as i16) - 1));
        }
        if let Some(i) = GROUPS.iter().position(|n| *n == s) {
            return Ok(Line(i as i16));
        }
        let alias = line_names::SIEGBAHN.iter().find(|(name, _)| *name == s);
        alias.map(|(_, line)| *line).ok_or_else(|| Error::UnknownName(s.to_owned()))
    }
}

/// An Auger transition, such as `K-L2L3`: a K vacancy filled from L2, ejecting an L3 electron.
///
/// Build one by parsing its name: `"K-L2L3".parse::<Auger>()`.
#[derive(Clone, Copy, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub struct Auger(u16);

impl Auger {
    pub fn all() -> impl Iterator<Item = Auger> {
        (0..AUGER.len() as u16).map(Auger)
    }
    /// The value of xraylib's C macro.
    pub fn code(self) -> i32 {
        self.0.into()
    }
    pub fn from_code(code: i32) -> Option<Auger> {
        (0..AUGER.len() as i32).contains(&code).then_some(Auger(code as u16))
    }
    pub fn name(self) -> &'static str {
        AUGER[self.0 as usize]
    }
}

impl fmt::Display for Auger {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.pad(self.name())
    }
}

impl fmt::Debug for Auger {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "Auger({})", self.name())
    }
}

/// Accepts `K-L2L3` and, as in the C macros, `K_L2L3`.
impl FromStr for Auger {
    type Err = Error;
    fn from_str(s: &str) -> Result<Auger> {
        let name = s.replace('_', "-");
        let found = AUGER.iter().position(|n| *n == name);
        found.map(|i| Auger(i as u16)).ok_or_else(|| Error::UnknownName(s.to_owned()))
    }
}
