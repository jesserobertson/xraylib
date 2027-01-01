//! The embedded tables, decoded from the build script's output on first use.

use std::sync::LazyLock;

use crate::layout::*;
use crate::spline::Spline;

static BYTES: &[u8] = include_bytes!(concat!(env!("OUT_DIR"), "/tables.bin"));

static TABLES: LazyLock<Tables> = LazyLock::new(|| Tables::decode(BYTES));

pub fn tables() -> &'static Tables {
    &TABLES
}

/// A table with one row per element; 0 means there is no value.
pub struct Grid {
    columns: usize,
    values: Vec<f64>,
}

impl Grid {
    pub fn get(&self, z: usize, column: usize) -> f64 {
        self.values[z * self.columns + column]
    }
}

/// Kissel photoionisation data of one element, by shell.
pub struct Kissel {
    pub electrons: Vec<f64>,
    pub shells: Vec<Spline>,
}

/// Compton profiles of one element.
pub struct Profiles {
    pub electrons: Vec<f64>,
    pub total: Spline,
    /// By shell; empty for a shell with no electrons.
    pub shells: Vec<Spline>,
}

/// Every vector indexed by element has an unused entry 0.
pub struct Tables {
    pub atomic_weight: Vec<f64>,
    pub density: Vec<f64>,
    pub edge: Grid,
    pub level_width: Grid,
    pub fluor_yield: Grid,
    pub jump: Grid,
    pub coster_kronig: Grid,
    pub line_energy: Grid,
    pub rad_rate: Grid,
    pub auger_yield: Grid,
    pub auger_rate: Grid,
    /// Vacancies per vacancy from Auger decay, at `shell * CASCADE_SOURCES + source`.
    pub auger_cascade: Grid,
    pub photo: Vec<Spline>,
    pub rayleigh: Vec<Spline>,
    pub compton: Vec<Spline>,
    pub energy: Vec<Spline>,
    pub form_factor: Vec<Spline>,
    pub scattering_function: Vec<Spline>,
    pub fi: Vec<Spline>,
    pub fii: Vec<Spline>,
    pub kissel: Vec<Kissel>,
    pub profiles: Vec<Profiles>,
}

struct Reader(std::slice::ChunksExact<'static, u8>);

impl Reader {
    fn floats(&mut self, n: usize) -> Vec<f64> {
        let out: Vec<f64> =
            (&mut self.0).take(n).map(|b| f64::from_le_bytes(b.try_into().unwrap())).collect();
        assert_eq!(out.len(), n, "xraylib tables ended early");
        out
    }
    fn count(&mut self) -> usize {
        self.floats(1)[0] as usize
    }
    fn grid(&mut self, columns: usize) -> Grid {
        Grid { columns, values: self.floats((ZMAX + 1) * columns) }
    }
    fn spline(&mut self) -> Spline {
        let n = self.count();
        Spline { x: self.floats(n), y: self.floats(n), y2: self.floats(n) }
    }
    fn splines(&mut self) -> Vec<Spline> {
        let mut out = vec![Spline::default()];
        out.extend((1..=ZMAX).map(|_| self.spline()));
        out
    }
    fn kissel(&mut self) -> Vec<Kissel> {
        let mut out = vec![Kissel { electrons: vec![0.0; SHELLS_KISSEL], shells: Vec::new() }];
        out.extend((1..=ZMAX).map(|_| Kissel {
            electrons: self.floats(SHELLS_KISSEL),
            shells: (0..SHELLS_KISSEL).map(|_| self.spline()).collect(),
        }));
        out
    }
    fn profile(&mut self) -> Profiles {
        let shells = self.count();
        let n = self.count();
        let electrons = self.floats(shells);
        let pz = self.floats(n);
        let total = Spline { x: pz.clone(), y: self.floats(n), y2: self.floats(n) };
        let mut by_shell: Vec<Spline> = electrons
            .iter()
            .map(|e| match *e > 0.0 {
                true => Spline { x: pz.clone(), y: self.floats(n), y2: Vec::new() },
                false => Spline::default(),
            })
            .collect();
        for shell in by_shell.iter_mut().filter(|s| !s.x.is_empty()) {
            shell.y2 = self.floats(n);
        }
        Profiles { electrons, total, shells: by_shell }
    }
}

impl Tables {
    /// Reads the tables in the order in which `build.rs` writes them.
    fn decode(bytes: &'static [u8]) -> Tables {
        let mut r = Reader(bytes.chunks_exact(8));
        let tables = Tables {
            atomic_weight: r.floats(ZMAX + 1),
            density: r.floats(ZMAX + 1),
            edge: r.grid(SHELLS),
            level_width: r.grid(SHELLS),
            fluor_yield: r.grid(SHELLS),
            jump: r.grid(SHELLS),
            coster_kronig: r.grid(CK),
            line_energy: r.grid(crate::names::LINES.len()),
            rad_rate: r.grid(crate::names::LINES.len()),
            auger_yield: r.grid(SHELLS_AUGER),
            auger_rate: r.grid(AUGER_RATES),
            auger_cascade: r.grid(SHELLS_AUGER * CASCADE_SOURCES),
            photo: r.splines(),
            rayleigh: r.splines(),
            compton: r.splines(),
            energy: r.splines(),
            form_factor: r.splines(),
            scattering_function: r.splines(),
            fi: r.splines(),
            fii: r.splines(),
            kissel: r.kissel(),
            profiles: {
                let empty =
                    || Profiles { electrons: vec![], total: Spline::default(), shells: vec![] };
                let mut out = vec![empty()];
                out.extend((1..=ZMAX).map(|_| r.profile()));
                out
            },
        };
        assert_eq!(r.0.len(), 0, "xraylib tables have data left over");
        tables
    }
}
