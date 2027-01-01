//! Turns xraylib's text tables (`../data`) into one binary file that the crate
//! embeds. This does the work of xraylib's `xrayfiles.c` and `pr_data.c`.

use std::path::{Path, PathBuf};
use std::{env, fs};

#[path = "src/layout.rs"]
mod layout;
#[allow(dead_code)]
#[path = "src/names.rs"]
mod names;

use layout::*;
use names::{AUGER, LINES};

const SHELL_NAMES: [&str; SHELLS] = [
    "K", "L1", "L2", "L3", "M1", "M2", "M3", "M4", "M5", "N1", "N2", "N3", "N4", "N5", "N6", "N7",
    "O1", "O2", "O3", "O4", "O5", "O6", "O7", "P1", "P2", "P3", "P4", "P5",
];
const CK_NAMES: [&str; CK] = [
    "F1", "F12", "F13", "FP13", "F23", "FM12", "FM13", "FM14", "FM15", "FM23", "FM24", "FM25",
    "FM34", "FM35", "FM45",
];

/// `M1` transitions out of a K vacancy that xraylib counts; see the README.
const M1_FROM_K_PARTNERS: [&str; 8] = ["L1", "L2", "L3", "M1", "M2", "M3", "M4", "M5"];

/// A `rows` x `columns` table, with 0 where there is no value.
struct Grid {
    columns: usize,
    values: Vec<f64>,
}

impl Grid {
    fn new(columns: usize) -> Self {
        Grid { columns, values: vec![0.0; (ZMAX + 1) * columns] }
    }
    fn get(&self, z: usize, column: usize) -> f64 {
        self.values[z * self.columns + column]
    }
    fn set(&mut self, z: usize, column: usize, value: f64) {
        self.values[z * self.columns + column] = value;
    }
}

struct Source {
    dir: PathBuf,
}

impl Source {
    fn text(&self, name: &str) -> String {
        let path = self.dir.join(name);
        println!("cargo:rerun-if-changed={}", path.display());
        fs::read_to_string(&path).unwrap_or_else(|e| panic!("cannot read {}: {e}", path.display()))
    }

    /// Reads lines of `Z name value`.
    fn named(&self, file: &str, names: &[&str], scale: f64) -> Grid {
        let mut grid = Grid::new(names.len());
        let text = self.text(file);
        let mut words = text.split_whitespace();
        while let Some(z) = words.next() {
            let z: usize = z.parse().unwrap_or_else(|_| panic!("{file}: bad Z {z:?}"));
            let name = words.next().unwrap();
            let value: f64 = words.next().unwrap().parse().unwrap();
            match names.iter().position(|n| *n == name) {
                Some(i) => grid.set(z, i, value / scale),
                // As in C, unknown shells are skipped here; line and Auger names must be known.
                None => assert!(names.len() <= SHELLS, "{file}: unknown name {name}"),
            }
        }
        grid
    }

    /// Reads lines of `Z value`.
    fn by_element(&self, file: &str) -> Vec<f64> {
        let mut out = vec![0.0; ZMAX + 1];
        let text = self.text(file);
        let words: Vec<&str> = text.split_whitespace().collect();
        for pair in words.chunks_exact(2) {
            out[pair[0].parse::<usize>().unwrap()] = pair[1].parse().unwrap();
        }
        out
    }
}

struct Numbers<'a>(std::str::SplitWhitespace<'a>);

impl Numbers<'_> {
    fn count(&mut self) -> Option<usize> {
        self.0.next().map(|w| w.parse().unwrap())
    }
    fn float(&mut self) -> f64 {
        self.0.next().expect("table ended early").parse().unwrap()
    }
    fn floats(&mut self, n: usize) -> Vec<f64> {
        (0..n).map(|_| self.float()).collect()
    }
    /// Reads `n` rows of x, y, y'' and returns them column by column.
    fn spline(&mut self, n: usize) -> Vec<f64> {
        let rows = self.floats(3 * n);
        (0..3).flat_map(|c| rows.iter().skip(c).step_by(3).copied()).collect()
    }
}

struct Output(Vec<u8>);

impl Output {
    fn floats(&mut self, values: &[f64]) {
        for v in values {
            self.0.extend_from_slice(&v.to_le_bytes());
        }
    }
    fn count(&mut self, n: usize) {
        self.floats(&[n as f64]);
    }
    fn spline(&mut self, columns: &[f64]) {
        self.count(columns.len() / 3);
        self.floats(columns);
    }
}

/// One spline per element. Elements after the end of the file get an empty one.
fn splines(out: &mut Output, text: &str, leading_count: bool) {
    let mut numbers = Numbers(text.split_whitespace());
    if leading_count {
        numbers.count();
    }
    for _ in 1..=ZMAX {
        let n = numbers.count().unwrap_or(0);
        let columns = numbers.spline(n);
        out.spline(&columns);
    }
}

fn kissel(out: &mut Output, text: &str) {
    let mut numbers = Numbers(text.split_whitespace());
    for _ in 1..=ZMAX {
        let Some(total) = numbers.count() else {
            out.floats(&[0.0; SHELLS_KISSEL]);
            out.floats(&[0.0; SHELLS_KISSEL]);
            continue;
        };
        // The total cross section: xraylib sums the shells instead of using it.
        numbers.spline(total);
        out.floats(&numbers.floats(SHELLS_KISSEL));
        for _ in 0..SHELLS_KISSEL {
            let n = numbers.count().unwrap();
            if n > 0 {
                numbers.float(); // Kissel's own edge energy, also unused
            }
            out.spline(&numbers.spline(n));
        }
    }
}

fn compton_profiles(out: &mut Output, text: &str) {
    let mut numbers = Numbers(text.split_whitespace());
    for _ in 1..=ZMAX {
        let Some(shells) = numbers.count() else {
            out.count(0);
            out.count(0);
            continue;
        };
        let n = numbers.count().unwrap();
        let occupancy = numbers.floats(shells);
        out.count(shells);
        out.count(n);
        out.floats(&occupancy);
        // pz, the total profile and its second derivative
        out.floats(&numbers.floats(3 * n));
        // then the profile, and the second derivative, of each occupied shell
        let occupied = occupancy.iter().filter(|o| **o > 0.0).count();
        out.floats(&numbers.floats(2 * n * occupied));
    }
}

/// An Auger transition `K-L1M2`: a vacancy in `from` filled, leaving two in `to`.
struct Transition {
    from: usize,
    to: [&'static str; 2],
}

impl Transition {
    fn all() -> Vec<Transition> {
        AUGER
            .iter()
            .map(|name| {
                let (from, to) = name.split_once('-').unwrap();
                let from = SHELL_NAMES.iter().position(|s| *s == from).unwrap();
                Transition { from, to: [&to[..2], &to[2..]] }
            })
            .collect()
    }
    /// A new vacancy in the same principal shell makes it a Coster-Kronig transition.
    fn is_coster_kronig(&self) -> bool {
        let family = &SHELL_NAMES[self.from][..1];
        self.to.iter().any(|s| s.starts_with(family))
    }
}

/// Auger yield = 1 - fluorescence yield - Coster-Kronig probabilities.
fn auger_yields(yields: &Grid, ck: &Grid) -> Grid {
    let mut out = Grid::new(SHELLS_AUGER);
    for z in 1..ZMAX {
        for shell in 0..SHELLS_AUGER {
            let fluorescence = yields.get(z, shell);
            if fluorescence <= 0.0 {
                continue;
            }
            let transitions = match shell {
                1 => 1..4,
                2 => 4..5,
                4 => 5..9,
                5 => 9..12,
                6 => 12..14,
                7 => 14..15,
                _ => 0..0,
            };
            let lost: f64 = transitions.map(|t| ck.get(z, t).max(0.0)).sum();
            out.set(z, shell, (1.0 - fluorescence - lost).max(0.0));
        }
    }
    out
}

/// Each Auger rate as a fraction of its shell's rate without Coster-Kronig transitions.
fn auger_rates(source: &Source, transitions: &[Transition]) -> Grid {
    let totals: Vec<String> = SHELL_NAMES[..9].iter().map(|s| format!("{s}-TOTAL")).collect();
    let names: Vec<&str> = AUGER.iter().copied().chain(totals.iter().map(|s| s.as_str())).collect();
    let raw = source.named("auger_rates.dat", &names, 1.0);
    let mut out = Grid::new(AUGER_RATES);
    for z in 1..ZMAX {
        let mut totals: Vec<f64> = (0..9).map(|s| raw.get(z, AUGER_RATES + s)).collect();
        for (i, t) in transitions.iter().enumerate().filter(|(_, t)| t.is_coster_kronig()) {
            totals[t.from] -= raw.get(z, i);
        }
        for (i, t) in transitions.iter().enumerate() {
            if !t.is_coster_kronig() && totals[t.from] >= 1e-8 {
                out.set(z, i, (raw.get(z, i) / totals[t.from]).max(0.0));
            }
        }
    }
    out
}

/// Vacancies made in each shell (up to M5) by Auger decay of one in each of K to L3.
fn auger_cascade(transitions: &[Transition], yields: &Grid, rates: &Grid) -> Grid {
    let mut out = Grid::new(SHELLS_AUGER * CASCADE_SOURCES);
    for z in 1..=ZMAX {
        for (i, t) in transitions.iter().enumerate().filter(|(_, t)| t.from < CASCADE_SOURCES) {
            for (side, name) in t.to.iter().enumerate() {
                let Some(shell) = SHELL_NAMES[..SHELLS_AUGER].iter().position(|s| s == name) else {
                    continue;
                };
                let partner = t.to[1 - side];
                if *name == "M1" && t.from == 0 && !M1_FROM_K_PARTNERS.contains(&partner) {
                    continue;
                }
                let column = shell * CASCADE_SOURCES + t.from;
                let added = yields.get(z, t.from) * rates.get(z, i);
                out.set(z, column, out.get(z, column) + added);
            }
        }
    }
    out
}

fn main() {
    println!("cargo:rerun-if-changed=build.rs");
    println!("cargo:rerun-if-changed=src/names.rs");
    println!("cargo:rerun-if-changed=src/layout.rs");
    let root = PathBuf::from(env::var_os("CARGO_MANIFEST_DIR").unwrap());
    let source = Source { dir: root.join("../data") };
    let out_dir = PathBuf::from(env::var_os("OUT_DIR").unwrap());

    let yields = source.named("fluor_yield.dat", &SHELL_NAMES, 1.0);
    let ck = source.named("coskron.dat", &CK_NAMES, 1.0);
    let transitions = Transition::all();
    let auger_yields = auger_yields(&yields, &ck);
    let auger_rates = auger_rates(&source, &transitions);
    let cascade = auger_cascade(&transitions, &auger_yields, &auger_rates);

    // The order here is the order in which src/tables.rs reads.
    let mut out = Output(Vec::new());
    out.floats(&source.by_element("atomicweight.dat"));
    out.floats(&source.by_element("densities.dat"));
    for grid in [
        source.named("edges.dat", &SHELL_NAMES, 1000.0),
        source.named("atomiclevelswidth.dat", &SHELL_NAMES, 1000.0),
        yields,
        source.named("jump.dat", &SHELL_NAMES, 1.0),
        ck,
        source.named("fluor_lines.dat", &LINES, 1000.0),
        source.named("radrate.dat", &LINES, 1.0),
        auger_yields,
        auger_rates,
        cascade,
    ] {
        out.floats(&grid.values);
    }
    for file in ["CS_Photo", "CS_Rayl", "CS_Compt", "CS_Energy", "FF", "SF", "fi", "fii"] {
        splines(&mut out, &source.text(&format!("{file}.dat")), file == "CS_Energy");
    }
    kissel(&mut out, &source.text("kissel_pe.dat"));
    compton_profiles(&mut out, &source.text("comptonprofiles.dat"));

    write(&out_dir.join("tables.bin"), &out.0);
    write(&out_dir.join("crystals.dat"), source.text("Crystals.dat").as_bytes());
}

fn write(path: &Path, bytes: &[u8]) {
    fs::write(path, bytes).unwrap_or_else(|e| panic!("cannot write {}: {e}", path.display()));
}
