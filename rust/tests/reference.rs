//! Compares the crate with values from the C library.
//!
//! `tests/reference.txt` is a sample. To compare every value, see `tools/reference.sh`.

use std::collections::BTreeMap;
use std::io::{BufRead, BufReader};

use xraylib::*;

/// The C library rounds its tables to 11 digits when it is built.
const TOLERANCE: f64 = 2e-8;
/// It stores crystal cells and positions in single precision, with 6 decimals.
const CRYSTAL_TOLERANCE: f64 = 1e-4;

struct Args<'a>(Vec<&'a str>);

impl Args<'_> {
    fn num(&self, i: usize) -> f64 {
        self.0[i].parse().unwrap()
    }
    fn int(&self, i: usize) -> i32 {
        self.0[i].parse().unwrap()
    }
    fn z(&self, i: usize) -> u32 {
        self.0[i].parse().unwrap()
    }
    fn line(&self, i: usize) -> Line {
        Line::from_code(self.int(i)).unwrap()
    }
    fn shell(&self, i: usize) -> Shell {
        Shell::from_code(self.int(i)).unwrap()
    }
    fn miller(&self, i: usize) -> [i32; 3] {
        [self.int(i), self.int(i + 1), self.int(i + 2)]
    }
    fn component(&self) -> Result<Component> {
        let compound: Compound = self.0[0].parse()?;
        Ok(*compound.components.iter().find(|c| c.z == self.z(1)).unwrap())
    }
}

/// Calls the Rust function that stands for the C function `name`.
fn call(name: &str, a: &Args) -> Result<f64> {
    use Cascade::*;
    macro_rules! z_e {
        ($f:ident) => {
            $f(a.z(0), a.num(1))
        };
    }
    macro_rules! z_e_t {
        ($f:ident) => {
            $f(a.z(0), a.num(1), a.num(2))
        };
    }
    macro_rules! z_e_t_p {
        ($f:ident) => {
            $f(a.z(0), a.num(1), a.num(2), a.num(3))
        };
    }
    macro_rules! z_s {
        ($f:ident) => {
            $f(a.z(0), a.shell(1))
        };
    }
    macro_rules! z_s_e { ($f:ident $(, $c:ident)?) => { $f(a.z(0), a.shell(1), a.num(2) $(, $c)?) }; }
    macro_rules! z_l_e { ($f:ident $(, $c:ident)?) => { $f(a.z(0), a.line(1), a.num(2) $(, $c)?) }; }
    macro_rules! cp_e {
        ($f:ident) => {
            $f(a.0[0], a.num(1))
        };
    }
    macro_rules! cp_e_t {
        ($f:ident) => {
            $f(a.0[0], a.num(1), a.num(2))
        };
    }
    macro_rules! cp_e_t_p {
        ($f:ident) => {
            $f(a.0[0], a.num(1), a.num(2), a.num(3))
        };
    }
    let structure_factor =
        || Crystal::get(a.0[0])?.structure_factor(a.num(1), a.miller(2), 0.9, 1.0);
    let density = || Some(a.num(2)).filter(|d| *d > 0.0);

    match name {
        "AtomicWeight" => atomic_weight(a.z(0)),
        "ElementDensity" => element_density(a.z(0)),
        "EdgeEnergy" => z_s!(edge_energy),
        "AtomicLevelWidth" => z_s!(atomic_level_width),
        "FluorYield" => z_s!(fluor_yield),
        "JumpFactor" => z_s!(jump_factor),
        "ElectronConfig" => z_s!(electron_config),
        "AugerYield" => z_s!(auger_yield),
        "CosKronTransProb" => coster_kronig(a.z(0), CosterKronig::from_code(a.int(1)).unwrap()),
        "AugerRate" => auger_rate(a.z(0), Auger::from_code(a.int(1)).unwrap()),
        "LineEnergy" => line_energy(a.z(0), a.line(1)),
        "RadRate" => rad_rate(a.z(0), a.line(1)),
        "CS_Total" => z_e!(cs_total),
        "CS_Photo" => z_e!(cs_photo),
        "CS_Rayl" => z_e!(cs_rayl),
        "CS_Compt" => z_e!(cs_compt),
        "CS_Energy" => z_e!(cs_energy),
        "CSb_Total" => z_e!(csb_total),
        "CSb_Photo" => z_e!(csb_photo),
        "CSb_Rayl" => z_e!(csb_rayl),
        "CSb_Compt" => z_e!(csb_compt),
        "Fi" => z_e!(fi),
        "Fii" => z_e!(fii),
        "CS_Photo_Total" => z_e!(cs_photo_total),
        "CSb_Photo_Total" => z_e!(csb_photo_total),
        "CS_Total_Kissel" => z_e!(cs_total_kissel),
        "CSb_Total_Kissel" => z_e!(csb_total_kissel),
        "CS_Photo_Partial" => z_s_e!(cs_photo_partial),
        "CSb_Photo_Partial" => z_s_e!(csb_photo_partial),
        "CS_FluorShell" => z_s_e!(cs_fluor_shell),
        "CSb_FluorShell" => z_s_e!(csb_fluor_shell),
        "CS_FluorShell_Kissel" => z_s_e!(cs_fluor_shell_kissel),
        "CSb_FluorShell_Kissel" => z_s_e!(csb_fluor_shell_kissel),
        "CS_FluorShell_Kissel_Cascade" => z_s_e!(cs_fluor_shell_kissel_with, Full),
        "CSb_FluorShell_Kissel_Cascade" => z_s_e!(csb_fluor_shell_kissel_with, Full),
        "CS_FluorShell_Kissel_Radiative_Cascade" => z_s_e!(cs_fluor_shell_kissel_with, Radiative),
        "CSb_FluorShell_Kissel_Radiative_Cascade" => z_s_e!(csb_fluor_shell_kissel_with, Radiative),
        "CS_FluorShell_Kissel_Nonradiative_Cascade" => {
            z_s_e!(cs_fluor_shell_kissel_with, NonRadiative)
        }
        "CSb_FluorShell_Kissel_Nonradiative_Cascade" => {
            z_s_e!(csb_fluor_shell_kissel_with, NonRadiative)
        }
        "CS_FluorShell_Kissel_no_Cascade" => z_s_e!(cs_fluor_shell_kissel_with, None),
        "CSb_FluorShell_Kissel_no_Cascade" => z_s_e!(csb_fluor_shell_kissel_with, None),
        "CS_FluorLine" => z_l_e!(cs_fluor_line),
        "CSb_FluorLine" => z_l_e!(csb_fluor_line),
        "CS_FluorLine_Kissel" => z_l_e!(cs_fluor_line_kissel),
        "CSb_FluorLine_Kissel" => z_l_e!(csb_fluor_line_kissel),
        "CS_FluorLine_Kissel_Radiative_Cascade" => z_l_e!(cs_fluor_line_kissel_with, Radiative),
        "CSb_FluorLine_Kissel_Radiative_Cascade" => z_l_e!(csb_fluor_line_kissel_with, Radiative),
        "CS_FluorLine_Kissel_Nonradiative_Cascade" => {
            z_l_e!(cs_fluor_line_kissel_with, NonRadiative)
        }
        "CSb_FluorLine_Kissel_Nonradiative_Cascade" => {
            z_l_e!(csb_fluor_line_kissel_with, NonRadiative)
        }
        "CS_FluorLine_Kissel_no_Cascade" => z_l_e!(cs_fluor_line_kissel_with, None),
        "CSb_FluorLine_Kissel_no_Cascade" => z_l_e!(csb_fluor_line_kissel_with, None),
        "DCS_Rayl" => z_e_t!(dcs_rayl),
        "DCS_Compt" => z_e_t!(dcs_compt),
        "DCSb_Rayl" => z_e_t!(dcsb_rayl),
        "DCSb_Compt" => z_e_t!(dcsb_compt),
        "DCSP_Rayl" => z_e_t_p!(dcsp_rayl),
        "DCSP_Compt" => z_e_t_p!(dcsp_compt),
        "DCSPb_Rayl" => z_e_t_p!(dcspb_rayl),
        "DCSPb_Compt" => z_e_t_p!(dcspb_compt),
        "FF_Rayl" => z_e!(ff_rayl),
        "SF_Compt" => z_e!(sf_compt),
        "ComptonProfile" => z_e!(compton_profile),
        "ComptonProfile_Partial" => z_s_e!(compton_profile_partial),
        "CS_KN" => cs_kn(a.num(0)),
        "DCS_Thoms" => Ok(dcs_thoms(a.num(0))),
        "DCSP_Thoms" => Ok(dcsp_thoms(a.num(0), a.num(1))),
        "DCS_KN" => dcs_kn(a.num(0), a.num(1)),
        "DCSP_KN" => dcsp_kn(a.num(0), a.num(1), a.num(2)),
        "MomentTransf" => momentum_transfer(a.num(0), a.num(1)),
        "ComptonEnergy" => compton_energy(a.num(0), a.num(1)),
        "molarMass" => Ok(a.0[0].parse::<Compound>()?.molar_mass),
        "nAtoms" => Ok(a.component()?.atoms),
        "massFraction" => Ok(a.component()?.mass_fraction),
        "CS_Total_CP" => cp_e!(cs_total_cp),
        "CS_Photo_CP" => cp_e!(cs_photo_cp),
        "CS_Rayl_CP" => cp_e!(cs_rayl_cp),
        "CS_Compt_CP" => cp_e!(cs_compt_cp),
        "CS_Energy_CP" => cp_e!(cs_energy_cp),
        "CSb_Total_CP" => cp_e!(csb_total_cp),
        "CSb_Photo_CP" => cp_e!(csb_photo_cp),
        "CSb_Rayl_CP" => cp_e!(csb_rayl_cp),
        "CSb_Compt_CP" => cp_e!(csb_compt_cp),
        "CS_Photo_Total_CP" => cp_e!(cs_photo_total_cp),
        "CSb_Photo_Total_CP" => cp_e!(csb_photo_total_cp),
        "CS_Total_Kissel_CP" => cp_e!(cs_total_kissel_cp),
        "CSb_Total_Kissel_CP" => cp_e!(csb_total_kissel_cp),
        "DCS_Rayl_CP" => cp_e_t!(dcs_rayl_cp),
        "DCS_Compt_CP" => cp_e_t!(dcs_compt_cp),
        "DCSb_Rayl_CP" => cp_e_t!(dcsb_rayl_cp),
        "DCSb_Compt_CP" => cp_e_t!(dcsb_compt_cp),
        "DCSP_Rayl_CP" => cp_e_t_p!(dcsp_rayl_cp),
        "DCSP_Compt_CP" => cp_e_t_p!(dcsp_compt_cp),
        "DCSPb_Rayl_CP" => cp_e_t_p!(dcspb_rayl_cp),
        "DCSPb_Compt_CP" => cp_e_t_p!(dcspb_compt_cp),
        "Refractive_Index_Re" => refractive_index_re(a.0[0], a.num(1), density()),
        "Refractive_Index_Im" => refractive_index_im(a.0[0], a.num(1), density()),
        "volume" => Ok(Crystal::get(a.0[0])?.volume()),
        "dSpacing" => Crystal::get(a.0[0])?.d_spacing(a.miller(1)),
        "Bragg_angle" => Crystal::get(a.0[0])?.bragg_angle(a.num(1), a.miller(2)),
        "F_H_re" => Ok(structure_factor()?.re),
        "F_H_im" => Ok(structure_factor()?.im),
        "F_H_geometric" => {
            let terms = [Term::One, Term::Zero, Term::Zero];
            let crystal = Crystal::get(a.0[0])?;
            Ok(crystal.structure_factor_partial(a.num(1), a.miller(2), 0.9, 1.0, terms)?.re)
        }
        "xray" => {
            let nuclide = RadioNuclide::get(a.0[0])?;
            assert_eq!(nuclide.z_xray, a.z(1));
            let i = nuclide.xray_lines.iter().position(|l| *l == a.line(2)).unwrap();
            Ok(nuclide.xray_intensities[i])
        }
        "gamma" => {
            let nuclide = RadioNuclide::get(a.0[0])?;
            let i = nuclide.gamma_energies.iter().position(|e| *e == a.num(1)).unwrap();
            Ok(nuclide.gamma_intensities[i])
        }
        _ => panic!("unknown function {name}"),
    }
}

/// Compares one value; returns the difference to judge, or `None` if they cannot be compared.
fn difference(name: &str, expected: &str, got: &Result<f64>) -> Option<f64> {
    let got = match got {
        Ok(got) => got,
        // C gives NaN for an impossible reflection, and carries on to some structure factors.
        Err(Error::NoReflection) => return Some(0.0),
        Err(_) => return (expected == "ERR").then_some(0.0),
    };
    let expected: f64 = expected.parse().ok()?;
    let scale = match name {
        // Sums over atoms that can cancel: compare with one electron, or one atom.
        "F_H_re" | "F_H_im" | "F_H_geometric" => expected.abs().max(1.0),
        // f' crosses zero.
        "Fi" => expected.abs().max(1e-3),
        _ => expected.abs(),
    };
    Some(if *got == expected { 0.0 } else { (got - expected).abs() / scale })
}

#[test]
fn matches_the_c_library() {
    let default = concat!(env!("CARGO_MANIFEST_DIR"), "/tests/reference.txt");
    let path = std::env::var("XRAYLIB_REFERENCE").unwrap_or(default.to_owned());
    let file = BufReader::new(std::fs::File::open(&path).expect("reference values"));

    let mut worst: BTreeMap<String, (usize, usize, f64)> = BTreeMap::new();
    let mut failures: BTreeMap<String, Vec<String>> = BTreeMap::new();
    for row in file.lines() {
        let row = row.unwrap();
        let mut fields: Vec<&str> = row.split('\t').collect();
        let expected = fields.pop().unwrap();
        let name = fields.remove(0);
        let got = call(name, &Args(fields));
        let difference = difference(name, expected, &got);
        let entry = worst.entry(name.to_owned()).or_default();
        entry.0 += 1;
        entry.1 += usize::from(got.is_ok());
        entry.2 = entry.2.max(difference.unwrap_or(0.0));
        let crystal =
            name.starts_with("F_H") || ["volume", "dSpacing", "Bragg_angle"].contains(&name);
        let tolerance = if crystal { CRYSTAL_TOLERANCE } else { TOLERANCE };
        if difference.map_or(true, |d| d.is_nan() || d > tolerance) {
            failures.entry(name.to_owned()).or_default().push(format!("{row}   got {got:?}"));
        }
    }
    println!("{:>45} {:>9} {:>9}  worst difference", "", "calls", "values");
    for (name, (calls, values, difference)) in &worst {
        println!("{name:>45} {calls:>9} {values:>9}  {difference:.1e}");
    }
    for (name, rows) in &failures {
        println!("{name}: {} differ", rows.len());
        rows.iter().take(5).for_each(|row| println!("    {row}"));
    }
    assert!(worst.len() > 100, "the reference file covers only {} functions", worst.len());
    assert!(failures.is_empty(), "{} functions differ from C", failures.len());
}
