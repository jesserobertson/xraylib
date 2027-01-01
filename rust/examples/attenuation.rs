//! Lines and attenuation of a mineral: `cargo run --example attenuation -- FeS2 18.5`

use std::error::Error;

use xraylib::{cs_fluor_line_kissel, line_energy, Compound, Line, Material};

fn main() -> Result<(), Box<dyn Error>> {
    let mut args = std::env::args().skip(1);
    let formula = args.next().unwrap_or("FeS2".into());
    let beam: f64 = args.next().unwrap_or("18.5".into()).parse()?;

    let compound: Compound = formula.parse()?;
    let material = Material::from(compound.clone());
    let attenuation = |energy| material.average(|z| xraylib::cs_total(z, energy));
    println!("{formula} at {beam} keV: {:.2} cm2/g", attenuation(beam)?);

    println!("line         keV  emission cm2/g  attenuation cm2/g");
    for part in &compound.components {
        let symbol = xraylib::atomic_number_to_symbol(part.z)?;
        for line in [Line::KA1, Line::KB1, Line::LA1, Line::LB1] {
            // Lines that the beam cannot excite, or that do not exist, are errors.
            let Ok(emission) = cs_fluor_line_kissel(part.z, line, beam) else { continue };
            let energy = line_energy(part.z, line)?;
            let emission = emission * part.mass_fraction;
            let Ok(attenuation) = attenuation(energy) else { continue };
            println!("{symbol:>2} {line:<4} {energy:>8.3}  {emission:>14.5}  {attenuation:>17.1}");
        }
    }
    Ok(())
}
