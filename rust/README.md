# xraylib in Rust

A native Rust port of [xraylib](https://github.com/tschoonj/xraylib) 4.3.0: X-ray line energies and rates, absorption edges, fluorescence yields, attenuation, scattering and fluorescence cross sections, refractive indices and crystal structure factors. It has no dependencies and does not use the C library.

```toml
[dependencies]
xraylib-native = { git = "https://github.com/jesserobertson/xraylib" }
```

```rust
use xraylib::{cs_fluor_line_kissel, cs_total_cp, line_energy, Line};

let energy = line_energy(26, Line::KA)?;                     // Fe Kα, in keV
let emission = cs_fluor_line_kissel(26, Line::KA, 18.5)?;    // cm²/g
let escape = cs_total_cp("FeS2", energy)?;                   // cm²/g
```

Try `cargo run --example attenuation -- FeS2 18.5`, and `cargo doc --open` for the rest.

## Coming from C or Python

- Names are in snake case: `CS_FluorLine_Kissel` is `cs_fluor_line_kissel`. These changed more:

  | xraylib | here |
  |---|---|
  | `KL3_LINE`, `KA1_LINE`, `L3_SHELL` | `Line::KL3`, `Line::KA1`, `Shell::L3` |
  | `CosKronTransProb(Z, FL12_TRANS)` | `coster_kronig(z, CosterKronig::F12)` |
  | `AugerRate(Z, K_L2L3_AUGER)` | `auger_rate(z, "K-L2L3".parse()?)` |
  | `CS_FluorLine_Kissel_no_Cascade` and its relatives | `cs_fluor_line_kissel_with(z, line, energy, Cascade::None)` |
  | `MomentTransf`, `ComptonEnergy` | `momentum_transfer`, `compton_energy` |
  | `CompoundParser`, `GetCompoundDataNISTByName` | `"FeS2".parse::<Compound>()`, `NistCompound::get` |
  | `Crystal_GetCrystal`, `Bragg_angle`, ... | `Crystal::get` and the methods of `Crystal` |
  | `GetRadioNuclideDataByName` | `RadioNuclide::get` |

- Where C returns 0 and sets an error, these return an `Err`.
- `_cp` functions parse the formula on every call. To evaluate many energies, parse a `Material` once and use `Material::average`.
- A reflection that is impossible at the given energy is an error. C gives NaN.
- The chemical formula parser rejects stray characters after a closing bracket, such as `(OH)a`, which C ignores.

## How it compares with C

`tests/reference.rs` compares the crate with values printed by the C library. `cargo test` uses a sample; `tools/reference.sh` builds the C library and can print all 4.2 million, which cover every element, shell and line and energies on both sides of the edges. All of them agree within these limits:

- Crystals differ by up to 1e-4 electrons or relative, because C keeps cells and atom positions in single precision with 6 decimals, and this crate does not.
- Everything else agrees to 1e-8, and mostly to 1e-10. C rounds its tables to 11 digits when it is built.

### Oddities kept from C

These look like mistakes in xraylib 4.3.0. The crate repeats them, so that the numbers stay the same.

- The energy of the `L3P23` line is calculated from the L3-O4 and L3-O5 lines, in `fluor_lines.c`. For uranium this gives 17.07 keV instead of 17.15 keV.
- The transitions K-M1N, K-M1O, K-M1P and K-M1Q are missing from the M1 vacancies that follow a K vacancy, in `xrf_cross_sections_aux-private.c`. They are counted for M2 to M5. Adding them would raise M1 fluorescence above the K edge by up to about 0.3%.
- The Q shells have no edge energies, and `CSb_Photo_Partial` reads past the end of its table for them. It finds the K edge of the next element, so from francium up, the 7s electrons only count above about 100 keV. Kissel photoionisation is up to about 0.03% too low at 1 to 3 keV, and 0.14% at 0.5 keV.

## Layout

`build.rs` turns the text tables in `../data` into one binary file, which the crate embeds (about 14 MB). `tools/generate.py` writes the tables that xraylib keeps in C sources instead: names, NIST compounds and radionuclides. Run it again if those change.

The crate needs `../data`, so it can be used from git or a path but not published to crates.io as it is. The name `xraylib` is taken there, by [bindings to the C library](https://github.com/physwkim/xraylib-rs).

The licence is xraylib's own, BSD with three clauses. Please cite xraylib: T. Schoonjans et al., Spectrochim. Acta B 66 (2011) 776.
