use chematic_chem::{
    isotope_distribution_approximate, isotope_distribution_checked, ApproximateIsotopeOptions,
};
use serde_json::json;
fn run() -> Result<(), String> {
    let smiles = std::env::args().nth(1).ok_or("missing SMILES")?;
    let mol = chematic_smiles::parse(&smiles).map_err(|e| format!("parse: {e:?}"))?;
    let exact =
        isotope_distribution_checked(&mol, 0.0, 1_000_000).map_err(|e| format!("exact: {e:?}"))?;
    let approximate = isotope_distribution_approximate(
        &mol,
        ApproximateIsotopeOptions {
            bin_width_da: 0.0001,
            max_discarded_probability: 1e-6,
            max_peaks: 10_000,
            max_intermediate_peaks: 100_000,
            max_interactions: 5_000_000,
        },
    )
    .map_err(|e| format!("approximate: {e:?}"))?;
    let peaks: Vec<_> = approximate
        .peaks
        .iter()
        .map(|p| json!({"mass_da":p.mass_da,"probability":p.probability}))
        .collect();
    println!(
        "{}",
        json!({"exact": exact, "approximate": {"peaks":peaks,
        "discarded_probability": approximate.discarded_probability,
        "retained_probability": approximate.retained_probability,
        "mass_error_bound_da": approximate.mass_error_bound_da,
        "interactions": approximate.interactions}})
    );
    Ok(())
}
fn main() {
    if let Err(e) = run() {
        eprintln!("{e}");
        std::process::exit(1);
    }
}
