//! Compare XYZ bond-perception tolerances on saved differential inputs.
//! Usage: xyz_tolerance_probe CASES_JSON OUTPUT_JSON
use chematic_mol::{HubOptions, hub_convert};
use serde_json::{Value, json};

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let args: Vec<_> = std::env::args().collect();
    if args.len() != 3 {
        return Err("expected input and output paths".into());
    }
    let doc: Value = serde_json::from_slice(&std::fs::read(&args[1])?)?;
    let cases = doc["cases"].as_array().ok_or("missing cases")?;
    let mut records = Vec::new();
    for row in cases {
        let index = row["index"].as_u64().ok_or("missing index")?;
        let xyz = row["xyz"].as_str().ok_or("missing xyz")?;
        for tolerance in [0.20, 0.25, 0.30, 0.35, 0.40] {
            let options = HubOptions {
                bond_tolerance: tolerance,
                ..HubOptions::default()
            };
            let result = match hub_convert(xyz, "xyz", "sdf", &options) {
                Ok(sdf) => json!({"status":"ok", "sdf":sdf}),
                Err(error) => json!({"status":"error", "error":error.to_string()}),
            };
            records.push(json!({"index":index, "tolerance":tolerance, "result":result}));
        }
    }
    std::fs::write(&args[2], serde_json::to_vec(&records)?)?;
    Ok(())
}
