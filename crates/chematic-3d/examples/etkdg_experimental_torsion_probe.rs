//! Compare source-level ET torsion parameters with a wheel-derived census.
//! Usage: `etkdg_experimental_torsion_probe CENSUS_JSON OUTPUT_JSON`.
use chematic_3d::rdkit_embed::etk::get_experimental_torsions;
use serde_json::{Value, json};

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let args: Vec<_> = std::env::args().collect();
    if args.len() != 3 {
        return Err("expected census and output paths".into());
    }
    let document: Value = serde_json::from_slice(&std::fs::read(&args[1])?)?;
    let input = document["census"].as_array().ok_or("missing census")?;
    let mut output = Vec::with_capacity(input.len());
    for row in input {
        let index = row["index"].as_u64().ok_or("missing index")?;
        let smiles = row["smiles"].as_str().ok_or("missing smiles")?;
        let result = (|| -> Result<Value, String> {
            let mol = chematic_smiles::parse(smiles).map_err(|e| e.to_string())?;
            let mol = chematic_chem::add_hydrogens(&mol);
            let view = chematic_smiles::rdkit_mol_view(&mol).map_err(|e| e.to_string())?;
            let details = get_experimental_torsions(&view, true, false, true, false, 2);
            let torsions: Vec<_> = details
                .exp_torsion_atoms
                .iter()
                .zip(&details.exp_torsion_angles)
                .map(|(atoms, (signs, values))| {
                    json!({
                        "atomIndices": atoms, "signs": signs, "V": values,
                    })
                })
                .collect();
            Ok(json!(torsions))
        })();
        output.push(match result {
            Ok(torsions) => json!({"index": index, "torsions": torsions}),
            Err(error) => json!({"index": index, "error": error}),
        });
    }
    let mut encoded = String::from("[\n");
    for (i, row) in output.iter().enumerate() {
        if i != 0 {
            encoded.push_str(",\n");
        }
        encoded.push_str(&serde_json::to_string(row)?);
    }
    encoded.push_str("\n]\n");
    std::fs::write(&args[2], encoded)?;
    Ok(())
}
