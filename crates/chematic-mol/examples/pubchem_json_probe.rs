//! Print PubChem JSON files as one JSON line per file: the compounds and
//! the SMILES of each molecule (used by scripts/validation/pubchem_json_files.py).
fn main() {
    for path in std::env::args().skip(1) {
        let text = match std::fs::read(&path) {
            Ok(bytes) => String::from_utf8_lossy(&bytes).into_owned(),
            Err(e) => {
                println!("{}", serde_json::json!({ "error": e.to_string() }));
                continue;
            }
        };
        match chematic_mol::parse_pubchem_json(&text) {
            Ok(compounds) => {
                let rows: Vec<serde_json::Value> = compounds
                    .iter()
                    .map(|c| {
                        let mut json = c.to_json();
                        json.as_object_mut().map(|m| m.remove("source"));
                        let mut plain = c.clone();
                        plain.bonds.retain(|b| !matches!(b.order, 6 | 7));
                        match (c.to_molecule(), plain.to_molecule()) {
                            (Ok(m), Ok(p)) => {
                                json["smiles"] = serde_json::json!(chematic_smiles::write(&m));
                                json["smiles_without_zero_order"] =
                                    serde_json::json!(chematic_smiles::write(&p));
                            }
                            (Err(e), _) | (_, Err(e)) => {
                                json["molecule_error"] = serde_json::json!(e.to_string())
                            }
                        }
                        json
                    })
                    .collect();
                println!("{}", serde_json::json!({ "compounds": rows }));
            }
            Err(e) => println!("{}", serde_json::json!({ "error": e.to_string() })),
        }
    }
}
