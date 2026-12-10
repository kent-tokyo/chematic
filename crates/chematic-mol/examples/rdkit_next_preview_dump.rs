//! chematic output for the RDKit 2027.03 preview lanes (compared with the
//! RDKit development-branch oracle by
//! `scripts/validation/compare_rdkit_2027_03_preview.py`).
//!
//!   cargo run --release -p chematic-mol --example rdkit_next_preview_dump -- smiles IN.smi OUT.jsonl
//!   cargo run --release -p chematic-mol --example rdkit_next_preview_dump -- sdf IN.sdf OUT.jsonl

use std::io::Write;

use chematic_smiles::rdkit::{RdkitRelease, rdkit_canonical_smiles_for_release};

fn canon(mol: &chematic_core::Molecule, release: RdkitRelease) -> serde_json::Value {
    match rdkit_canonical_smiles_for_release(mol, release) {
        Ok(s) => serde_json::Value::String(s),
        Err(e) => serde_json::json!({ "error": e.to_string() }),
    }
}

fn reparsed(value: &serde_json::Value) -> serde_json::Value {
    let Some(s) = value.as_str() else {
        return serde_json::Value::Null;
    };
    match chematic_smiles::parse(s) {
        Ok(m) => canon(&m, RdkitRelease::Rdkit2027_03Preview),
        Err(_) => serde_json::Value::Null,
    }
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let (mode, input, output) = (&args[1], &args[2], &args[3]);
    let text = std::fs::read_to_string(input).unwrap();
    let mut out = std::io::BufWriter::new(std::fs::File::create(output).unwrap());
    match mode.as_str() {
        "smiles" => {
            for (row, line) in text.lines().filter(|l| !l.trim().is_empty()).enumerate() {
                let smi = line.split_whitespace().next().unwrap();
                let rec = match chematic_smiles::parse(smi) {
                    Ok(mol) => {
                        let next = canon(&mol, RdkitRelease::Rdkit2027_03Preview);
                        serde_json::json!({
                            "row": row,
                            "input": smi,
                            "current": canon(&mol, RdkitRelease::Rdkit2026_09),
                            "reparsed": reparsed(&next),
                            "smiles": next,
                        })
                    }
                    Err(e) => {
                        serde_json::json!({ "row": row, "input": smi, "error": e.to_string() })
                    }
                };
                writeln!(out, "{rec}").unwrap();
            }
        }
        "sdf" => {
            let records: Vec<&str> = text
                .split("$$$$\n")
                .filter(|r| !r.trim().is_empty())
                .collect();
            for (row, record) in records.iter().enumerate() {
                let rec = match chematic_mol::parse_mol_with_coords(record) {
                    Ok((mol, meta, coords)) => serde_json::json!({
                        "row": row,
                        "v2000": chematic_mol::write_mol_with_coords(&mol, &meta, &coords),
                        "v3000": chematic_mol::write_mol_v3000(&mol, &meta, &coords),
                    }),
                    Err(e) => serde_json::json!({ "row": row, "error": e.to_string() }),
                };
                writeln!(out, "{rec}").unwrap();
            }
        }
        other => panic!("unknown mode {other}"),
    }
}
