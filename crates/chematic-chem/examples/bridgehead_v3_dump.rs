//! Dump `bridgehead_atoms` (RDKit's unified bridgehead definition, the
//! release after 2026.09) and the 2026.09 `num_bridgehead_atoms` per SMILES,
//! one JSON row per molecule, for `scripts/validation/rdkit_bridgehead_v3.py`.
//!
//! ```text
//! cargo run -p chematic-chem --release --example bridgehead_v3_dump -- corpus.smi > dump.jsonl
//! ```

use std::io::{BufRead, Write};

fn main() {
    let path = std::env::args().nth(1).expect("SMILES file");
    let file = std::io::BufReader::new(std::fs::File::open(path).expect("open"));
    let out = std::io::stdout();
    let mut out = out.lock();
    for line in file.lines() {
        let line = line.unwrap();
        let Some(smiles) = line.split_whitespace().next() else {
            continue;
        };
        let Ok(mol) = chematic_smiles::parse(smiles) else {
            continue;
        };
        let suppressed = chematic_smiles::rdkit_hydrogen_suppressed(&mol);
        let target = suppressed.as_ref().unwrap_or(&mol);
        let v3: Vec<u32> = chematic_chem::bridgehead_atoms(target)
            .into_iter()
            .map(|a| a.0)
            .collect();
        let v2 = chematic_chem::num_bridgehead_atoms(target);
        writeln!(
            out,
            "{}",
            serde_json::json!({"smiles": smiles, "v3": v3, "v2": v2})
        )
        .unwrap();
    }
}
