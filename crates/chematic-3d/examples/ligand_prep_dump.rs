//! Dump the Rust ligand-preparation stages as JSON lines for a diff
//! against RDKit (`scripts/validation/ligand_prep_rdkit_diff.py
//! --chematic-bin`).
//!
//! Per input SMILES (stdin, one per line, optional name after whitespace):
//! RDKit-form parse -> explicit hydrogens in `Chem.AddHs` order ->
//! `EmbedMolecule(randomSeed=SEED)` port -> Gasteiger charges on the
//! explicit-H molecule. This is the same call sequence a Rust pipeline
//! uses, so the diff tests the build that pipeline ships:
//!
//! ```text
//! cargo run --release -p chematic-3d --example ligand_prep_dump -- 42 < in.smi > chematic.jsonl
//! ```

use std::io::{BufRead, Write};

use chematic_3d::rdkit_embed::{RdkitEmbedOptions, rdkit_embed_molecule};
use chematic_chem::{add_hydrogens, gasteiger_charges};
use chematic_smiles::{parse, rdkit_parsed_molecule};

fn main() {
    let seed: i32 = std::env::args()
        .nth(1)
        .map(|s| s.parse().expect("seed must be an i32"))
        .unwrap_or(42);
    let opts = RdkitEmbedOptions {
        random_seed: seed,
        ..RdkitEmbedOptions::default()
    };
    // A closed pipe (`| head`) ends the run quietly instead of panicking.
    let stdout = std::io::stdout();
    let mut out = stdout.lock();
    for line in std::io::stdin().lock().lines() {
        let line = line.expect("stdin");
        let mut parts = line.split_whitespace();
        let Some(smiles) = parts.next() else { continue };
        if smiles.starts_with('#') {
            continue;
        }
        let mut row = serde_json::Map::new();
        row.insert("smiles".into(), smiles.into());
        match parse(smiles) {
            Err(e) => {
                row.insert("error".into(), e.to_string().into());
            }
            Ok(mol) => {
                let base = rdkit_parsed_molecule(&mol).unwrap_or(mol);
                let mh = add_hydrogens(&base);
                let z: Vec<u8> = mh.atoms().map(|(_, a)| a.element.atomic_number()).collect();
                let bonds: Vec<[u32; 2]> = mh
                    .bonds()
                    .map(|(_, b)| [b.atom1.0.min(b.atom2.0), b.atom1.0.max(b.atom2.0)])
                    .collect();
                let charge: Vec<i8> = mh.atoms().map(|(_, a)| a.charge).collect();
                row.insert("z".into(), serde_json::json!(z));
                row.insert("charge".into(), serde_json::json!(charge));
                row.insert("bonds".into(), serde_json::json!(bonds));
                row.insert(
                    "gasteiger".into(),
                    serde_json::json!(gasteiger_charges(&mh)),
                );
                match rdkit_embed_molecule(&mh, &opts) {
                    Ok(xyz) => {
                        row.insert("coords".into(), serde_json::json!(xyz));
                    }
                    Err(e) => {
                        row.insert("embed_error".into(), e.to_string().into());
                    }
                }
            }
        }
        if writeln!(out, "{}", serde_json::Value::Object(row)).is_err() {
            return;
        }
    }
}
