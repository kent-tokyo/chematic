//! Print one JSON line per CIF file: complete molecules (SMILES with
//! explicit hydrogens as atoms, element counts, copies in cell) and extended
//! components, as found by `chematic_mol::cif_molecules`.
//!
//! `cargo run --release -p chematic-mol --features crystal --example
//! cif_molecules_dump -- FILE...`

use std::collections::BTreeMap;

use chematic_mol::cif_molecules::{CifMoleculeOptions, cif_molecules};
use serde_json::json;

fn main() {
    for path in std::env::args().skip(1) {
        let line = match std::fs::read(&path) {
            Err(e) => json!({"file": path, "error": e.to_string()}),
            Ok(bytes) => {
                let text = String::from_utf8_lossy(&bytes);
                match cif_molecules(&text, &CifMoleculeOptions::default()) {
                    Err(e) => json!({"file": path, "error": e.to_string()}),
                    Ok(set) => {
                        let molecules: Vec<_> = set
                            .molecules
                            .iter()
                            .map(|m| {
                                let mut counts: BTreeMap<&str, usize> = BTreeMap::new();
                                for (_, a) in m.molecule.atoms() {
                                    *counts.entry(a.element.symbol()).or_default() += 1;
                                }
                                json!({
                                    "smiles": chematic_smiles::write(&m.molecule),
                                    "elements": counts,
                                    "copies": m.copies_in_cell,
                                    "labels": m.source_labels,
                                })
                            })
                            .collect();
                        let extended: Vec<_> = set
                            .extended
                            .iter()
                            .map(|e| json!({"dimensionality": e.dimensionality, "labels": e.source_labels}))
                            .collect();
                        json!({
                            "file": path,
                            "molecules": molecules,
                            "extended": extended,
                            "cell_atoms": set.cell_atom_count,
                            "operations": set.symmetry_operation_count,
                            "dropped": set.dropped_disorder_labels,
                            "special_position_disorder": set.has_special_position_disorder,
                        })
                    }
                }
            }
        };
        println!("{line}");
    }
}
