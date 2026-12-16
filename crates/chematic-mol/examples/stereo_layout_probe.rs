//! Emit final stereo-depiction coordinates for benchmark comparison.
//!
//! Reads SMILES (first whitespace-delimited field) from standard input and
//! writes one JSON object per line, preserving input row indices and errors.
//! Pass `--mol-block` to also emit a laid-out V2000 block for stereo checks.
use std::io::{self, BufRead};

use chematic_mol::stereo_depiction::with_stereo_depiction;
use serde_json::json;

fn main() {
    let mut include_mol_block = false;
    for arg in std::env::args().skip(1) {
        if arg == "--mol-block" {
            include_mol_block = true;
        } else {
            eprintln!("unknown argument: {arg}");
            std::process::exit(2);
        }
    }
    for (row, line) in io::stdin().lock().lines().enumerate() {
        let line = line.expect("read input line");
        let Some(smiles) = line.split_whitespace().next() else {
            println!("{}", json!({"row": row, "error": "empty"}));
            continue;
        };
        let mol = match chematic_smiles::parse(smiles) {
            Ok(mol) => mol,
            Err(error) => {
                println!(
                    "{}",
                    json!({"row": row, "smiles": smiles, "error": error.to_string()})
                );
                continue;
            }
        };
        let points: Vec<_> = with_stereo_depiction(&mol, |_, layout| {
            layout.coords.iter().map(|p| [p.x, p.y]).collect()
        });
        let atoms: Vec<_> = mol
            .atoms()
            .map(|(_, atom)| {
                if atom.wildcard {
                    0
                } else {
                    atom.element.atomic_number()
                }
            })
            .collect();
        let bonds: Vec<_> = mol.bonds().map(|(_, b)| [b.atom1.0, b.atom2.0]).collect();
        let mut result =
            json!({"row": row, "smiles": smiles, "points": points, "atoms": atoms, "bonds": bonds});
        if include_mol_block {
            let (block, _) =
                chematic_mol::write_laid_out_mol(&mol, &chematic_mol::MolMetadata::default());
            result["mol_block"] = json!(block);
        }
        println!("{result}");
    }
}
