//! Line-oriented diagnostic: explicit-H ETversion 4 experimental matches.
use std::io::{self, BufRead};

use chematic_3d::rdkit_embed::gaussian_torsion_patterns::match_v4_experimental_torsions;
use serde_json::{Value, json};

fn main() {
    for line in io::stdin().lock().lines() {
        let line = line.expect("input line");
        let result = (|| -> Result<Value, String> {
            let mol = chematic_smiles::parse(&line).map_err(|e| format!("SMILES: {e:?}"))?;
            let mol = chematic_chem::add_hydrogens(&mol);
            let view =
                chematic_smiles::rdkit_mol_view(&mol).map_err(|e| format!("RDKit view: {e:?}"))?;
            let mut modes = Vec::new();
            for (small, macrocycles) in [(false, false), (true, false), (false, true), (true, true)]
            {
                let matches = match_v4_experimental_torsions(&view, small, macrocycles)
                    .map_err(|e| e.to_string())?;
                let matches: Vec<_> = matches
                    .into_iter()
                    .map(|m| {
                        json!({
                            "bondIndex":m.bond_index, "torsionIndex":m.parameter_index,
                            "smarts":m.smarts,"atomIndices":m.atoms,
                            "heights":m.peaks.iter().map(|p|p.height).collect::<Vec<_>>(),
                            "positions":m.peaks.iter().map(|p|p.position).collect::<Vec<_>>(),
                            "widths":m.peaks.iter().map(|p|p.width).collect::<Vec<_>>()
                        })
                    })
                    .collect();
                modes.push(json!({"small":small,"macro":macrocycles,"matches":matches}));
            }
            Ok(json!({"modes":modes,
                "atom_numbers": view.atoms.iter().map(|a| a.atomic_num).collect::<Vec<_>>(),
                "bonds": (0..view.num_bonds()).map(|i| {
                    let b=&view.bonds[i]; [b.begin.min(b.end), b.begin.max(b.end)]
                }).collect::<Vec<_>>()
            }))
        })();
        println!(
            "{}",
            match result {
                Ok(v) => v,
                Err(e) => json!({"error":e}),
            }
        );
    }
}
