//! Line-oriented diagnostic for sequential Gaussian ETDG embedding.
use chematic_3d::rdkit_embed::{
    RdkitEmbedOptions, etkdg_embed_molecule_corrected, rdkit_embed_initial_molecule,
    rdkit_embed_molecule,
};
use serde_json::json;
use std::io::{self, BufRead};
fn main() {
    for line in io::stdin().lock().lines() {
        let line = line.expect("input line");
        let row: serde_json::Value = serde_json::from_str(&line).expect("JSON input");
        let smiles = row["smiles"].as_str().expect("SMILES");
        let seed = row["seed"].as_i64().expect("seed") as i32;
        let small = row["small"].as_bool().unwrap_or(false);
        let macrocycles = row["macro"].as_bool().unwrap_or(true);
        let result = (|| -> Result<_, String> {
            let mol = chematic_smiles::parse(smiles).map_err(|e| format!("SMILES: {e:?}"))?;
            let mol = chematic_chem::add_hydrogens(&mol);
            let options = RdkitEmbedOptions {
                et_version: 4,
                random_seed: seed,
                use_basic_knowledge: row["basic"].as_bool().unwrap_or(false),
                use_exp_torsion_angle_prefs: row["exp"].as_bool().unwrap_or(true),
                use_small_ring_torsions: small,
                use_macrocycle_torsions: macrocycles,
                ..RdkitEmbedOptions::default()
            };
            let coordinates = if row["initial"].as_bool().unwrap_or(false) {
                rdkit_embed_initial_molecule(&mol, &options)
            } else if row["corrected"].as_bool().unwrap_or(false) {
                etkdg_embed_molecule_corrected(&mol, &options)
            } else {
                rdkit_embed_molecule(&mol, &options)
            }
            .map_err(|e| e.to_string())?;
            let view = chematic_smiles::rdkit_mol_view(&mol).map_err(|e| format!("view: {e:?}"))?;
            Ok(
                json!({"coords":coordinates,"atom_numbers":view.atoms.iter().map(|a|a.atomic_num).collect::<Vec<_>>(),
                "bonds":(0..view.num_bonds()).map(|i|{ let b=&view.bonds[i]; [b.begin.min(b.end), b.begin.max(b.end)] }).collect::<Vec<_>>() }),
            )
        })();
        println!(
            "{}",
            match result {
                Ok(v) => v,
                Err(error) => json!({"error":error}),
            }
        );
    }
}
