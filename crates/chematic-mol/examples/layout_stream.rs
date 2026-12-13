//! Stream SMILES and return the same stereo-aware 2D coordinates as depict_data.
use std::io::{self, BufRead};

fn main() {
    for line in io::stdin().lock().lines() {
        let line = line.expect("read input line");
        let smiles = line.split_whitespace().next().unwrap_or("");
        let result = chematic_smiles::parse(smiles).map(|mol| {
            chematic_mol::stereo_depiction::with_stereo_depiction(&mol, |m, layout| {
                let coords: Vec<_> = layout.coords.iter().map(|p| [p.x, p.y]).collect();
                let bonds: Vec<_> = m.bonds().map(|(_, b)| [b.atom1.0, b.atom2.0]).collect();
                serde_json::json!({"coords": coords, "bonds": bonds})
            })
        });
        match result {
            Ok(value) => println!("{value}"),
            Err(error) => println!("{}", serde_json::json!({"error": error.to_string()})),
        }
    }
}
