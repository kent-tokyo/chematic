//! Dump `rdkit_mhfp_shingling` for each SMILES on stdin as one JSON line
//! (`null` when the port refuses), for comparison with RDKit's
//! `MHFPEncoder.CreateShinglingFromMol` (scripts/validation/rdkit_mhfp_parity.py).
use std::io::BufRead;

use chematic_smiles::rdkit::{RdkitMhfpShinglingParams, rdkit_mhfp_shingling};

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let mut p = RdkitMhfpShinglingParams::default();
    if let Some(r) = args.get(1) {
        p.radius = r.parse().expect("radius");
    }
    if let Some(m) = args.get(2) {
        p.min_radius = m.parse().expect("min_radius");
    }
    if let Some(flags) = args.get(3) {
        p.rings = flags.contains('r');
        p.isomeric = flags.contains('i');
        p.kekulize = flags.contains('k');
    }
    for line in std::io::stdin().lock().lines() {
        let line = line.expect("stdin");
        let smiles = line.split_whitespace().next().unwrap_or("");
        let out = chematic_smiles::parse(smiles)
            .ok()
            .and_then(|mol| rdkit_mhfp_shingling(&mol, &p).ok());
        match out {
            Some(s) => {
                let quoted: Vec<String> = s
                    .iter()
                    .map(|x| format!("\"{}\"", x.replace('\\', "\\\\").replace('"', "\\\"")))
                    .collect();
                println!("[{}]", quoted.join(","));
            }
            None => println!("null"),
        }
    }
}
