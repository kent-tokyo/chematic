//! Print every resonance structure of each SMILES on stdin as JSON lines:
//! `{"smiles":..,"structures":[[[charges],[bond orders],[hydrogens]],..]}`.
//! The argument is a flag set in RDKit's `ResonanceFlags` bits.

use std::io::BufRead;

use chematic_chem::{ResonanceOptions, enumerate_resonance};
use chematic_core::{BondOrder, implicit_hcount};

fn main() {
    let flags: u32 = std::env::args()
        .nth(1)
        .and_then(|a| a.parse().ok())
        .unwrap_or(0);
    let options = ResonanceOptions {
        allow_incomplete_octets: flags & 1 != 0,
        allow_charge_separation: flags & 2 != 0,
        kekule_all: flags & 4 != 0,
        unconstrained_cations: flags & 8 != 0,
        unconstrained_anions: flags & 16 != 0,
        ..Default::default()
    };
    for line in std::io::stdin().lock().lines() {
        let smiles = line.expect("stdin");
        let result = chematic_smiles::parse(&smiles)
            .map_err(|e| e.to_string())
            .and_then(|m| enumerate_resonance(&m, &options).map_err(|e| e.to_string()));
        match result {
            Err(error) => println!("{{\"error\":{error:?}}}"),
            Ok(resonance) => {
                let structures: Vec<String> = resonance
                    .iter()
                    .map(|m| {
                        let charges: Vec<i8> = m.atoms().map(|(_, a)| a.charge).collect();
                        let bonds: Vec<u8> = m
                            .rdkit_bond_order()
                            .into_iter()
                            .map(|b| match m.bond(b).order {
                                BondOrder::Double => 2,
                                BondOrder::Triple => 3,
                                _ => 1,
                            })
                            .collect();
                        let h: Vec<u8> = m.atoms().map(|(i, _)| implicit_hcount(&m, i)).collect();
                        format!("[{charges:?},{bonds:?},{h:?}]")
                    })
                    .collect();
                println!("{{\"structures\":[{}]}}", structures.join(","));
            }
        }
    }
}
