//! Stdin MOL to native canonical SMILES for the independent CIPVS referee.
use std::io::{self, Read};

fn main() {
    let mut block = String::new();
    io::stdin().read_to_string(&mut block).unwrap();
    let parsed = if block
        .lines()
        .nth(3)
        .is_some_and(|line| line.contains("V3000"))
    {
        chematic_mol::parse_mol_v3000(&block)
    } else {
        chematic_mol::parse_mol(&block)
    };
    match parsed {
        Ok((mol, _)) => println!("{}", chematic_smiles::canonical_smiles(&mol)),
        Err(error) => {
            eprintln!("{error}");
            std::process::exit(1);
        }
    }
}
