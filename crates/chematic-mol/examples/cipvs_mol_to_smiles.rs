//! Stdin MOL to native canonical SMILES for the independent CIPVS referee.
use std::io::{self, Read};

fn main() {
    let mut block = String::new();
    io::stdin().read_to_string(&mut block).unwrap();
    match chematic_mol::parse_mol(&block) {
        Ok((mol, _)) => println!("{}", chematic_smiles::canonical_smiles(&mol)),
        Err(error) => {
            eprintln!("{error}");
            std::process::exit(1);
        }
    }
}
