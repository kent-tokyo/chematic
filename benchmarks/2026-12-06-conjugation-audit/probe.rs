use std::io::{self, BufRead};
use chematic_core::BondIdx;
fn main() {
    for line in io::stdin().lock().lines() {
        let line = line.unwrap();
        let (index, smiles) = line.split_once('\t').unwrap();
        let mol = chematic_smiles::parse(smiles).ok().and_then(|m| chematic_smiles::rdkit_parsed_molecule(&m));
        match mol {
            Some(mol) => {
                let atoms = mol.atoms().map(|(_, a)| if a.wildcard {0} else {a.element.atomic_number()}).map(|v|v.to_string()).collect::<Vec<_>>().join(",");
                let bonds = (0..mol.bond_count()).map(|i| {
                    let id = BondIdx(i as u32);
                    let b = mol.bond(id);
                    let (a, c) = (b.atom1.0.min(b.atom2.0), b.atom1.0.max(b.atom2.0));
                    format!("{a},{c},{}", u8::from(chematic_smarts::rdkit_bond_is_conjugated(&mol, id)))
                }).collect::<Vec<_>>().join(";");
                println!("{index}\t{atoms}\t{bonds}");
            }
            None => println!("{index}\tERROR\tparse or perception"),
        }
    }
}
