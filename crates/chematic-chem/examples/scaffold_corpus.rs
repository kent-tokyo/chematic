//! Emit one scaffold SMILES per input line for independent differential checks.
use std::io::{self, BufRead};
fn main() {
    for line in io::stdin().lock().lines() {
        let line = line.expect("input read error");
        match chematic_smiles::parse(line.trim()) {
            Ok(mol) => println!(
                "{}",
                chematic_smiles::write(&chematic_chem::murcko_scaffold(&mol))
            ),
            Err(_) => println!("<parse-error>"),
        }
    }
}
