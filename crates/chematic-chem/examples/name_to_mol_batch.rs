//! Read one name per line from stdin and write its canonical SMILES, or an
//! empty field and the error, for `scripts/validation/name_structure`.

use std::io::BufRead;

fn main() -> Result<(), Box<dyn std::error::Error>> {
    for line in std::io::stdin().lock().lines() {
        match chematic_chem::name_to_mol(&line?) {
            Ok(molecule) => println!("{}", chematic_smiles::canonical_smiles(&molecule)),
            Err(error) => println!("\t{error}"),
        }
    }
    Ok(())
}
