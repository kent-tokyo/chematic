//! A MOL block of a ring lone-pair stereocentre reads back as the same
//! configuration that SMILES declared.

use chematic_smiles::{canonical_smiles, parse};

#[test]
fn a_mol_block_keeps_the_configuration() {
    for smiles in [
        "C[S@+]1CC[C@H]1C",
        "C[P@]1CC[C@H]1C",
        "C[As@]1CC[C@H]1C",
        "C[N@]1C[C@H]1C",
    ] {
        let molecule = parse(smiles).unwrap();
        let block = chematic_mol::write_laid_out_mol(&molecule, &Default::default()).0;
        let (back, _) = chematic_mol::parse_mol(&block).unwrap();
        assert_eq!(
            canonical_smiles(&back),
            canonical_smiles(&molecule),
            "{smiles}\n{block}"
        );
    }
}
