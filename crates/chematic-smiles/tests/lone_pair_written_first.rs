//! A MOL file records a sulfur lone pair as the last entry of the neighbour
//! order. Writing that centre as the first atom must not mirror it.

use chematic_core::{Chirality, Molecule, MoleculeBuilder, STEREO_H_SENTINEL};
use chematic_smiles::{canonical_smiles, parse, write};

/// The same molecule with the lone pair recorded as the MOL readers do.
fn with_lone_pair_recorded(mol: &Molecule) -> Molecule {
    let mut out = MoleculeBuilder::from_molecule(mol);
    let mut centres = 0;
    for (idx, atom) in mol.atoms() {
        if atom.chirality == Chirality::None || mol.degree(idx) != 3 || atom.charge != 0 {
            continue;
        }
        let mut order = mol.stereo_neighbor_order(idx).unwrap().to_vec();
        order.push(STEREO_H_SENTINEL);
        out.set_stereo_neighbor_order(idx, order);
        centres += 1;
    }
    assert_eq!(centres, 1);
    out.build()
}

#[test]
fn recorded_lone_pair_does_not_change_the_written_configuration() {
    let mut written_first = 0;
    for smiles in [
        "CCCC#CCO[S@@](=O)c1ccccc1",
        "CCCC#CCO[S@](=O)c1ccccc1",
        "CC(C)[Se@@](=O)c1ccccc1",
        "CC(C)[Se@](=O)c1ccccc1",
        "C[S@](=O)c1ccccc1",
        "[S@](=O)(C)OC",
        "O=[S@@]1CCC(C)O1",
    ] {
        let plain = parse(smiles).unwrap();
        let recorded = with_lone_pair_recorded(&plain);
        let out = canonical_smiles(&recorded);
        written_first += usize::from(out.starts_with("[S@") || out.starts_with("[Se@"));
        assert_eq!(out, canonical_smiles(&plain), "{smiles}");
        assert_eq!(
            canonical_smiles(&parse(&write(&recorded)).unwrap()),
            canonical_smiles(&plain),
            "{smiles}"
        );
    }
    assert!(written_first > 0, "no case writes the centre first");
}
