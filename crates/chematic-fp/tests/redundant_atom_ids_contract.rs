//! Per-atom Morgan identifiers with redundant environments kept.

use chematic_fp::rdkit_morgan_redundant_atom_ids;

#[test]
fn symmetric_atoms_share_identifiers_at_every_radius() {
    let mol = chematic_smiles::parse("CC(C)O").unwrap();
    for radius in 0..3 {
        let ids = rdkit_morgan_redundant_atom_ids(&mol, radius).unwrap();
        assert_eq!(ids.len(), 4);
        assert_eq!(ids[0], ids[2], "radius {radius}");
        assert_ne!(ids[0], ids[3], "radius {radius}");
    }
    let lone = chematic_smiles::parse("[Na+]").unwrap();
    assert_eq!(rdkit_morgan_redundant_atom_ids(&lone, 1).unwrap(), [0]);
    let empty = chematic_core::MoleculeBuilder::new().build();
    assert!(
        rdkit_morgan_redundant_atom_ids(&empty, 2)
            .unwrap()
            .is_empty()
    );
}
