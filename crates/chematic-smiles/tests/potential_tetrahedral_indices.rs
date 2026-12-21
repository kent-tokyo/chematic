use chematic_core::{AtomIdx, MoleculeBuilder};
use chematic_smiles::{parse, rdkit_potential_tetrahedral_indices};

#[test]
fn reports_indices_in_original_order_after_hydrogen_suppression() {
    assert!(
        rdkit_potential_tetrahedral_indices(&MoleculeBuilder::new().build())
            .unwrap()
            .is_empty()
    );
    for (input, expected) in [
        ("CC1CCC(=CC)CC1", vec![1]),
        ("[H]C1(C)CCC(=CC)CC1", vec![1]),
        ("CC1CCCCC1", vec![]),
    ] {
        let mol = parse(input).unwrap();
        assert_eq!(
            rdkit_potential_tetrahedral_indices(&mol).unwrap(),
            expected,
            "{input}"
        );
        let order: Vec<_> = (0..mol.atom_count())
            .rev()
            .map(|n| AtomIdx(n as u32))
            .collect();
        let reordered = mol.renumber_atoms(&order).unwrap();
        let mut expected_reordered: Vec<_> =
            expected.iter().map(|&n| mol.atom_count() - n - 1).collect();
        expected_reordered.sort_unstable();
        let mut actual = rdkit_potential_tetrahedral_indices(&reordered).unwrap();
        actual.sort_unstable();
        assert_eq!(actual, expected_reordered, "renumbered {input}");
    }
}
