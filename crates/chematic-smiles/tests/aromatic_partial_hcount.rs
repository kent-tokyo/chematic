use chematic_core::AtomIdx;
use chematic_smiles::parse;

#[test]
fn explicit_single_aromatic_edges_keep_normal_hydrogen_counts() {
    for (smiles, expected) in [
        ("c1cc-ncc1", vec![1, 1, 1, 0, 1, 1]),
        ("c1cc-pcc1", vec![1, 1, 1, 0, 1, 1]),
        ("c1ccccc1", vec![1, 1, 1, 1, 1, 1]),
        ("[nH]1cccc1", vec![1, 1, 1, 1, 1]),
        ("Cn1cccc1", vec![3, 0, 1, 1, 1, 1]),
        ("[nH+]1ccccc1", vec![1, 1, 1, 1, 1, 1]),
    ] {
        let mol = parse(smiles).unwrap();
        let h: Vec<_> = (0..mol.atom_count())
            .map(|i| mol.implicit_hydrogen_count(AtomIdx(i as u32)))
            .collect();
        assert_eq!(h, expected, "{smiles}");
    }
}

#[test]
fn explicit_single_ring_bond_keeps_expected_formula() {
    assert_eq!(parse("c1cc-ncc1").unwrap().total_formula(), "C5H5N");
    assert_eq!(parse("c1cc-pcc1").unwrap().total_formula(), "C5H5P");
}
