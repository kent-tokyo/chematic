use chematic_core::{AtomIdx, BondIdx, BondOrder, Chirality};
use chematic_smiles::{parse_cxsmiles, rdkit_canonical_smiles};

#[test]
fn rdkit_wavy_pairs_mark_only_affected_double_bonds() {
    // RDKit 2026.09.3 canonical SMILES after parsing the same inputs.
    for (input, unknown, expected) in [
        ("C/C=C/C |w:1.1|", vec![1], "CC=CC"),
        ("C/C=C/C |w:1.0|", vec![1], "CC=CC"),
        ("C/C=C/C=C/C |w:1.1|", vec![1], "CC=C/C=C/C"),
        ("C/C=C/C=C/C |w:3.2|", vec![1, 3], "CC=CC=CC"),
        ("C/C=C/C=C/C |w:1.1,3.3|", vec![1, 3], "CC=CC=CC"),
    ] {
        let cx = parse_cxsmiles(input).unwrap();
        let marked: Vec<_> = cx
            .mol
            .bonds()
            .filter_map(|(idx, b)| {
                (b.order == BondOrder::Double && cx.mol.bond_stereo_is_unspecified(idx))
                    .then_some(idx.0)
            })
            .collect();
        assert_eq!(marked, unknown, "{input}");
        assert_eq!(
            rdkit_canonical_smiles(&cx.mol).unwrap(),
            expected,
            "{input}"
        );
    }
}

#[test]
fn wavy_start_clears_only_its_chiral_center_in_either_field_order() {
    for cx in [
        "N[C@H](F)[C@H](O)Cl |w:1.0,&1:1,3|",
        "N[C@H](F)[C@H](O)Cl |&1:1,3,w:1.0|",
    ] {
        let mol = parse_cxsmiles(cx).unwrap().mol;
        assert_eq!(mol.atom(AtomIdx(1)).chirality, Chirality::None);
        assert_ne!(mol.atom(AtomIdx(3)).chirality, Chirality::None);
        assert_eq!(mol.stereo_groups().len(), 1);
        assert_eq!(mol.stereo_groups()[0].atom_indices, vec![AtomIdx(3)]);
    }
}

#[test]
fn invalid_pairs_are_ignored_and_legacy_bond_indices_remain_supported() {
    let cx = parse_cxsmiles("C/C=C/C |w:0.1,99.1,1.99,1.0,2|").unwrap();
    assert_eq!(cx.wavy_bonds, vec![BondIdx(0), BondIdx(2)]);
    assert!(cx.mol.bond_stereo_is_unspecified(BondIdx(1)));
}
