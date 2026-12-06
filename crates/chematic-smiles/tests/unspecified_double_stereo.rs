use chematic_core::BondOrder;
use chematic_smiles::{canonical_smiles, parse, rdkit_canonical_smiles, write};

#[test]
fn unspecified_bond_does_not_serialize_as_specified() {
    // Expected canonical strings from RDKit 2026.09.3 for the same
    // configurations with explicit CXSMILES wavy bond annotations.
    for (input, marked, expected) in [
        ("C/C=C/C", vec![0], "CC=CC"),
        ("C/C=C/C=C/C", vec![0], "CC=C/C=C/C"),
        ("C/C=C/C=C/C", vec![1], "CC=C/C=C/C"),
        ("C/C=C\\C=C/C", vec![0], "CC=C/C=C\\C"),
        ("C/C=C/C=C/C", vec![0, 1], "CC=CC=CC"),
    ] {
        let mut mol = parse(input).unwrap();
        let doubles: Vec<_> = mol
            .bonds()
            .filter_map(|(i, b)| (b.order == BondOrder::Double).then_some(i))
            .collect();
        for index in marked {
            mol.set_bond_stereo_unspecified(doubles[index]);
        }
        for output in [
            write(&mol),
            canonical_smiles(&mol),
            rdkit_canonical_smiles(&mol).unwrap(),
        ] {
            let reparsed = parse(&output).unwrap();
            assert_eq!(
                rdkit_canonical_smiles(&reparsed).unwrap(),
                expected,
                "{input}: {output}"
            );
        }
    }
}

#[test]
fn unspecified_cumulene_does_not_keep_directional_geometry() {
    let mut mol = parse("C/C=C=C=C/C").unwrap();
    let axis = chematic_core::cumulene::planar_cumulenes(&mol);
    assert_eq!(axis.len(), 1);
    mol.set_bond_stereo_unspecified(axis[0].middle_bond);
    assert!(chematic_core::cumulene::planar_cumulenes(&mol).is_empty());
    for output in [write(&mol), canonical_smiles(&mol)] {
        assert!(!output.contains('/') && !output.contains('\\'), "{output}");
    }
}
