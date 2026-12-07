use chematic_core::{Atom, AtomIdx, BondIdx, BondOrder, Element, MoleculeBuilder};
use chematic_smiles::cx::{parse_cxsmiles_with_wavy_origins, write_cxsmiles_with_wavy_origins};
use chematic_smiles::{parse_cxsmiles, rdkit_canonical_smiles};

#[test]
fn wavy_pairs_roundtrip_and_reject_invalid_states() {
    for input in [
        "C/C=C/C |w:1.0|",
        "C/C=C/C=C/C |w:3.2|",
        "C1CC2CCC1C2 |w:0.5|",
        "C[C@H](F)Cl |w:1.0|",
    ] {
        let (cx, origins) = parse_cxsmiles_with_wavy_origins(input).unwrap();
        let written = write_cxsmiles_with_wavy_origins(&cx, &origins).unwrap();
        let (again, starts) = parse_cxsmiles_with_wavy_origins(&written).unwrap();
        assert_eq!(starts.len(), origins.len());
        assert_eq!(
            rdkit_canonical_smiles(&again.mol).unwrap(),
            rdkit_canonical_smiles(&cx.mol).unwrap(),
            "{written}"
        );
        assert!(starts.iter().all(Option::is_some));
    }
    let (legacy, origins) = parse_cxsmiles_with_wavy_origins("C/C=C/C |w:0|").unwrap();
    assert_eq!(origins, [None]);
    assert!(write_cxsmiles_with_wavy_origins(&legacy, &origins).is_err());
    assert!(write_cxsmiles_with_wavy_origins(&legacy, &[]).is_err());
    assert!(write_cxsmiles_with_wavy_origins(&legacy, &[Some(AtomIdx(2))]).is_err());
    let (direct, starts) = parse_cxsmiles_with_wavy_origins("C/C=C/C |w:1.1|").unwrap();
    assert!(write_cxsmiles_with_wavy_origins(&direct, &starts).is_err());
    let (duplicate, starts) = parse_cxsmiles_with_wavy_origins("CC |w:0.0,1.0|").unwrap();
    assert!(write_cxsmiles_with_wavy_origins(&duplicate, &starts).is_err());
    let (group, starts) = parse_cxsmiles_with_wavy_origins("N[C@H](F)Cl |&1:1|").unwrap();
    assert!(write_cxsmiles_with_wavy_origins(&group, &starts).is_err());
}

#[test]
fn output_indices_follow_smiles_traversal_after_graph_edit() {
    let mut edited = parse_cxsmiles("C.N.N.F").unwrap();
    let mut builder = MoleculeBuilder::new();
    for e in [Element::C, Element::N, Element::N, Element::F] {
        builder.add_atom(Atom::new(e));
    }
    for (a, b, order) in [
        (0, 1, BondOrder::Single),
        (0, 3, BondOrder::Single),
        (1, 2, BondOrder::Double),
    ] {
        builder.add_bond(AtomIdx(a), AtomIdx(b), order).unwrap();
    }
    edited.mol = builder.build();
    edited.wavy_bonds = vec![BondIdx(1)];
    edited.atom_labels[3] = Some("fluorine".into());
    edited.atom_props.push(chematic_smiles::CxAtomProp {
        atom: AtomIdx(3),
        key: "note".into(),
        value: "wave".into(),
    });
    let output = write_cxsmiles_with_wavy_origins(&edited, &[Some(AtomIdx(3))]).unwrap();
    assert!(output.contains("w:3.2"), "{output}");
    let (read, origins) = parse_cxsmiles_with_wavy_origins(&output).unwrap();
    let origin = origins[0].unwrap();
    assert_eq!(read.mol.atom(origin).element, Element::F);
    assert_eq!(
        read.atom_labels[origin.0 as usize].as_deref(),
        Some("fluorine")
    );
    assert_eq!(read.atom_props[0].atom, origin);
}
