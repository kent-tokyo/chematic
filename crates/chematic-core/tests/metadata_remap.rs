use chematic_core::{
    Atom, AtomIdx, BondIdx, BondOrder, Element, Molecule, MoleculeBuilder, RGroupLabel,
    STEREO_H_SENTINEL, STEREO_VACANT_SENTINEL, StereoGroup, StereoGroupKind,
};

fn four_atom_chain() -> Molecule {
    let mut builder = MoleculeBuilder::new();
    for element in [Element::C, Element::N, Element::O, Element::F] {
        builder.add_atom(Atom::new(element));
    }
    builder
        .add_bond(AtomIdx(0), AtomIdx(1), BondOrder::Single)
        .unwrap();
    builder
        .add_bond(AtomIdx(1), AtomIdx(2), BondOrder::Double)
        .unwrap();
    builder
        .add_bond(AtomIdx(2), AtomIdx(3), BondOrder::Single)
        .unwrap();
    builder.build()
}

#[test]
fn bulk_atom_removal_matches_descending_single_removals_for_every_subset() {
    let mut source = four_atom_chain();
    for index in 0..source.atom_count() {
        source.set_tag(AtomIdx(index as u32), Some(index as u16 + 1));
        source.set_stereo_neighbor_order(
            AtomIdx(index as u32),
            vec![0, 1, 2, 3, STEREO_H_SENTINEL, STEREO_VACANT_SENTINEL],
        );
    }
    source.set_r_group(AtomIdx(3), RGroupLabel::numbered(7).unwrap());
    for index in 0..source.bond_count() {
        let bond = BondIdx(index as u32);
        source.set_bond_direction(bond, BondOrder::Up);
        source.set_bond_direction_anchor(bond, AtomIdx(index as u32));
        source.set_bond_stereo_unspecified(bond);
    }
    source.add_stereo_group_with_bonds(
        StereoGroup::new(
            StereoGroupKind::And(2),
            vec![AtomIdx(0), AtomIdx(2), AtomIdx(3)],
        ),
        vec![BondIdx(0), BondIdx(2)],
    );
    for bits in 0..16 {
        let mask: Vec<_> = (0..4).map(|i| bits & (1 << i) != 0).collect();
        let mut expected = source.clone();
        for index in (0..mask.len()).rev() {
            if mask[index] {
                expected.remove_atom(AtomIdx(index as u32));
            }
        }
        let mut actual = source.clone();
        let remap = actual.remove_atoms_mask(&mask);
        let mut next = 0;
        let expected_remap: Vec<_> = mask
            .iter()
            .map(|&removed| {
                if removed {
                    None
                } else {
                    let mapped = AtomIdx(next);
                    next += 1;
                    Some(mapped)
                }
            })
            .collect();
        assert_eq!(remap, expected_remap, "mask={bits}");
        assert_eq!(
            actual.atoms().collect::<Vec<_>>(),
            expected.atoms().collect::<Vec<_>>(),
            "mask={bits}"
        );
        assert_eq!(
            actual.bonds().collect::<Vec<_>>(),
            expected.bonds().collect::<Vec<_>>(),
            "mask={bits}"
        );
        assert_eq!(
            actual.stereo_groups(),
            expected.stereo_groups(),
            "mask={bits}"
        );
        for i in 0..actual.atom_count() {
            let idx = AtomIdx(i as u32);
            assert_eq!(
                actual.neighbor_slice(idx),
                expected.neighbor_slice(idx),
                "mask={bits}"
            );
            assert_eq!(actual.atom_tag(idx), expected.atom_tag(idx), "mask={bits}");
            assert_eq!(
                actual.r_group_label(idx),
                expected.r_group_label(idx),
                "mask={bits}"
            );
            assert_eq!(
                actual.stereo_neighbor_order(idx),
                expected.stereo_neighbor_order(idx),
                "mask={bits}"
            );
        }
        for i in 0..actual.bond_count() {
            let idx = BondIdx(i as u32);
            assert_eq!(
                actual.bond_direction(idx),
                expected.bond_direction(idx),
                "mask={bits}"
            );
            assert_eq!(
                actual.bond_direction_anchor(idx),
                expected.bond_direction_anchor(idx),
                "mask={bits}"
            );
            assert_eq!(
                actual.bond_stereo_is_unspecified(idx),
                expected.bond_stereo_is_unspecified(idx),
                "mask={bits}"
            );
        }
        for i in 0..actual.stereo_groups().len() {
            assert_eq!(
                actual.stereo_group_bond_indices(i),
                expected.stereo_group_bond_indices(i),
                "mask={bits}"
            );
        }
    }
}

#[test]
fn removing_an_atom_remaps_every_indexed_metadata_sidecar() {
    let mut mol = four_atom_chain();
    mol.set_bond_direction(BondIdx(0), BondOrder::Up);
    mol.set_bond_direction(BondIdx(2), BondOrder::Down);
    mol.set_bond_direction_anchor(BondIdx(0), AtomIdx(0));
    mol.set_bond_direction_anchor(BondIdx(2), AtomIdx(3));
    mol.set_bond_stereo_unspecified(BondIdx(0));
    mol.set_bond_stereo_unspecified(BondIdx(2));
    mol.set_stereo_neighbor_order(
        AtomIdx(3),
        vec![AtomIdx(2).0, STEREO_H_SENTINEL, STEREO_VACANT_SENTINEL],
    );
    mol.set_r_group(AtomIdx(3), RGroupLabel::numbered(7).unwrap());
    mol.add_stereo_group_with_bonds(
        StereoGroup::new(StereoGroupKind::And(2), vec![AtomIdx(0), AtomIdx(3)]),
        vec![BondIdx(0), BondIdx(2)],
    );

    let remap = mol.remove_atom(AtomIdx(1));
    assert_eq!(
        remap,
        vec![Some(AtomIdx(0)), None, Some(AtomIdx(1)), Some(AtomIdx(2))]
    );
    assert_eq!(mol.atom_count(), 3);
    assert_eq!(mol.bond_count(), 1);
    assert_eq!(mol.bond_direction(BondIdx(0)), Some(BondOrder::Down));
    assert_eq!(mol.bond_direction_anchor(BondIdx(0)), Some(AtomIdx(2)));
    assert!(mol.bond_stereo_is_unspecified(BondIdx(0)));
    assert_eq!(
        mol.stereo_neighbor_order(AtomIdx(2)),
        Some(&[AtomIdx(1).0, STEREO_H_SENTINEL, STEREO_VACANT_SENTINEL][..])
    );
    assert_eq!(
        mol.r_group_label(AtomIdx(2)).and_then(RGroupLabel::number),
        Some(7)
    );
    assert_eq!(
        mol.stereo_groups()[0].atom_indices,
        vec![AtomIdx(0), AtomIdx(2)]
    );
    assert_eq!(mol.stereo_group_bond_indices(0), Some(&[BondIdx(0)][..]));
}

#[test]
fn removing_a_bond_drops_its_metadata_and_shifts_later_entries() {
    let mut mol = four_atom_chain();
    for (bond, direction, anchor) in [
        (BondIdx(0), BondOrder::Up, AtomIdx(0)),
        (BondIdx(1), BondOrder::Down, AtomIdx(1)),
        (BondIdx(2), BondOrder::Up, AtomIdx(2)),
    ] {
        mol.set_bond_direction(bond, direction);
        mol.set_bond_direction_anchor(bond, anchor);
        mol.set_bond_stereo_unspecified(bond);
    }
    mol.set_stereo_groups_with_bonds(vec![
        (
            StereoGroup::new(StereoGroupKind::Absolute, vec![AtomIdx(0)]),
            vec![BondIdx(0), BondIdx(1), BondIdx(2), BondIdx(2)],
        ),
        (
            StereoGroup::new(StereoGroupKind::Or(4), Vec::new()),
            vec![BondIdx(1)],
        ),
    ]);

    mol.remove_bond(BondIdx(1));
    assert_eq!(mol.bond_count(), 2);
    assert_eq!(mol.bond_direction(BondIdx(0)), Some(BondOrder::Up));
    assert_eq!(mol.bond_direction(BondIdx(1)), Some(BondOrder::Up));
    assert_eq!(mol.bond_direction_anchor(BondIdx(1)), Some(AtomIdx(2)));
    assert!(mol.bond_stereo_is_unspecified(BondIdx(0)));
    assert!(mol.bond_stereo_is_unspecified(BondIdx(1)));
    assert_eq!(
        mol.stereo_group_bond_indices(0),
        Some(&[BondIdx(0), BondIdx(1)][..])
    );
    assert_eq!(mol.stereo_groups().len(), 1);

    mol.clear_bond_direction(BondIdx(0));
    mol.clear_bond_stereo_unspecified(BondIdx(0));
    assert_eq!(mol.bond_direction(BondIdx(0)), None);
    assert!(!mol.bond_stereo_is_unspecified(BondIdx(0)));
}
