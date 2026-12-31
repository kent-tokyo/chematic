use super::*;

#[test]
fn bridge_fragment_counters_and_attachment_order() {
    let source = chematic_smiles::parse("CCOC").unwrap();
    let result = fragment_single_bonds_checked(&source, &[BondIdx(2), BondIdx(0)], None).unwrap();
    assert_eq!(result.cuts_per_atom, [1, 1, 1, 1]);
    assert_eq!(result.molecule.atom_count(), 8);
    assert_eq!(result.molecule.bond_count(), 5);
    assert_eq!(
        result
            .attachments
            .iter()
            .map(|a| (a.anchor.0, a.dummy.0, a.isotope))
            .collect::<Vec<_>>(),
        [(3, 4, 2), (2, 5, 3), (1, 6, 0), (0, 7, 1)]
    );
    assert_eq!(source.atom_count(), 4);
    assert_eq!(source.bond_count(), 3);
}

#[test]
fn bridge_fragment_keeps_original_atoms_and_hydrogens() {
    for input in [
        "CCOC",
        "[13CH3:7]C(=O)O",
        "CC[NH3+]",
        "c1ccccc1CC#N",
        "[2H]OC",
    ] {
        let mol = chematic_smiles::parse(input).unwrap();
        for (index, bond) in mol.bonds() {
            if bond.order != BondOrder::Single || is_ring_bond(&mol, index) {
                continue;
            }
            let res = fragment_single_bonds_checked(&mol, &[index], Some(&[(7, 9)])).unwrap();
            for (a, atom) in mol.atoms() {
                let after = res.molecule.atom(a);
                assert_eq!(atom.element, after.element);
                assert_eq!(atom.charge, after.charge);
                assert_eq!(atom.isotope, after.isotope);
                assert_eq!(atom.atom_map, after.atom_map);
                assert_eq!(
                    mol.implicit_hydrogen_count(a),
                    res.molecule.implicit_hydrogen_count(a)
                );
            }
            assert_eq!(res.attachments[0].isotope, 7);
            assert_eq!(res.attachments[1].isotope, 9);
        }
    }
}

#[test]
fn bridge_fragment_refuses_unsupported_edits() {
    for (input, cuts) in [
        ("CCO", vec![BondIdx(2)]),
        ("CCO", vec![BondIdx(0), BondIdx(0)]),
        ("C=C", vec![BondIdx(0)]),
        ("C1CC1", vec![BondIdx(0)]),
        ("N[C@H](C)O", vec![BondIdx(0)]),
        ("C/C=C/C", vec![BondIdx(0)]),
        ("*CC", vec![BondIdx(1)]),
    ] {
        let mol = chematic_smiles::parse(input).unwrap();
        assert!(
            fragment_single_bonds_checked(&mol, &cuts, None).is_err(),
            "{input}"
        );
    }
    let mol = chematic_smiles::parse("CCO").unwrap();
    assert!(fragment_single_bonds_checked(&mol, &[BondIdx(0)], Some(&[])).is_err());
}

#[test]
fn bridge_fragment_empty_is_a_true_graph_noop() {
    let mol = chematic_smiles::parse("N[C@H](C)O").unwrap();
    let result = fragment_single_bonds_checked(&mol, &[], None).unwrap();
    assert_eq!(result.cuts_per_atom, [0, 0, 0, 0]);
    assert!(result.attachments.is_empty());
    assert_eq!(
        chematic_smiles::canonical_smiles(&mol),
        chematic_smiles::canonical_smiles(&result.molecule)
    );
}

/// The per-cut BFS is the oracle for the single low-link pass.
fn assert_flags_match_bfs(mol: &Molecule, context: &str) {
    let flags = ring_bond_flags(mol);
    assert_eq!(flags.len(), mol.bond_count());
    for (index, _) in mol.bonds() {
        assert_eq!(
            flags[index.0 as usize],
            is_ring_bond(mol, index),
            "{context}: bond {}",
            index.0
        );
    }
}

#[test]
fn low_link_ring_flags_match_bfs_on_molecules() {
    for input in [
        "C",
        "CCOC",
        "C1CC1",
        "c1ccccc1CC#N",
        "c1ccc2ccccc2c1",
        "C1CCC2(CC1)CCCC2",
        "C12C3C4C1C5C2C3C45",
        "c1ccccc1-c1ccccc1",
        "CC.C1CC1CC.[Na+]",
    ] {
        assert_flags_match_bfs(&chematic_smiles::parse(input).unwrap(), input);
    }
}

#[test]
fn low_link_ring_flags_match_bfs_on_random_graphs() {
    let mut state = 0x2545_f491_4f6c_dd1du64;
    let mut next = |bound: usize| {
        state ^= state << 13;
        state ^= state >> 7;
        state ^= state << 17;
        (state % bound as u64) as usize
    };
    for case in 0..2000 {
        let atoms = 2 + next(24);
        let mut mol = chematic_smiles::parse(&vec!["C"; atoms].join(".")).unwrap();
        for _ in 0..next(2 * atoms) {
            let (a, b) = (AtomIdx(next(atoms) as u32), AtomIdx(next(atoms) as u32));
            // Self-loops and parallel bonds are rejected by the molecule.
            let _ = mol.add_bond(a, b, BondOrder::Single);
        }
        assert_flags_match_bfs(&mol, &format!("case {case}"));
    }
}

#[test]
fn many_cuts_report_the_first_bad_cut() {
    // Twelve chain bonds followed by a three-membered ring.
    let mol = chematic_smiles::parse("CCCCCCCCCCCCC1CC1").unwrap();
    let ring = mol
        .bonds()
        .map(|(index, _)| index)
        .find(|&index| is_ring_bond(&mol, index))
        .unwrap();
    let bridges: Vec<BondIdx> = (0..10).map(BondIdx).collect();
    let result = fragment_single_bonds_checked(&mol, &bridges, None).unwrap();
    assert_eq!(result.attachments.len(), 20);

    let mut cuts = bridges.clone();
    cuts.extend([ring, BondIdx(0)]);
    let error = fragment_single_bonds_checked(&mol, &cuts, None)
        .err()
        .unwrap();
    assert_eq!(error.0, format!("bond {} is in a ring", ring.0));
}

#[test]
fn both_sides_of_the_low_link_switch_report_the_same_first_error() {
    // Nine chain bonds followed by a three-membered ring.
    let mol = chematic_smiles::parse("CCCCCCCCCC1CC1").unwrap();
    let ring = mol
        .bonds()
        .map(|(index, _)| index)
        .find(|&index| is_ring_bond(&mol, index))
        .unwrap();
    for (bad, expected) in [
        (ring, format!("bond {} is in a ring", ring.0)),
        // A duplicate before the ring cut wins.
        (BondIdx(0), "duplicate bond index 0".to_string()),
    ] {
        // Position 3 holds the first bad cut; the ring cut follows it.
        let mut long: Vec<BondIdx> = (0..3).map(BondIdx).collect();
        long.extend([bad, ring]);
        long.extend((3..7).map(BondIdx));
        assert_eq!(long.len(), LOW_LINK_MIN_CUTS);
        let short = &long[..LOW_LINK_MIN_CUTS - 1];
        for cuts in [short, &long[..]] {
            let error = fragment_single_bonds_checked(&mol, cuts, None)
                .err()
                .unwrap();
            assert_eq!(error.0, expected, "{} cuts", cuts.len());
        }
    }
}
