use super::*;
use crate::bond::Atropisomer;

/// Axis 0-1 (bond 0); atom 0 carries 2 and 3, atom 1 carries 4 and 5.
fn axis() -> Molecule {
    let mut b = MoleculeBuilder::new();
    for _ in 0..6 {
        b.add_atom(Atom::new(Element::C));
    }
    for (x, y) in [(0, 1), (0, 2), (0, 3), (1, 4), (1, 5)] {
        b.add_bond(AtomIdx(x), AtomIdx(y), BondOrder::Single)
            .unwrap();
    }
    b.set_atropisomer(BondIdx(0), atrop(2, 4, true));
    b.build()
}

fn atrop(r0: u32, r1: u32, clockwise: bool) -> Atropisomer {
    Atropisomer {
        references: [AtomIdx(r0), AtomIdx(r1)],
        clockwise,
    }
}

#[test]
fn accessors_list_set_and_clear() {
    let mut mol = axis();
    assert!(mol.has_atropisomers());
    assert_eq!(mol.atropisomer(BondIdx(0)), Some(atrop(2, 4, true)));
    assert_eq!(mol.atropisomer(BondIdx(1)), None);
    mol.set_atropisomer(BondIdx(3), atrop(0, 4, false));
    assert_eq!(
        mol.atropisomers(),
        vec![
            (BondIdx(0), atrop(2, 4, true)),
            (BondIdx(3), atrop(0, 4, false))
        ]
    );
    mol.clear_atropisomer(BondIdx(0));
    mol.clear_atropisomer(BondIdx(3));
    assert!(!mol.has_atropisomers());
}

#[test]
fn rdkit_sense_follows_the_lowest_neighbours() {
    let mut mol = axis();
    assert_eq!(mol.atropisomer_rdkit_clockwise(BondIdx(0)), Some(true));
    mol.set_atropisomer(BondIdx(0), atrop(3, 4, true));
    assert_eq!(mol.atropisomer_rdkit_clockwise(BondIdx(0)), Some(false));
    mol.set_atropisomer(BondIdx(0), atrop(3, 5, true));
    assert_eq!(mol.atropisomer_rdkit_clockwise(BondIdx(0)), Some(true));
    // References listed far end first are matched to their own ends.
    mol.set_atropisomer(BondIdx(0), atrop(5, 2, true));
    assert_eq!(mol.atropisomer_rdkit_clockwise(BondIdx(0)), Some(false));
    // A reference that is not a neighbour of either end is meaningless.
    mol.set_atropisomer(BondIdx(0), atrop(1, 4, true));
    assert_eq!(mol.atropisomer_rdkit_clockwise(BondIdx(0)), None);
    assert_eq!(mol.atropisomer_rdkit_clockwise(BondIdx(1)), None);
}

#[test]
fn swapping_a_reference_flips_the_sense() {
    assert_eq!(
        atrop(2, 4, true).with_reference_swapped(1, AtomIdx(5)),
        atrop(2, 5, false)
    );
}

#[test]
fn removing_a_reference_reseats_it_and_keeps_the_configuration() {
    let mut mol = axis();
    let before = mol.atropisomer_rdkit_clockwise(BondIdx(0));
    mol.remove_atom(AtomIdx(2));
    // Atom 3 became 2 and atom 4 became 3; the sense flips with the reference.
    assert_eq!(mol.atropisomer(BondIdx(0)), Some(atrop(2, 3, false)));
    // RDKit's own reference moved the same way, so its tag flips too.
    assert_eq!(
        mol.atropisomer_rdkit_clockwise(BondIdx(0)),
        before.map(|cw| !cw)
    );

    let mut mol = axis();
    mol.remove_atoms_mask(&[false, false, true, false, false, true]);
    assert_eq!(mol.atropisomer(BondIdx(0)), Some(atrop(2, 3, false)));

    // Both neighbours of one end gone: nothing to refer to.
    let mut mol = axis();
    mol.remove_atoms_mask(&[false, false, true, true, false, false]);
    assert!(!mol.has_atropisomers());

    // Removing an axis atom drops the bond and its configuration.
    let mut mol = axis();
    mol.remove_atom(AtomIdx(1));
    assert!(!mol.has_atropisomers());
}

#[test]
fn removing_bonds_shifts_or_drops_the_configuration() {
    let mut mol = axis();
    mol.set_atropisomer(BondIdx(3), atrop(0, 4, true));
    mol.remove_bond(BondIdx(2));
    assert_eq!(
        mol.atropisomers(),
        vec![
            (BondIdx(0), atrop(2, 4, true)),
            (BondIdx(2), atrop(0, 4, true))
        ]
    );
    mol.remove_bond(BondIdx(0));
    assert_eq!(mol.atropisomers(), vec![(BondIdx(1), atrop(0, 4, true))]);
}

#[test]
fn bond_order_changes_keep_only_single_like_axes() {
    let mut mol = axis();
    mol.set_bond_order(BondIdx(0), BondOrder::Aromatic);
    assert!(mol.has_atropisomers());
    mol.set_bond_order(BondIdx(0), BondOrder::Double);
    assert!(!mol.has_atropisomers());

    let mut mol = axis();
    mol.set_dative_bond(BondIdx(0), AtomIdx(1));
    assert!(!mol.has_atropisomers());
}

#[test]
fn copies_and_rebuilds_keep_the_configuration() {
    let mol = axis();
    assert_eq!(
        MoleculeBuilder::from_molecule(&mol).build().atropisomers(),
        mol.atropisomers()
    );
    let mut builder = MoleculeBuilder::new();
    for _ in 0..6 {
        builder.add_atom(Atom::new(Element::C));
    }
    builder.copy_bond_directions_from(&mol);
    assert_eq!(builder.build().atropisomers(), mol.atropisomers());
    assert_eq!(
        mol.atoms_bonds_and_stereo_copy().unwrap().atropisomers(),
        mol.atropisomers()
    );
}

#[test]
fn renumbering_moves_the_references() {
    let mol = axis();
    let order: Vec<AtomIdx> = [5, 4, 3, 2, 1, 0].into_iter().map(AtomIdx).collect();
    let renumbered = mol.renumber_atoms(&order).unwrap();
    assert_eq!(renumbered.atropisomer(BondIdx(0)), Some(atrop(3, 1, true)));
}

#[test]
fn subgraphs_and_combinations_carry_the_configuration() {
    let mol = axis();
    let (without, _) = mol.with_atom_removed(AtomIdx(4));
    assert_eq!(without.atropisomer(BondIdx(0)), Some(atrop(2, 4, false)));
    let (without_axis, _) = mol.with_atom_removed(AtomIdx(0));
    assert!(!without_axis.has_atropisomers());

    let order: Vec<AtomIdx> = [0, 1, 3, 4, 5].into_iter().map(AtomIdx).collect();
    let (kept, map) = mol.retain_atoms(&order, &[]).unwrap();
    let axis_bond = map.bond(BondIdx(0)).unwrap();
    assert_eq!(kept.atropisomer(axis_bond), Some(atrop(2, 3, false)));
    let (dropped, _) = mol.retain_atoms(&order, &[BondIdx(0)]).unwrap();
    assert!(!dropped.has_atropisomers());

    let (combined, map) = mol.append_molecule(&mol);
    let copy = map.bond(BondIdx(0)).unwrap();
    assert_eq!(combined.atropisomer(BondIdx(0)), Some(atrop(2, 4, true)));
    assert_eq!(combined.atropisomer(copy), Some(atrop(8, 10, true)));
}
