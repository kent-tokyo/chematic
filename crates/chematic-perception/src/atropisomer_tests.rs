use super::*;
use chematic_core::{Atom, Element, MoleculeBuilder};

/// Axis N0-N1 (bond 0); N0 carries C2 and C3, N1 carries C4 and C5, drawn
/// with the ortho atoms above and below the axis.
fn axis(order: BondOrder) -> Molecule {
    let mut b = MoleculeBuilder::new();
    for el in [
        Element::N,
        Element::N,
        Element::C,
        Element::C,
        Element::C,
        Element::C,
    ] {
        b.add_atom(Atom::new(el));
    }
    b.add_bond(AtomIdx(0), AtomIdx(1), order).unwrap();
    for (x, y) in [(0, 2), (0, 3), (1, 4), (1, 5)] {
        b.add_bond(AtomIdx(x), AtomIdx(y), BondOrder::Single)
            .unwrap();
    }
    b.build()
}

fn flat() -> Vec<Point3> {
    [
        (0.0, 0.0),
        (1.5, 0.0),
        (-0.75, 1.3),
        (-0.75, -1.3),
        (2.25, 1.3),
        (2.25, -1.3),
    ]
    .into_iter()
    .map(|(x, y)| Point3::new(x, y, 0.0))
    .collect()
}

fn wedges(list: &[(u32, u32, Wedge)]) -> HashMap<BondIdx, (AtomIdx, Wedge)> {
    list.iter()
        .map(|&(b, a, w)| (BondIdx(b), (AtomIdx(a), w)))
        .collect()
}

fn run(
    mol: &Molecule,
    list: &[(u32, u32, Wedge)],
    frame: AtropFrame<'_>,
) -> Vec<(BondIdx, Atropisomer)> {
    detect_atropisomers(mol, &wedges(list), &[true; 6], frame)
}

fn sense(mol: &Molecule, list: &[(u32, u32, Wedge)], frame: AtropFrame<'_>) -> Option<bool> {
    let found = run(mol, list, frame);
    assert!(found.len() <= 1);
    found.first().map(|(bond, atrop)| {
        assert_eq!(*bond, BondIdx(0));
        assert_eq!(atrop.references, [AtomIdx(2), AtomIdx(4)]);
        atrop.clockwise
    })
}

#[test]
fn without_coordinates_the_wedges_decide() {
    let mol = axis(BondOrder::Single);
    let none = AtropFrame::NoCoordinates;
    assert_eq!(sense(&mol, &[(1, 0, Wedge::Up)], none), Some(false));
    assert_eq!(sense(&mol, &[(1, 0, Wedge::Down)], none), Some(true));
    // A wedge on the second neighbour means the opposite for the first.
    assert_eq!(sense(&mol, &[(2, 0, Wedge::Down)], none), Some(false));
    assert_eq!(sense(&mol, &[(2, 0, Wedge::Up)], none), Some(true));
    // Wedges on both ends must disagree; agreeing ones are inconsistent.
    assert_eq!(
        sense(&mol, &[(1, 0, Wedge::Up), (3, 1, Wedge::Down)], none),
        Some(false)
    );
    assert_eq!(
        sense(&mol, &[(1, 0, Wedge::Up), (3, 1, Wedge::Up)], none),
        None
    );
    assert_eq!(
        sense(&mol, &[(1, 0, Wedge::Down), (3, 1, Wedge::Up)], none),
        Some(true)
    );
    // Both bonds of one end wedged the same way: RDKit gives up.
    assert_eq!(
        sense(&mol, &[(1, 0, Wedge::Up), (2, 0, Wedge::Up)], none),
        None
    );
    assert_eq!(
        sense(
            &mol,
            &[(1, 0, Wedge::Up), (4, 1, Wedge::Up), (3, 1, Wedge::Up)],
            none
        ),
        None
    );
}

#[test]
fn a_two_d_drawing_lifts_the_wedged_end() {
    let mol = axis(BondOrder::Single);
    let p = flat();
    assert_eq!(
        sense(&mol, &[(1, 0, Wedge::Up)], AtropFrame::TwoD(&p)),
        Some(false)
    );
    assert_eq!(
        sense(&mol, &[(1, 0, Wedge::Down)], AtropFrame::TwoD(&p)),
        Some(true)
    );
    // Inconsistent wedging on one end, or both ortho atoms on one side.
    assert_eq!(
        sense(
            &mol,
            &[(1, 0, Wedge::Up), (2, 0, Wedge::Up)],
            AtropFrame::TwoD(&p)
        ),
        None
    );
    let mut same_side = p.clone();
    same_side[3] = Point3::new(-0.75, 0.6, 0.0);
    assert_eq!(
        sense(&mol, &[(1, 0, Wedge::Up)], AtropFrame::TwoD(&same_side)),
        None
    );
    // A first neighbour on the axis line uses the other one, mirrored.
    let mut collinear = p.clone();
    collinear[2] = Point3::new(-1.5, 0.0, 0.0);
    assert_eq!(
        sense(&mol, &[(1, 0, Wedge::Up)], AtropFrame::TwoD(&collinear)),
        Some(false)
    );
    // Every neighbour on the line: no direction at all.
    let mut line = collinear.clone();
    line[3] = Point3::new(-2.0, 0.0, 0.0);
    assert_eq!(
        sense(&mol, &[(1, 0, Wedge::Up)], AtropFrame::TwoD(&line)),
        None
    );
    // No wedge reaches the plane: the projections are parallel.
    assert_eq!(
        sense(
            &mol,
            &[(1, 0, Wedge::Up), (3, 1, Wedge::Up)],
            AtropFrame::TwoD(&p)
        ),
        None
    );
    // A zero-length axis or missing coordinates.
    let mut stacked = p.clone();
    stacked[1] = stacked[0];
    assert_eq!(
        sense(&mol, &[(1, 0, Wedge::Up)], AtropFrame::TwoD(&stacked)),
        None
    );
    assert_eq!(
        sense(&mol, &[(1, 0, Wedge::Up)], AtropFrame::TwoD(&p[..1])),
        None
    );
}

#[test]
fn a_three_d_conformer_decides_by_itself() {
    let mol = axis(BondOrder::Single);
    let mut p = flat();
    p[2].z = 0.8;
    p[3].z = -0.8;
    let up = sense(&mol, &[(1, 0, Wedge::Up)], AtropFrame::ThreeD(&p));
    assert!(up.is_some());
    // The wedge kind does not matter in 3D, only the geometry.
    assert_eq!(
        sense(&mol, &[(1, 0, Wedge::Down)], AtropFrame::ThreeD(&p)),
        up
    );
    let mirror: Vec<Point3> = p.iter().map(|q| Point3::new(q.x, q.y, -q.z)).collect();
    assert_eq!(
        sense(&mol, &[(1, 0, Wedge::Up)], AtropFrame::ThreeD(&mirror)),
        up.map(|cw| !cw)
    );
    // An axis along z picks another frame seed; the answer is still defined.
    let along_z: Vec<Point3> = p.iter().map(|q| Point3::new(q.y, q.z, q.x)).collect();
    assert!(sense(&mol, &[(1, 0, Wedge::Up)], AtropFrame::ThreeD(&along_z)).is_some());
}

#[test]
fn only_single_bonds_between_sp2_ends_qualify() {
    let none = AtropFrame::NoCoordinates;
    assert!(run(&axis(BondOrder::Single), &[], none).is_empty());
    assert!(run(&axis(BondOrder::Double), &[(1, 0, Wedge::Up)], none).is_empty());
    // A wedge-marked or ring-free aromatic axis still counts.
    assert_eq!(
        sense(&axis(BondOrder::Up), &[(1, 0, Wedge::Up)], none),
        Some(false)
    );
    assert_eq!(
        sense(&axis(BondOrder::Aromatic), &[(1, 0, Wedge::Up)], none),
        Some(false)
    );
    // A wedge drawn on a double bond nominates nothing.
    let mut mol = axis(BondOrder::Single);
    mol.set_bond_order(BondIdx(1), BondOrder::Double);
    assert!(run(&mol, &[(1, 0, Wedge::Up)], none).is_empty());
    // Ends RDKit does not call sp2.
    let mol = axis(BondOrder::Single);
    let mut sp2 = [true; 6];
    sp2[1] = false;
    assert!(detect_atropisomers(&mol, &wedges(&[(1, 0, Wedge::Up)]), &sp2, none).is_empty());
    // An explicitly unknown axis (a wavy bond).
    let mut wavy = axis(BondOrder::Single);
    wavy.set_bond_stereo_unspecified(BondIdx(0));
    assert!(run(&wavy, &[(1, 0, Wedge::Up)], none).is_empty());
    // An end with nothing besides the axis.
    let mut bare = axis(BondOrder::Single);
    bare.remove_atoms_mask(&[false, false, false, false, true, true]);
    assert!(run(&bare, &[(1, 0, Wedge::Up)], none).is_empty());
}

#[test]
fn aromatic_ring_bonds_are_not_axes() {
    // Kekulé biphenyl, axis bond 6 (atoms 3-6). RDKit sees the Kekulé ring
    // single bonds as AROMATIC, so they are never axes.
    let mol = chematic_smiles::parse("C1=CC=C(C=C1)C1=CC=CC=C1").unwrap();
    let sp2 = vec![true; mol.atom_count()];
    let detect = |bond: u32, start: u32| {
        let list = wedges(&[(bond, start, Wedge::Up)]);
        detect_atropisomers(&mol, &list, &sp2, AtropFrame::NoCoordinates)
            .into_iter()
            .map(|(b, _)| b)
            .collect::<Vec<_>>()
    };
    // A wedge on ring bond 3 nominates the axis.
    assert_eq!(detect(3, 3), vec![BondIdx(6)]);
    // A wedge on the axis nominates ring bonds 2 (double) and 3 (aromatic).
    assert!(detect(6, 3).is_empty());
}
