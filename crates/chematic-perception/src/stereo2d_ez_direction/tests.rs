use super::*;
use crate::stereo2d::cip_ez_descriptor;
use chematic_core::{Atom, CipCode, Element, MoleculeBuilder};

/// Read a substituent's "up"-ness back the same way
/// `chematic_chem::cip::substituent_is_up` does (literal `Up`/`Down`
/// bond order, or the `bond_direction` stash), so tests can verify this
/// module's convention round-trips to the same Z/E verdict the legacy
/// CIP engine (`cip_ez_descriptor`) computes directly from the same
/// coordinates -- without chematic-perception depending on
/// chematic-chem.
fn stored_is_up(mol: &Molecule, alkene_end: AtomIdx, sub_bond: BondIdx) -> Option<bool> {
    let bond = mol.bond(sub_bond);
    let effective = mol.bond_direction(sub_bond).unwrap_or(bond.order);
    match effective {
        BondOrder::Up => Some(bond.atom1 == alkene_end),
        BondOrder::Down => Some(bond.atom1 != alkene_end),
        _ => None,
    }
}

/// but-2-ene skeleton (`Me0-C1=C2-Me3`) with the given 2D layout,
/// returning `(mol, coords, double_bond_idx)`.
fn but2ene(
    c0: (f64, f64),
    c1: (f64, f64),
    c2: (f64, f64),
    c3: (f64, f64),
) -> (Molecule, Vec<(f64, f64)>, BondIdx) {
    let mut b = MoleculeBuilder::new();
    let m0 = b.add_atom(Atom::new(Element::C));
    let m1 = b.add_atom(Atom::new(Element::C));
    let m2 = b.add_atom(Atom::new(Element::C));
    let m3 = b.add_atom(Atom::new(Element::C));
    b.add_bond(m0, m1, BondOrder::Single).unwrap();
    let db = b.add_bond(m1, m2, BondOrder::Double).unwrap();
    b.add_bond(m2, m3, BondOrder::Single).unwrap();
    (b.build(), vec![c0, c1, c2, c3], db)
}

#[test]
fn z_but2ene_assigns_and_matches_legacy_cip_engine() {
    // Same coordinates as `stereo2d::tests::test_ez_but2ene_z`.
    let (mut mol, coords, db) = but2ene((-0.866, 0.5), (0.0, 0.0), (1.5, 0.0), (2.366, 0.5));
    let legacy = cip_ez_descriptor(&mol, db, &coords);
    assert_eq!(legacy, Some(CipCode::Z));

    let diagnostics = apply_ez_directions_from_2d_with_diagnostics(&mut mol, &coords);
    assert!(diagnostics.is_empty(), "{diagnostics:?}");

    let bond = mol.bond(db);
    let (c1, c2) = (bond.atom1, bond.atom2);
    let sub1 = mol.bond_between(c1, AtomIdx(0)).unwrap().0;
    let sub2 = mol.bond_between(c2, AtomIdx(3)).unwrap().0;
    assert!(mol.bond_direction(sub1).is_some());
    assert!(mol.bond_direction(sub2).is_some());
    let up1 = stored_is_up(&mol, c1, sub1).unwrap();
    let up2 = stored_is_up(&mol, c2, sub2).unwrap();
    let reconstructed = if up1 == up2 { CipCode::Z } else { CipCode::E };
    assert_eq!(
        reconstructed,
        legacy.unwrap(),
        "direction convention must reproduce the legacy CIP engine's own Z/E verdict"
    );
    // The double bond's own order is never touched.
    assert_eq!(mol.bond(db).order, BondOrder::Double);
}

#[test]
fn e_but2ene_assigns_and_matches_legacy_cip_engine() {
    let (mut mol, coords, db) = but2ene((-0.866, 0.5), (0.0, 0.0), (1.5, 0.0), (2.366, -0.5));
    let legacy = cip_ez_descriptor(&mol, db, &coords);
    assert_eq!(legacy, Some(CipCode::E));

    apply_ez_directions_from_2d(&mut mol, &coords);
    let bond = mol.bond(db);
    let (c1, c2) = (bond.atom1, bond.atom2);
    let sub1 = mol.bond_between(c1, AtomIdx(0)).unwrap().0;
    let sub2 = mol.bond_between(c2, AtomIdx(3)).unwrap().0;
    let up1 = stored_is_up(&mol, c1, sub1).unwrap();
    let up2 = stored_is_up(&mol, c2, sub2).unwrap();
    let reconstructed = if up1 == up2 { CipCode::Z } else { CipCode::E };
    assert_eq!(reconstructed, legacy.unwrap());
}

#[test]
fn terminal_alkene_not_requested() {
    // CH2=CH-CH3 (propene): one end (=CH2) has zero non-double-bond
    // heavy-atom substituents.
    let mut b = MoleculeBuilder::new();
    let c0 = b.add_atom(Atom::new(Element::C)); // =CH2
    let c1 = b.add_atom(Atom::new(Element::C));
    let c2 = b.add_atom(Atom::new(Element::C)); // methyl
    b.add_bond(c0, c1, BondOrder::Double).unwrap();
    b.add_bond(c1, c2, BondOrder::Single).unwrap();
    let mut mol = b.build();
    let coords = vec![(0.0, 0.0), (1.5, 0.0), (2.366, 0.5)];
    let diagnostics = apply_ez_directions_from_2d_with_diagnostics(&mut mol, &coords);
    assert!(diagnostics.is_empty());
    assert!(mol.bond_direction(BondIdx(1)).is_none());
}

#[test]
fn carbonyl_not_requested() {
    // CH3-CH=O: the oxygen end has zero non-double-bond substituents.
    let mut b = MoleculeBuilder::new();
    let c0 = b.add_atom(Atom::new(Element::C));
    let c1 = b.add_atom(Atom::new(Element::C));
    let o = b.add_atom(Atom::new(Element::O));
    b.add_bond(c0, c1, BondOrder::Single).unwrap();
    b.add_bond(c1, o, BondOrder::Double).unwrap();
    let mut mol = b.build();
    let coords = vec![(-1.0, 0.0), (0.0, 0.0), (0.5, 1.0)];
    let diagnostics = apply_ez_directions_from_2d_with_diagnostics(&mut mol, &coords);
    assert!(diagnostics.is_empty());
}

#[test]
fn carbonyl_dative_attachment_does_not_create_ez_stereo() {
    // RDKit-written V3000 for CC(N)=[O]->[Na]: the oxygen-to-sodium
    // coordinate bond must not make the carbonyl oxygen an E/Z terminus.
    let mut b = MoleculeBuilder::new();
    let methyl = b.add_atom(Atom::new(Element::C));
    let carbonyl = b.add_atom(Atom::new(Element::C));
    let amine = b.add_atom(Atom::new(Element::N));
    let oxygen = b.add_atom(Atom::new(Element::O));
    let sodium = b.add_atom(Atom::new(Element::NA));
    let methyl_bond = b.add_bond(methyl, carbonyl, BondOrder::Single).unwrap();
    let amine_bond = b.add_bond(carbonyl, amine, BondOrder::Single).unwrap();
    b.add_bond(carbonyl, oxygen, BondOrder::Double).unwrap();
    let dative_bond = b.add_bond(oxygen, sodium, BondOrder::Dative).unwrap();
    let mut mol = b.build();
    let coords = vec![
        (-1.818653, 0.75),
        (-0.519615, 0.0),
        (-0.519615, -1.5),
        (0.779423, 0.75),
        (2.078461, 0.0),
    ];
    let diagnostics = apply_ez_directions_from_2d_with_diagnostics(&mut mol, &coords);
    assert!(diagnostics.is_empty());
    for bond in [methyl_bond, amine_bond, dative_bond] {
        assert_eq!(mol.bond_direction(bond), None);
    }

    // The same topology gate is shared by 3D conformer perception.
    let mut from_3d = mol.clone();
    let coords_3d: Vec<_> = coords.iter().map(|&(x, y)| (x, y, 0.0)).collect();
    let diagnostics_3d = apply_ez_directions_from_3d(&mut from_3d, &coords_3d);
    assert!(diagnostics_3d.is_empty());
    for bond in [methyl_bond, amine_bond, dative_bond] {
        assert_eq!(from_3d.bond_direction(bond), None);
    }
}

#[test]
fn equivalent_substituents_not_requested() {
    // (CH3)2C=CH-CH3, 2-methyl-2-butene: the disubstituted end carries
    // two plain, topologically-identical methyl groups -- confirmed
    // against a live RDKit 2026.03.3 oracle (B0 diagnosis) to set NO
    // BondDir/Stereo and print NO `/`/`\` at all, matching this
    // assertion.
    let mut b = MoleculeBuilder::new();
    let center = b.add_atom(Atom::new(Element::C));
    let me_a = b.add_atom(Atom::new(Element::C));
    let me_b = b.add_atom(Atom::new(Element::C));
    let ch = b.add_atom(Atom::new(Element::C));
    let me_c = b.add_atom(Atom::new(Element::C));
    b.add_bond(center, me_a, BondOrder::Single).unwrap();
    b.add_bond(center, me_b, BondOrder::Single).unwrap();
    let db = b.add_bond(center, ch, BondOrder::Double).unwrap();
    b.add_bond(ch, me_c, BondOrder::Single).unwrap();
    let mut mol = b.build();
    let coords = vec![
        (0.0, 0.0),
        (-0.866, 0.5),
        (-0.866, -0.5),
        (1.5, 0.0),
        (2.366, 0.5),
    ];
    let diagnostics = apply_ez_directions_from_2d_with_diagnostics(&mut mol, &coords);
    assert!(diagnostics.is_empty(), "{diagnostics:?}");
    for bidx in 0..mol.bond_count() {
        assert!(mol.bond_direction(BondIdx(bidx as u32)).is_none());
    }
    let _ = db;
}

#[test]
fn alkene_branches_distinguish_opposite_tetrahedral_roots() {
    // Both branches have the same atom graph. Their configurations differ
    // only in the first example: swapping the branch ligand order reverses
    // the meaning of an otherwise identical @ marker.
    for (smi, equivalent) in [
        (r"CC=C([C@H](Cl)C)[C@H](C)Cl", false),
        (r"CC=C([C@H](Cl)C)[C@@H](C)Cl", true),
        (r"CC=C(C(Cl)C)C(Cl)C", true),
    ] {
        let original = chematic_smiles::parse(smi).unwrap();
        let n = original.atom_count();
        for shift in 0..n {
            let order: Vec<_> = (0..n).map(|i| AtomIdx(((i + shift) % n) as u32)).collect();
            let mol = original.renumber_atoms(&order).unwrap();
            let (_, db) = mol
                .bonds()
                .find(|(_, b)| b.order == BondOrder::Double)
                .unwrap();
            let end = [db.atom1, db.atom2]
                .into_iter()
                .find(|&idx| mol.neighbors(idx).count() == 3)
                .unwrap();
            let other = if end == db.atom1 { db.atom2 } else { db.atom1 };
            let subs: Vec<_> = mol
                .neighbors(end)
                .filter(|(idx, _)| *idx != other)
                .collect();
            assert_eq!(subs.len(), 2);
            assert_eq!(
                equivalent_substituents(&mol, end, subs[0].0, subs[1].0),
                equivalent,
                "{smi}"
            );
        }
    }
}

#[test]
fn linear_alkene_branches_require_distinct_unambiguous_3d_geometry() {
    let mut b = MoleculeBuilder::new();
    let atoms: Vec<_> = (0..10).map(|_| b.add_atom(Atom::new(Element::C))).collect();
    let a = b.add_bond(atoms[0], atoms[1], BondOrder::Single).unwrap();
    b.add_bond(atoms[1], atoms[2], BondOrder::Single).unwrap();
    let double_a = b.add_bond(atoms[2], atoms[3], BondOrder::Double).unwrap();
    b.add_bond(atoms[3], atoms[4], BondOrder::Single).unwrap();
    let bb = b.add_bond(atoms[0], atoms[5], BondOrder::Single).unwrap();
    b.add_bond(atoms[5], atoms[6], BondOrder::Single).unwrap();
    b.add_bond(atoms[6], atoms[7], BondOrder::Double).unwrap();
    b.add_bond(atoms[7], atoms[8], BondOrder::Single).unwrap();
    b.add_bond(atoms[0], atoms[9], BondOrder::Double).unwrap();
    let mol = b.build();
    let mut xyz = vec![
        (0., 0., 0.),
        (1., 2., 0.),
        (1., 1., 0.),
        (2., 1., 0.),
        (2., 2., 0.),
        (1., -2., 0.),
        (1., -1., 0.),
        (2., -1., 0.),
        (2., 0., 0.),
        (0., 0., 1.),
    ];
    let check = |mol: &Molecule, coords: &[(f64, f64, f64)]| {
        linear_alkene_arms_differ_3d(mol, coords, atoms[0], (atoms[1], a), (atoms[5], bb))
    };
    assert!(check(&mol, &xyz));
    let rotated: Vec<_> = xyz
        .iter()
        .map(|&(x, y, z)| (z + 8., x - 2., y + 3.))
        .collect();
    assert!(check(&mol, &rotated));
    let mut unknown = mol.clone();
    unknown.set_bond_stereo_unspecified(double_a);
    assert!(!check(&unknown, &xyz));
    xyz[8].1 = -2.; // Both internal double bonds now have the same geometry.
    assert!(!check(&mol, &xyz));
    xyz[8].1 = -1.; // A collinear substituent cannot define E/Z.
    assert!(!check(&mol, &xyz));
}

#[test]
fn trisubstituted_alkene_assigns() {
    // Cl(Br)C=CH-CH3: one end has two DIFFERENT substituents (Cl, Br) --
    // must resolve to whichever is eligible, not abstain merely because
    // there are two candidates.
    let mut b = MoleculeBuilder::new();
    let center = b.add_atom(Atom::new(Element::C));
    let cl = b.add_atom(Atom::new(Element::CL));
    let br = b.add_atom(Atom::new(Element::BR));
    let ch = b.add_atom(Atom::new(Element::C));
    let me = b.add_atom(Atom::new(Element::C));
    b.add_bond(center, cl, BondOrder::Single).unwrap();
    b.add_bond(center, br, BondOrder::Single).unwrap();
    b.add_bond(center, ch, BondOrder::Double).unwrap();
    b.add_bond(ch, me, BondOrder::Single).unwrap();
    let mut mol = b.build();
    let coords = vec![
        (0.0, 0.0),
        (-0.866, 0.5),
        (-0.866, -0.5),
        (1.5, 0.0),
        (2.366, 0.5),
    ];
    let diagnostics = apply_ez_directions_from_2d_with_diagnostics(&mut mol, &coords);
    assert!(diagnostics.is_empty(), "{diagnostics:?}");
    let has_direction =
        (0..mol.bond_count()).any(|i| mol.bond_direction(BondIdx(i as u32)).is_some());
    assert!(has_direction);
}

#[test]
fn missing_coordinate_rejected() {
    let (mut mol, mut coords, _db) = but2ene((-0.866, 0.5), (0.0, 0.0), (1.5, 0.0), (2.366, 0.5));
    coords.truncate(3); // drop the last substituent's coordinate
    let diagnostics = apply_ez_directions_from_2d_with_diagnostics(&mut mol, &coords);
    assert_eq!(diagnostics.len(), 1);
    assert_eq!(
        diagnostics[0].reason,
        EzDirectionRejectionReason::MissingCoordinate
    );
    for bidx in 0..mol.bond_count() {
        assert!(mol.bond_direction(BondIdx(bidx as u32)).is_none());
    }
}

#[test]
fn non_finite_coordinate_rejected() {
    let (mut mol, coords, _db) = but2ene((-0.866, 0.5), (0.0, 0.0), (1.5, 0.0), (f64::NAN, 0.5));
    let diagnostics = apply_ez_directions_from_2d_with_diagnostics(&mut mol, &coords);
    assert_eq!(diagnostics.len(), 1);
    assert_eq!(
        diagnostics[0].reason,
        EzDirectionRejectionReason::NonFiniteCoordinate
    );
}

#[test]
fn zero_length_double_bond_rejected() {
    // Both alkene atoms placed at the exact same point.
    let (mut mol, coords, _db) = but2ene((-0.866, 0.5), (0.0, 0.0), (0.0, 0.0), (2.366, 0.5));
    let diagnostics = apply_ez_directions_from_2d_with_diagnostics(&mut mol, &coords);
    assert_eq!(diagnostics.len(), 1);
    assert_eq!(
        diagnostics[0].reason,
        EzDirectionRejectionReason::DegenerateGeometry
    );
}

#[test]
fn collinear_substituent_and_all_or_nothing() {
    // Mono-substituted end (Me0) placed exactly on the double-bond axis
    // (same y as both alkene carbons): geometrically ambiguous, and
    // with no sibling substituent to fall back to. The OTHER end (Me3)
    // has perfectly good geometry -- it must NOT get a direction either
    // (all-or-nothing per double bond).
    let (mut mol, coords, db) = but2ene((-1.0, 0.0), (0.0, 0.0), (1.5, 0.0), (2.366, 0.5));
    let diagnostics = apply_ez_directions_from_2d_with_diagnostics(&mut mol, &coords);
    assert_eq!(diagnostics.len(), 1);
    assert_eq!(
        diagnostics[0].reason,
        EzDirectionRejectionReason::DegenerateGeometry
    );
    let bond = mol.bond(db);
    let sub2 = mol.bond_between(bond.atom2, AtomIdx(3)).unwrap().0;
    assert!(
        mol.bond_direction(sub2).is_none(),
        "the good end must not get a direction when the other end fails"
    );
}

#[test]
fn explicitly_unspecified_rejected() {
    let (mut mol, coords, db) = but2ene((-0.866, 0.5), (0.0, 0.0), (1.5, 0.0), (2.366, 0.5));
    let mut unspecified = HashSet::new();
    unspecified.insert(db);
    let diagnostics = apply_ez_directions_from_2d_ex(&mut mol, &coords, &unspecified);
    assert_eq!(diagnostics.len(), 1);
    assert_eq!(
        diagnostics[0].reason,
        EzDirectionRejectionReason::ExplicitlyUnspecified
    );
    for bidx in 0..mol.bond_count() {
        assert!(mol.bond_direction(BondIdx(bidx as u32)).is_none());
    }
}

#[test]
fn cumulene_allene_rejected() {
    // H2C=C=CH2 (propa-1,2-diene / allene): central atom has two double
    // bonds. Both double bonds must be rejected as UnsupportedTopology,
    // never silently treated as ordinary (and definitely never
    // assigned a direction from naive 2D coordinates, which cannot
    // represent an allene's orthogonal substituent planes anyway).
    let mut b = MoleculeBuilder::new();
    let t1 = b.add_atom(Atom::new(Element::C));
    let central = b.add_atom(Atom::new(Element::C));
    let t2 = b.add_atom(Atom::new(Element::C));
    let s1 = b.add_atom(Atom::new(Element::C));
    let s2 = b.add_atom(Atom::new(Element::C));
    b.add_bond(t1, central, BondOrder::Double).unwrap();
    b.add_bond(central, t2, BondOrder::Double).unwrap();
    b.add_bond(t1, s1, BondOrder::Single).unwrap();
    b.add_bond(t2, s2, BondOrder::Single).unwrap();
    let mut mol = b.build();
    let coords = vec![(-1.0, 0.0), (0.0, 0.0), (1.0, 0.0), (-1.5, 1.0), (1.5, 1.0)];
    let diagnostics = apply_ez_directions_from_2d_with_diagnostics(&mut mol, &coords);
    assert_eq!(diagnostics.len(), 2);
    assert!(
        diagnostics
            .iter()
            .all(|d| d.reason == EzDirectionRejectionReason::UnsupportedTopology)
    );
}

#[test]
fn existing_wedge_on_only_candidate_carries_direction_in_side_table() {
    // The ONE substituent bond at an end already carries a literal
    // wedge (RDKit draws the wedge from a ring stereocentre to such an
    // alkene carbon). It becomes the carrier: the direction goes in
    // `bond_direction`, which E/Z readers prefer, and the wedge order
    // itself is left untouched for tetrahedral perception.
    let (mol, coords, db) = but2ene((-0.866, 0.5), (0.0, 0.0), (1.5, 0.0), (2.366, 0.5));
    let bond = mol.bond(db);
    let sub1 = mol.bond_between(bond.atom1, AtomIdx(0)).unwrap().0;
    let mut b = MoleculeBuilder::new();
    for (_, atom) in mol.atoms() {
        b.add_atom(atom.clone());
    }
    for (bidx, bond) in mol.bonds() {
        let order = if bidx == sub1 {
            BondOrder::Up
        } else {
            bond.order
        };
        b.add_bond(bond.atom1, bond.atom2, order).unwrap();
    }
    let mut mol = b.build();

    let diagnostics = apply_ez_directions_from_2d_with_diagnostics(&mut mol, &coords);
    assert!(diagnostics.is_empty(), "{diagnostics:?}");
    assert_eq!(mol.bond(sub1).order, BondOrder::Up);
    assert!(mol.bond_direction(sub1).is_some());
}

#[test]
fn existing_wedge_on_sibling_falls_back_to_other_substituent() {
    // Trisubstituted end (Cl, Br); Cl's bond is already a literal wedge
    // (unrelated tetrahedral notation elsewhere) -- the E/Z stage must
    // fall back to Br rather than abstaining, and must never touch the
    // Cl bond's order or write anything into its direction stash.
    let mut b = MoleculeBuilder::new();
    let center = b.add_atom(Atom::new(Element::C));
    let cl = b.add_atom(Atom::new(Element::CL));
    let br = b.add_atom(Atom::new(Element::BR));
    let ch = b.add_atom(Atom::new(Element::C));
    let me = b.add_atom(Atom::new(Element::C));
    let cl_bond = b.add_bond(center, cl, BondOrder::Up).unwrap(); // pre-existing wedge
    let br_bond = b.add_bond(center, br, BondOrder::Single).unwrap();
    b.add_bond(center, ch, BondOrder::Double).unwrap();
    b.add_bond(ch, me, BondOrder::Single).unwrap();
    let mut mol = b.build();
    let coords = vec![
        (0.0, 0.0),
        (-0.866, 0.5),
        (-0.866, -0.5),
        (1.5, 0.0),
        (2.366, 0.5),
    ];
    let diagnostics = apply_ez_directions_from_2d_with_diagnostics(&mut mol, &coords);
    assert!(diagnostics.is_empty(), "{diagnostics:?}");
    assert_eq!(mol.bond(cl_bond).order, BondOrder::Up, "wedge untouched");
    assert!(
        mol.bond_direction(cl_bond).is_none(),
        "must not stash a direction on the wedge bond"
    );
    assert!(
        mol.bond_direction(br_bond).is_some(),
        "must fall back to the sibling substituent"
    );
}

#[test]
fn carbonyl_substituent_does_not_poison_an_adjacent_alkene() {
    // An enone has a pi bond next to the alkene, but its C=O cannot carry
    // E/Z.  It must not trigger the shared-carrier quarantine intended
    // for two *stereogenic* conjugated alkenes.  This is the minimal
    // topology behind the remaining RDKit MOL round-trip residuals.
    let mut b = MoleculeBuilder::new();
    let left = b.add_atom(Atom::new(Element::C));
    let f = b.add_atom(Atom::new(Element::F));
    let cl = b.add_atom(Atom::new(Element::CL));
    let right = b.add_atom(Atom::new(Element::C));
    let methyl = b.add_atom(Atom::new(Element::C));
    let carbonyl_c = b.add_atom(Atom::new(Element::C));
    let oxygen = b.add_atom(Atom::new(Element::O));
    let db = b.add_bond(left, right, BondOrder::Double).unwrap();
    b.add_bond(left, f, BondOrder::Single).unwrap();
    b.add_bond(left, cl, BondOrder::Single).unwrap();
    b.add_bond(right, methyl, BondOrder::Single).unwrap();
    b.add_bond(right, carbonyl_c, BondOrder::Single).unwrap();
    b.add_bond(carbonyl_c, oxygen, BondOrder::Double).unwrap();
    let mut mol = b.build();
    let coords = vec![
        (0.0, 0.0),   // left
        (-0.8, 0.6),  // F
        (-0.8, -0.6), // Cl
        (1.5, 0.0),   // right
        (2.3, -0.6),  // methyl
        (2.3, 0.6),   // carbonyl C
        (3.3, 0.6),   // O
    ];

    let diagnostics = apply_ez_directions_from_2d_with_diagnostics(&mut mol, &coords);
    assert!(diagnostics.is_empty(), "{diagnostics:?}");
    let bond = mol.bond(db);
    let left_carrier = mol.bond_between(bond.atom1, f).unwrap().0;
    let right_carrier = mol.bond_between(bond.atom2, methyl).unwrap().0;
    assert!(mol.bond_direction(left_carrier).is_some());
    assert!(mol.bond_direction(right_carrier).is_some());
}

#[test]
fn conjugated_diene_shared_bond_agrees() {
    // (2E,4E)-hexa-2,4-diene, standard all-anti zigzag layout: the
    // middle single bond (Cb-Cc) is simultaneously the carrier
    // candidate for BOTH double bonds. Hand-verified: both bonds'
    // independent geometric computations require `Down` on the shared
    // bond -- they must agree, not conflict, and both must be Assigned.
    let mut b = MoleculeBuilder::new();
    let me1 = b.add_atom(Atom::new(Element::C));
    let ca = b.add_atom(Atom::new(Element::C));
    let cb = b.add_atom(Atom::new(Element::C));
    let cc = b.add_atom(Atom::new(Element::C));
    let cd = b.add_atom(Atom::new(Element::C));
    let me2 = b.add_atom(Atom::new(Element::C));
    b.add_bond(me1, ca, BondOrder::Single).unwrap();
    let db1 = b.add_bond(ca, cb, BondOrder::Double).unwrap();
    let shared = b.add_bond(cb, cc, BondOrder::Single).unwrap();
    let db2 = b.add_bond(cc, cd, BondOrder::Double).unwrap();
    b.add_bond(cd, me2, BondOrder::Single).unwrap();
    let mut mol = b.build();
    let coords = vec![
        (-2.0, 0.5), // Me1
        (-1.0, 0.0), // Ca
        (0.0, 0.5),  // Cb
        (1.0, 0.0),  // Cc
        (2.0, 0.5),  // Cd
        (3.0, 0.0),  // Me2
    ];
    let diagnostics = apply_ez_directions_from_2d_with_diagnostics(&mut mol, &coords);
    assert!(diagnostics.is_empty(), "{diagnostics:?}");
    assert_eq!(mol.bond_direction(shared), Some(BondOrder::Down));
    let _ = (db1, db2);
}

#[test]
fn conjugated_diene_shared_bond_conflict_is_reconciled() {
    // The two double bonds computed independently want opposite values
    // on the shared Cb-Cc bond. Flipping both carriers of one of them
    // keeps its geometry, so both are kept: Ca=Cb is cis (Me1 and Cc
    // above the axis) and Cc=Cd is trans (Cb left, Me2 right).
    let mut b = MoleculeBuilder::new();
    let me1 = b.add_atom(Atom::new(Element::C));
    let ca = b.add_atom(Atom::new(Element::C));
    let cb = b.add_atom(Atom::new(Element::C));
    let cc = b.add_atom(Atom::new(Element::C));
    let cd = b.add_atom(Atom::new(Element::C));
    let me2 = b.add_atom(Atom::new(Element::C));
    let c1 = b.add_bond(me1, ca, BondOrder::Single).unwrap();
    b.add_bond(ca, cb, BondOrder::Double).unwrap();
    let shared = b.add_bond(cb, cc, BondOrder::Single).unwrap();
    b.add_bond(cc, cd, BondOrder::Double).unwrap();
    let c2 = b.add_bond(cd, me2, BondOrder::Single).unwrap();
    let mut mol = b.build();
    let coords = vec![
        (-1.0, 1.0), // Me1
        (0.0, 0.0),  // Ca
        (1.0, 0.0),  // Cb
        (2.0, 1.0),  // Cc
        (2.0, 2.0),  // Cd
        (3.0, 3.0),  // Me2
    ];
    let diagnostics = apply_ez_directions_from_2d_with_diagnostics(&mut mol, &coords);
    assert!(diagnostics.is_empty(), "{diagnostics:?}");
    // "Up" read from the bond's atom1: the far atom is above it.
    let up_from = |bond: BondIdx, end: AtomIdx| {
        let dir = mol.bond_direction(bond).expect("carrier written");
        (mol.bond(bond).atom1 == end) == (dir == BondOrder::Up)
    };
    assert_eq!(up_from(c1, ca), up_from(shared, cb), "Ca=Cb cis");
    assert_ne!(up_from(shared, cc), up_from(c2, cd), "Cc=Cd trans");
}
