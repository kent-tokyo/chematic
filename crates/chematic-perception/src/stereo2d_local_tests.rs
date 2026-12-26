use super::*;
use chematic_core::{Atom, BondOrder, Element, MoleculeBuilder};

/// Asymmetric, non-degenerate 4-position layout (same shape used by the
/// P1-A0 diagnosis fixtures) so no accidental coplanarity sneaks in.
fn quad_positions() -> [(f64, f64); 4] {
    [(-1.0, 0.4), (0.9, 0.7), (-0.5, -1.1), (0.8, -0.6)]
}

#[test]
fn overlapping_flat_bonds_do_not_imply_t_shaped_stereo() {
    let mut b = MoleculeBuilder::new();
    let c = b.add_atom(Atom::new(Element::C));
    let f = b.add_atom(Atom::new(Element::F));
    let cl = b.add_atom(Atom::new(Element::CL));
    let br = b.add_atom(Atom::new(Element::BR));
    b.add_bond(c, f, BondOrder::Up).unwrap();
    b.add_bond(c, cl, BondOrder::Single).unwrap();
    b.add_bond(c, br, BondOrder::Single).unwrap();
    let mol = b.build();
    for scale in [0.1, 1.0, 10.0] {
        for y in [-0.005, 0.005] {
            let coords = [
                (0.0, 0.0),
                (0.0, scale),
                (scale, 0.0),
                (1.1 * scale, y * scale),
            ];
            assert!(matches!(
                classify_local_parity_with(&mol, &coords, c, false, false),
                ParityOutcome::Rejected(StereoRejectionReason::DegenerateGeometry)
            ));
        }
    }
    // The established T shorthand has flat bonds in opposite directions.
    let opposite = [(0.0, 0.0), (0.0, 1.0), (1.0, 0.0), (-1.0, 0.0)];
    assert!(local_parity_from_wedges(&mol, &opposite, c).is_some());
    let separated = [(0.0, 0.0), (0.0, 1.0), (1.0, 0.0), (1.0, 0.04)];
    assert!(local_parity_from_wedges(&mol, &separated, c).is_some());
}

fn chfclbr(wedge_on_first: bool) -> (Molecule, Vec<(f64, f64)>, AtomIdx) {
    let mut b = MoleculeBuilder::new();
    let c = b.add_atom(Atom::new(Element::C));
    let f = b.add_atom(Atom::new(Element::F));
    let cl = b.add_atom(Atom::new(Element::CL));
    let br = b.add_atom(Atom::new(Element::BR));
    let i = b.add_atom(Atom::new(Element::I));
    let order = if wedge_on_first {
        BondOrder::Up
    } else {
        BondOrder::Single
    };
    b.add_bond(c, f, order).unwrap();
    b.add_bond(c, cl, BondOrder::Single).unwrap();
    b.add_bond(c, br, BondOrder::Single).unwrap();
    b.add_bond(c, i, BondOrder::Single).unwrap();
    let quad = quad_positions();
    let coords = vec![(0.0, 0.0), quad[0], quad[1], quad[2], quad[3]];
    (b.build(), coords, c)
}

#[test]
fn tetrahedral_4heavy_wedge_gives_counterclockwise() {
    // Matches the calibration fixture measured against RDKit directly:
    // wedge on the first-declared bond -> negative volume -> CCW,
    // cross-checked against RDKit's CHI_TETRAHEDRAL_CCW on the same
    // frame-aligned neighbor order.
    let (mol, coords, c) = chfclbr(true);
    let (chirality, order) = local_parity_from_wedges(&mol, &coords, c).unwrap();
    assert_eq!(chirality, Chirality::CounterClockwise);
    assert_eq!(order, vec![1, 2, 3, 4]);
}

#[test]
fn tetrahedral_4heavy_no_h_all_explicit() {
    // C(F)(Cl)(Br)(I): zero H anywhere, still just the 4-explicit path.
    let (mol, coords, c) = chfclbr(true);
    assert!(local_parity_from_wedges(&mol, &coords, c).is_some());
}

#[test]
fn tetrahedral_4neighbors_explicit_h() {
    let mut b = MoleculeBuilder::new();
    let c = b.add_atom(Atom::new(Element::C));
    let f = b.add_atom(Atom::new(Element::F));
    let cl = b.add_atom(Atom::new(Element::CL));
    let br = b.add_atom(Atom::new(Element::BR));
    let h = b.add_atom(Atom::new(Element::H));
    b.add_bond(c, f, BondOrder::Up).unwrap();
    b.add_bond(c, cl, BondOrder::Single).unwrap();
    b.add_bond(c, br, BondOrder::Single).unwrap();
    b.add_bond(c, h, BondOrder::Single).unwrap();
    let quad = quad_positions();
    let coords = vec![(0.0, 0.0), quad[0], quad[1], quad[2], quad[3]];
    let mol = b.build();
    let (chirality, order) = local_parity_from_wedges(&mol, &coords, c).unwrap();
    assert_eq!(chirality, Chirality::CounterClockwise);
    assert_eq!(order, vec![1, 2, 3, 4]);
}

#[test]
fn wedge_hash_inversion_flips_chirality() {
    let (mol_wedge, coords, c) = chfclbr(true);
    let (wedge_chirality, _) = local_parity_from_wedges(&mol_wedge, &coords, c).unwrap();

    let mut b = MoleculeBuilder::new();
    let c2 = b.add_atom(Atom::new(Element::C));
    let f = b.add_atom(Atom::new(Element::F));
    let cl = b.add_atom(Atom::new(Element::CL));
    let br = b.add_atom(Atom::new(Element::BR));
    let i = b.add_atom(Atom::new(Element::I));
    b.add_bond(c2, f, BondOrder::Down).unwrap();
    b.add_bond(c2, cl, BondOrder::Single).unwrap();
    b.add_bond(c2, br, BondOrder::Single).unwrap();
    b.add_bond(c2, i, BondOrder::Single).unwrap();
    let mol_hash = b.build();
    let (hash_chirality, _) = local_parity_from_wedges(&mol_hash, &coords, c2).unwrap();

    assert_ne!(wedge_chirality, hash_chirality);
}

#[test]
fn incoming_wedge_never_assigns_the_atom2_endpoint() {
    // CTAB bond atom 1 owns wedge/hash stereo. The center below has three
    // heavy neighbours and an implicit H, but only receives a wedge from
    // the adjacent atom: it must remain unspecified rather than acquiring
    // a mirrored duplicate of the neighbour's descriptor.
    let mut b = MoleculeBuilder::new();
    let source = b.add_atom(Atom::new(Element::C));
    let center = b.add_atom(Atom::new(Element::C));
    let left = b.add_atom(Atom::new(Element::F));
    let right = b.add_atom(Atom::new(Element::CL));
    b.add_bond(source, center, BondOrder::Up).unwrap();
    b.add_bond(center, left, BondOrder::Single).unwrap();
    b.add_bond(center, right, BondOrder::Single).unwrap();
    let mol = b.build();
    let coords = vec![(0.0, 0.0), (1.0, 0.0), (2.0, 0.8), (2.0, -0.8)];
    let mut mol = mol;
    apply_ctab_local_parity_from_wedges_with_diagnostics(&mut mol, &coords);
    assert_eq!(mol.atom(center).chirality, Chirality::None);
}

#[test]
fn bond_atom_order_inversion_flips_chirality() {
    // Same physical molecule, same wedge (still on C-F, positions
    // unchanged) -- only the BOND BLOCK lists the four bonds in reverse
    // (I, Br, Cl, F instead of F, Cl, Br, I). Reversing a 4-element list
    // is an even permutation, so per the calibration this must give the
    // SAME sign, matching RDKit's own behavior on the equivalent
    // reordering (confirmed against real RDKit output, not assumed).
    let (mol1, coords, c1) = chfclbr(true);
    let (chirality1, _) = local_parity_from_wedges(&mol1, &coords, c1).unwrap();

    let mut b = MoleculeBuilder::new();
    let c2 = b.add_atom(Atom::new(Element::C));
    let f = b.add_atom(Atom::new(Element::F));
    let cl = b.add_atom(Atom::new(Element::CL));
    let br = b.add_atom(Atom::new(Element::BR));
    let i = b.add_atom(Atom::new(Element::I));
    b.add_bond(c2, i, BondOrder::Single).unwrap();
    b.add_bond(c2, br, BondOrder::Single).unwrap();
    b.add_bond(c2, cl, BondOrder::Single).unwrap();
    b.add_bond(c2, f, BondOrder::Up).unwrap();
    let mol2 = b.build();
    let (chirality2, order2) = local_parity_from_wedges(&mol2, &coords, c2).unwrap();

    assert_eq!(chirality1, chirality2);
    assert_eq!(order2, vec![4, 3, 2, 1]);
}

#[test]
fn multiple_stereocenters_both_assigned() {
    // Two independent CHFClBr-like centers joined by a bond; each should
    // get its own chirality without interference.
    let mut b = MoleculeBuilder::new();
    let c1 = b.add_atom(Atom::new(Element::C));
    let f1 = b.add_atom(Atom::new(Element::F));
    let cl1 = b.add_atom(Atom::new(Element::CL));
    let br1 = b.add_atom(Atom::new(Element::BR));
    let c2 = b.add_atom(Atom::new(Element::C));
    let f2 = b.add_atom(Atom::new(Element::F));
    let cl2 = b.add_atom(Atom::new(Element::CL));
    let br2 = b.add_atom(Atom::new(Element::BR));
    b.add_bond(c1, f1, BondOrder::Up).unwrap();
    b.add_bond(c1, cl1, BondOrder::Single).unwrap();
    b.add_bond(c1, br1, BondOrder::Single).unwrap();
    b.add_bond(c1, c2, BondOrder::Single).unwrap();
    b.add_bond(c2, f2, BondOrder::Down).unwrap();
    b.add_bond(c2, cl2, BondOrder::Single).unwrap();
    b.add_bond(c2, br2, BondOrder::Single).unwrap();
    let quad = quad_positions();
    let coords = vec![
        (0.0, 0.0),
        quad[0],
        quad[1],
        quad[2],
        (3.0, 0.0),
        (3.0 + quad[0].0, quad[0].1),
        (3.0 + quad[1].0, quad[1].1),
        (3.0 + quad[2].0, quad[2].1),
    ];
    let mut mol = b.build();
    apply_local_parity_from_wedges(&mut mol, &coords);
    assert_eq!(mol.atom(c1).chirality, Chirality::CounterClockwise);
    assert_eq!(mol.atom(c2).chirality, Chirality::Clockwise);
    // cip_code must stay untouched -- this module never assigns it.
    assert_eq!(mol.atom(c1).cip_code, None);
    assert_eq!(mol.atom(c2).cip_code, None);
}

#[test]
fn cip_priority_tie_still_gets_chirality() {
    // Two neighbors (F and Cl) are placed so the local geometry is
    // unambiguous, but with a tied CIP-relevant substituent pair the
    // CIP-based assign_stereo_from_2d would refuse (see rank4's
    // Ordering::Equal -> None branch in stereo2d.rs). This module never
    // calls rank4/cip_priority, so a CIP tie must not matter at all.
    let mut b = MoleculeBuilder::new();
    let c = b.add_atom(Atom::new(Element::C));
    // Two identical -CH2-CH3 branches: tied under any CIP ranking, but
    // geometrically perfectly resolvable from wedge + coordinates.
    let et1 = b.add_atom(Atom::new(Element::C));
    let et1b = b.add_atom(Atom::new(Element::C));
    let et2 = b.add_atom(Atom::new(Element::C));
    let et2b = b.add_atom(Atom::new(Element::C));
    let f = b.add_atom(Atom::new(Element::F));
    b.add_bond(c, et1, BondOrder::Single).unwrap();
    b.add_bond(et1, et1b, BondOrder::Single).unwrap();
    b.add_bond(c, et2, BondOrder::Single).unwrap();
    b.add_bond(et2, et2b, BondOrder::Single).unwrap();
    b.add_bond(c, f, BondOrder::Up).unwrap();
    let h = b.add_atom(Atom::new(Element::H));
    b.add_bond(c, h, BondOrder::Single).unwrap();
    let quad = quad_positions();
    let coords = vec![
        (0.0, 0.0),
        quad[0],
        (quad[0].0 + 0.3, quad[0].1 + 1.0),
        quad[1],
        (quad[1].0 + 0.3, quad[1].1 - 1.0),
        quad[2],
        quad[3],
    ];
    let mol = b.build();

    // Sanity check: the CIP-dependent path really does refuse this atom
    // (tied ethyl branches), so the two functions are genuinely being
    // exercised on the same tie condition.
    let cip_result = crate::stereo2d::assign_stereo_from_2d(&mol, &coords);
    assert!(cip_result.get(c).is_none(), "CIP-based path should tie");

    let (chirality, _) = local_parity_from_wedges(&mol, &coords, c).unwrap();
    assert_ne!(chirality, Chirality::None);
}

#[test]
fn missing_coordinates_no_assignment() {
    let (mol, mut coords, c) = chfclbr(true);
    coords.truncate(3); // drop the last neighbor's coordinate entirely
    assert!(local_parity_from_wedges(&mol, &coords, c).is_none());
}

#[test]
fn degenerate_coplanar_no_assignment() {
    let mut b = MoleculeBuilder::new();
    let c = b.add_atom(Atom::new(Element::C));
    let f = b.add_atom(Atom::new(Element::F));
    let cl = b.add_atom(Atom::new(Element::CL));
    let br = b.add_atom(Atom::new(Element::BR));
    let i = b.add_atom(Atom::new(Element::I));
    // No wedge bonds at all -- every z is 0, so the volume is exactly 0.
    b.add_bond(c, f, BondOrder::Single).unwrap();
    b.add_bond(c, cl, BondOrder::Single).unwrap();
    b.add_bond(c, br, BondOrder::Single).unwrap();
    b.add_bond(c, i, BondOrder::Single).unwrap();
    let quad = quad_positions();
    let coords = vec![(0.0, 0.0), quad[0], quad[1], quad[2], quad[3]];
    let mol = b.build();
    assert!(local_parity_from_wedges(&mol, &coords, c).is_none());
}

#[test]
fn contradictory_wedges_no_assignment() {
    // NOT "two wedges are always contradictory" -- two wedges/hashes from
    // the same center are valid notation as long as each implies the
    // same local parity in isolation (see valid_dual_wedge_* below and
    // wedges_agree_4's doc comment). This specific fixture (F and Cl both
    // marked solid wedge, on quad_positions()'s first two slots) was
    // measured to give genuinely DISAGREEING per-wedge-alone parity, so
    // it stays a rejection case -- confirmed against RDKit directly
    // (docs/rfcs/stereo2d_local_parity_calibration.md), not assumed from the
    // "two wedges" shape alone.
    let mut b = MoleculeBuilder::new();
    let c = b.add_atom(Atom::new(Element::C));
    let f = b.add_atom(Atom::new(Element::F));
    let cl = b.add_atom(Atom::new(Element::CL));
    let br = b.add_atom(Atom::new(Element::BR));
    let i = b.add_atom(Atom::new(Element::I));
    b.add_bond(c, f, BondOrder::Up).unwrap();
    b.add_bond(c, cl, BondOrder::Up).unwrap();
    b.add_bond(c, br, BondOrder::Single).unwrap();
    b.add_bond(c, i, BondOrder::Single).unwrap();
    let quad = quad_positions();
    let coords = vec![(0.0, 0.0), quad[0], quad[1], quad[2], quad[3]];
    let mol = b.build();
    assert!(local_parity_from_wedges(&mol, &coords, c).is_none());
}

#[test]
fn dual_wedge_disagreeing_parity_rejected() {
    // A second, independent disagreeing-parity negative fixture (3-heavy
    // + implicit H, opposite directions this time: F solid wedge, Cl
    // hash). Measured against RDKit directly: it explicitly warns
    // ("conflicting stereochemistry - bond wedging contradiction") and
    // returns CHI_UNSPECIFIED -- RDKit's own parser agrees this is
    // genuinely unresolvable, not just this function being conservative.
    let mut b = MoleculeBuilder::new();
    let c = b.add_atom(Atom::new(Element::C));
    let f = b.add_atom(Atom::new(Element::F));
    let cl = b.add_atom(Atom::new(Element::CL));
    let br = b.add_atom(Atom::new(Element::BR));
    b.add_bond(c, f, BondOrder::Up).unwrap();
    b.add_bond(c, cl, BondOrder::Down).unwrap();
    b.add_bond(c, br, BondOrder::Single).unwrap();
    let quad = quad_positions();
    let coords = vec![(0.0, 0.0), quad[0], quad[1], quad[2]];
    let mol = b.build();
    assert!(local_parity_from_wedges(&mol, &coords, c).is_none());
}

#[test]
fn valid_dual_wedge_solid_and_hash_on_different_bonds_accepted() {
    // Ported verbatim (same shape) from PR #130's frozen RDKit-checked
    // fixtures tetrahedral_4neighbors_explicit_h / tetrahedral_4heavy_no_h
    // (docs/rfcs/stereo2d_reader_integration_rfc.md): a solid wedge to one
    // substituent (Br) and a hash to a DIFFERENT substituent (I) on the
    // same center is standard, unambiguous notation, not contradictory --
    // confirmed against RDKit directly: it accepts with a clean,
    // unwarned CHI_TETRAHEDRAL_CW tag. An earlier version of this module
    // rejected any center with more than one wedge/hash outright, which
    // would have silently mis-rejected this exact, real, valid drawing.
    let mut b = MoleculeBuilder::new();
    let c = b.add_atom(Atom::new(Element::C));
    let f = b.add_atom(Atom::new(Element::F));
    let cl = b.add_atom(Atom::new(Element::CL));
    let br = b.add_atom(Atom::new(Element::BR));
    let i = b.add_atom(Atom::new(Element::I));
    b.add_bond(c, f, BondOrder::Single).unwrap();
    b.add_bond(c, cl, BondOrder::Single).unwrap();
    b.add_bond(c, br, BondOrder::Up).unwrap();
    b.add_bond(c, i, BondOrder::Down).unwrap();
    let quad = quad_positions();
    let coords = vec![(0.0, 0.0), quad[0], quad[1], quad[2], quad[3]];
    let mol = b.build();
    let (chirality, order) = local_parity_from_wedges(&mol, &coords, c).unwrap();
    assert_eq!(chirality, Chirality::Clockwise);
    assert_eq!(order, vec![1, 2, 3, 4]);
}

#[test]
fn valid_dual_wedge_3heavy_same_direction_accepted() {
    // Counter-intuitive but measured, not assumed: two wedges pointing
    // the SAME direction (F and Cl both solid wedge) on a 3-heavy +
    // implicit-H center is not automatically contradictory either -- for
    // THIS geometry the two wedges' isolated parities happen to agree,
    // and RDKit independently accepts it with a clean, unwarned
    // CHI_TETRAHEDRAL_CW tag. Contrast with contradictory_wedges_no_assignment
    // above, which also has two same-direction wedges but on a different
    // (4-heavy) geometry where they disagree -- "same direction" is not
    // itself the discriminator, per-wedge-isolated-parity agreement is.
    let mut b = MoleculeBuilder::new();
    let c = b.add_atom(Atom::new(Element::C));
    let f = b.add_atom(Atom::new(Element::F));
    let cl = b.add_atom(Atom::new(Element::CL));
    let br = b.add_atom(Atom::new(Element::BR));
    b.add_bond(c, f, BondOrder::Up).unwrap();
    b.add_bond(c, cl, BondOrder::Up).unwrap();
    b.add_bond(c, br, BondOrder::Single).unwrap();
    let quad = quad_positions();
    let coords = vec![(0.0, 0.0), quad[0], quad[1], quad[2]];
    let mol = b.build();
    let (chirality, order) = local_parity_from_wedges(&mol, &coords, c).unwrap();
    assert_eq!(chirality, Chirality::Clockwise);
    assert_eq!(order, vec![1, 2, 3, STEREO_H_SENTINEL]);
}

#[test]
fn dual_wedge_one_isolated_volume_degenerate_rejected() {
    // F, Cl, I placed collinear (all on y=0) and Br off that line. Wedging
    // F (the apex) gives a clear, non-degenerate isolated volume; wedging
    // Br (a "viewed" point) with F/Cl/I collinear makes THAT isolated
    // volume exactly zero (a degenerate 2-real-point simplex), even
    // though the two real z values and the combined volume are both
    // perfectly ordinary. Without the tri-state volume_sign guard, a
    // near-zero isolated volume's `< 0.0` bool would read as "not
    // negative" and could spuriously agree with a real sign -- this must
    // reject instead.
    let mut b = MoleculeBuilder::new();
    let c = b.add_atom(Atom::new(Element::C));
    let f = b.add_atom(Atom::new(Element::F));
    let cl = b.add_atom(Atom::new(Element::CL));
    let br = b.add_atom(Atom::new(Element::BR));
    let i = b.add_atom(Atom::new(Element::I));
    b.add_bond(c, f, BondOrder::Up).unwrap();
    b.add_bond(c, cl, BondOrder::Single).unwrap();
    b.add_bond(c, br, BondOrder::Up).unwrap();
    b.add_bond(c, i, BondOrder::Single).unwrap();
    let coords = vec![(0.0, 0.0), (1.0, 0.0), (2.0, 0.0), (0.0, 1.0), (3.0, 0.0)];
    let mol = b.build();
    assert!(local_parity_from_wedges(&mol, &coords, c).is_none());
}

#[test]
fn dual_wedge_both_isolated_volumes_degenerate_rejected() {
    // All four substituents collinear: wedging either Cl or Br in
    // isolation (holding the other three at z=0) gives an exactly-zero
    // volume for both, not just one. The tri-state guard must reject on
    // the very first degenerate isolated volume it finds, without ever
    // reaching a real sign to (spuriously) agree with.
    let mut b = MoleculeBuilder::new();
    let c = b.add_atom(Atom::new(Element::C));
    let f = b.add_atom(Atom::new(Element::F));
    let cl = b.add_atom(Atom::new(Element::CL));
    let br = b.add_atom(Atom::new(Element::BR));
    let i = b.add_atom(Atom::new(Element::I));
    b.add_bond(c, f, BondOrder::Single).unwrap();
    b.add_bond(c, cl, BondOrder::Up).unwrap();
    b.add_bond(c, br, BondOrder::Up).unwrap();
    b.add_bond(c, i, BondOrder::Single).unwrap();
    let coords = vec![(0.0, 0.0), (1.0, 0.0), (2.0, 0.0), (3.0, 0.0), (4.0, 0.0)];
    let mol = b.build();
    assert!(local_parity_from_wedges(&mol, &coords, c).is_none());
}

#[test]
fn tetrahedral_3heavy_implicit_h_wedge() {
    let mut b = MoleculeBuilder::new();
    let c = b.add_atom(Atom::new(Element::C));
    let f = b.add_atom(Atom::new(Element::F));
    let cl = b.add_atom(Atom::new(Element::CL));
    let br = b.add_atom(Atom::new(Element::BR));
    b.add_bond(c, f, BondOrder::Up).unwrap();
    b.add_bond(c, cl, BondOrder::Single).unwrap();
    b.add_bond(c, br, BondOrder::Single).unwrap();
    let quad = quad_positions();
    let coords = vec![(0.0, 0.0), quad[0], quad[1], quad[2]];
    let mol = b.build();
    // Matches the calibration fixture measured against RDKit: 3 heavy
    // neighbors + implicit H, wedge on the first bond -> RDKit's raw
    // CHI_TETRAHEDRAL_CW (and independently confirmed via RDKit's own
    // root-atom SMILES [C@H](F)(Cl)Br for the wedge case, translated
    // through the H-last vs H-first permutation parity).
    let (chirality, order) = local_parity_from_wedges(&mol, &coords, c).unwrap();
    assert_eq!(chirality, Chirality::Clockwise);
    assert_eq!(order, vec![1, 2, 3, STEREO_H_SENTINEL]);
}

#[test]
fn tetrahedral_3heavy_implicit_h_hash_inverts() {
    let mut b = MoleculeBuilder::new();
    let c = b.add_atom(Atom::new(Element::C));
    let f = b.add_atom(Atom::new(Element::F));
    let cl = b.add_atom(Atom::new(Element::CL));
    let br = b.add_atom(Atom::new(Element::BR));
    b.add_bond(c, f, BondOrder::Down).unwrap();
    b.add_bond(c, cl, BondOrder::Single).unwrap();
    b.add_bond(c, br, BondOrder::Single).unwrap();
    let quad = quad_positions();
    let coords = vec![(0.0, 0.0), quad[0], quad[1], quad[2]];
    let mol = b.build();
    let (chirality, _) = local_parity_from_wedges(&mol, &coords, c).unwrap();
    assert_eq!(chirality, Chirality::CounterClockwise);
}

#[test]
fn tetrahedral_3heavy_bond_order_reversed_inverts() {
    // Same physical molecule and wedge as tetrahedral_3heavy_implicit_h_wedge
    // (positions unchanged) -- only the bond block lists the three bonds
    // in reverse (Br, Cl, F instead of F, Cl, Br). Reversing a 3-element
    // list is an odd permutation (unlike the 4-neighbor case), so per
    // calibration the sign must flip.
    let mut b = MoleculeBuilder::new();
    let c = b.add_atom(Atom::new(Element::C));
    let f = b.add_atom(Atom::new(Element::F));
    let cl = b.add_atom(Atom::new(Element::CL));
    let br = b.add_atom(Atom::new(Element::BR));
    b.add_bond(c, br, BondOrder::Single).unwrap();
    b.add_bond(c, cl, BondOrder::Single).unwrap();
    b.add_bond(c, f, BondOrder::Up).unwrap();
    let quad = quad_positions();
    let coords = vec![(0.0, 0.0), quad[0], quad[1], quad[2]];
    let mol = b.build();
    let (chirality, order) = local_parity_from_wedges(&mol, &coords, c).unwrap();
    assert_eq!(order, vec![3, 2, 1, STEREO_H_SENTINEL]);
    assert_eq!(chirality, Chirality::CounterClockwise);
}

#[test]
fn only_three_heavy_no_implicit_h_no_assignment() {
    // 3 explicit neighbors but valence implies 0 implicit H (e.g. a
    // charged center) -- not the 3-heavy-plus-H shape this function
    // handles, so it must refuse rather than guess.
    let mut b = MoleculeBuilder::new();
    let mut n_atom = Atom::new(Element::N);
    n_atom.charge = 1;
    let n = b.add_atom(n_atom);
    let c1 = b.add_atom(Atom::new(Element::C));
    let c2 = b.add_atom(Atom::new(Element::C));
    let c3 = b.add_atom(Atom::new(Element::C));
    b.add_bond(n, c1, BondOrder::Double).unwrap();
    b.add_bond(n, c2, BondOrder::Single).unwrap();
    b.add_bond(n, c3, BondOrder::Single).unwrap();
    let quad = quad_positions();
    let coords = vec![(0.0, 0.0), quad[0], quad[1], quad[2]];
    let mol = b.build();
    assert!(local_parity_from_wedges(&mol, &coords, n).is_none());
}

// ── apply_local_parity_from_wedges_with_diagnostics ─────────────────

#[test]
fn no_wedge_produces_no_diagnostic() {
    // Same shape as degenerate_coplanar_no_assignment (no wedge/hash
    // bonds at all) -- must be NotRequested, not Rejected: nothing was
    // drawn, so there is nothing to reject.
    let mut b = MoleculeBuilder::new();
    let c = b.add_atom(Atom::new(Element::C));
    let f = b.add_atom(Atom::new(Element::F));
    let cl = b.add_atom(Atom::new(Element::CL));
    let br = b.add_atom(Atom::new(Element::BR));
    let i = b.add_atom(Atom::new(Element::I));
    b.add_bond(c, f, BondOrder::Single).unwrap();
    b.add_bond(c, cl, BondOrder::Single).unwrap();
    b.add_bond(c, br, BondOrder::Single).unwrap();
    b.add_bond(c, i, BondOrder::Single).unwrap();
    let quad = quad_positions();
    let coords = vec![(0.0, 0.0), quad[0], quad[1], quad[2], quad[3]];
    let mut mol = b.build();
    let diagnostics = apply_local_parity_from_wedges_with_diagnostics(&mut mol, &coords);
    assert!(diagnostics.is_empty());
}

#[test]
fn contradictory_wedges_produce_diagnostic() {
    // Same geometry as contradictory_wedges_no_assignment.
    let mut b = MoleculeBuilder::new();
    let c = b.add_atom(Atom::new(Element::C));
    let f = b.add_atom(Atom::new(Element::F));
    let cl = b.add_atom(Atom::new(Element::CL));
    let br = b.add_atom(Atom::new(Element::BR));
    let i = b.add_atom(Atom::new(Element::I));
    b.add_bond(c, f, BondOrder::Up).unwrap();
    b.add_bond(c, cl, BondOrder::Up).unwrap();
    b.add_bond(c, br, BondOrder::Single).unwrap();
    b.add_bond(c, i, BondOrder::Single).unwrap();
    let quad = quad_positions();
    let coords = vec![(0.0, 0.0), quad[0], quad[1], quad[2], quad[3]];
    let mut mol = b.build();
    let diagnostics = apply_local_parity_from_wedges_with_diagnostics(&mut mol, &coords);
    assert_eq!(diagnostics.len(), 1);
    assert_eq!(diagnostics[0].atom, c);
    assert_eq!(
        diagnostics[0].reason,
        StereoRejectionReason::ContradictoryWedges
    );
}

#[test]
fn missing_coordinate_produces_diagnostic() {
    // Same geometry as missing_coordinates_no_assignment.
    let (mol_base, mut coords, c) = chfclbr(true);
    coords.truncate(3);
    let mut mol = mol_base;
    let diagnostics = apply_local_parity_from_wedges_with_diagnostics(&mut mol, &coords);
    assert_eq!(diagnostics.len(), 1);
    assert_eq!(diagnostics[0].atom, c);
    assert_eq!(
        diagnostics[0].reason,
        StereoRejectionReason::MissingCoordinate
    );
}

#[test]
fn degenerate_geometry_produces_diagnostic() {
    // A single wedge (so wedges_agree_4 trivially holds -- this is not a
    // ContradictoryWedges case) whose combined volume is nonetheless
    // exactly zero: Cl/Br/I are collinear, so the "viewed" triangle
    // signed_volume(Cl, Br, I, F) uses has zero area regardless of F's
    // position.
    let mut b = MoleculeBuilder::new();
    let c = b.add_atom(Atom::new(Element::C));
    let f = b.add_atom(Atom::new(Element::F));
    let cl = b.add_atom(Atom::new(Element::CL));
    let br = b.add_atom(Atom::new(Element::BR));
    let i = b.add_atom(Atom::new(Element::I));
    b.add_bond(c, f, BondOrder::Up).unwrap();
    b.add_bond(c, cl, BondOrder::Single).unwrap();
    b.add_bond(c, br, BondOrder::Single).unwrap();
    b.add_bond(c, i, BondOrder::Single).unwrap();
    let coords = vec![(0.0, 0.0), (0.0, 1.0), (1.0, 0.0), (2.0, 0.0), (3.0, 0.0)];
    let mut mol = b.build();
    let diagnostics = apply_local_parity_from_wedges_with_diagnostics(&mut mol, &coords);
    assert_eq!(diagnostics.len(), 1);
    assert_eq!(diagnostics[0].atom, c);
    assert_eq!(
        diagnostics[0].reason,
        StereoRejectionReason::DegenerateGeometry
    );
}

#[test]
fn unsupported_coordination_with_wedge_produces_diagnostic() {
    // Same charged-center shape as only_three_heavy_no_implicit_h_no_assignment
    // (3 explicit neighbors, 0 implicit H), but with an actual wedge bond
    // drawn to one substituent -- unlike that test's all-Single fixture,
    // this one HAS wedge/hash input, so it must be Rejected(UnsupportedCoordination),
    // not NotRequested.
    let mut b = MoleculeBuilder::new();
    let mut n_atom = Atom::new(Element::N);
    n_atom.charge = 1;
    let n = b.add_atom(n_atom);
    let c1 = b.add_atom(Atom::new(Element::C));
    let c2 = b.add_atom(Atom::new(Element::C));
    let c3 = b.add_atom(Atom::new(Element::C));
    b.add_bond(n, c1, BondOrder::Double).unwrap();
    b.add_bond(n, c2, BondOrder::Up).unwrap();
    b.add_bond(n, c3, BondOrder::Single).unwrap();
    let quad = quad_positions();
    let coords = vec![(0.0, 0.0), quad[0], quad[1], quad[2]];
    let mut mol = b.build();
    let diagnostics = apply_local_parity_from_wedges_with_diagnostics(&mut mol, &coords);
    assert_eq!(diagnostics.len(), 1);
    assert_eq!(diagnostics[0].atom, n);
    assert_eq!(
        diagnostics[0].reason,
        StereoRejectionReason::UnsupportedCoordination
    );
}

#[test]
fn acyclic_tertiary_nitrogen_wedge_is_not_stable_stereo() {
    let mut builder = MoleculeBuilder::new();
    let n = builder.add_atom(Atom::new(Element::N));
    let c = builder.add_atom(Atom::new(Element::C));
    let f = builder.add_atom(Atom::new(Element::F));
    let cl = builder.add_atom(Atom::new(Element::CL));
    builder.add_bond(n, c, BondOrder::Up).unwrap();
    builder.add_bond(n, f, BondOrder::Single).unwrap();
    builder.add_bond(n, cl, BondOrder::Single).unwrap();
    let mut mol = builder.build();
    let diagnostics = apply_ctab_local_parity_from_wedges_with_diagnostics(
        &mut mol,
        &[(0.0, 0.0), (1.0, 0.0), (-0.5, 1.0), (-0.5, -1.0)],
    );
    assert_eq!(diagnostics.len(), 1);
    assert_eq!(diagnostics[0].atom, n);
    assert_eq!(
        diagnostics[0].reason,
        StereoRejectionReason::UnsupportedCoordination
    );
    assert_eq!(mol.atom(n).chirality, Chirality::None);
}

#[test]
fn five_coordinate_wedged_center_is_not_a_tetrahedral_request() {
    // A center with 5 explicit neighbors -- outside the degree-3-or-4
    // tetrahedral-candidate gate -- carrying its OWN wedge bond (not just
    // touching someone else's). Per classify_local_parity's documented
    // gate (mirrors RDKit's `atomChiralTypeFromBondDirPseudo3D` entry
    // check, `nNbrs < 3 || nNbrs > 4`), this must be NotRequested, not
    // Rejected(UnsupportedCoordination): a wedge/hash bond being present
    // is not by itself sufficient to make an atom a tetrahedral
    // candidate. Asserting the WHOLE molecule's diagnostics are empty
    // also confirms the wedge's terminal endpoint (a plain degree-1
    // substituent merely touching this wedge) produces no diagnostic
    // either.
    let mut b = MoleculeBuilder::new();
    let center = b.add_atom(Atom::new(Element::P));
    let f1 = b.add_atom(Atom::new(Element::F));
    let f2 = b.add_atom(Atom::new(Element::F));
    let f3 = b.add_atom(Atom::new(Element::F));
    let f4 = b.add_atom(Atom::new(Element::F));
    let f5 = b.add_atom(Atom::new(Element::F));
    b.add_bond(center, f1, BondOrder::Up).unwrap();
    b.add_bond(center, f2, BondOrder::Single).unwrap();
    b.add_bond(center, f3, BondOrder::Single).unwrap();
    b.add_bond(center, f4, BondOrder::Single).unwrap();
    b.add_bond(center, f5, BondOrder::Single).unwrap();
    let coords = vec![
        (0.0, 0.0),
        (1.0, 0.0),
        (0.5, 1.0),
        (-0.5, 1.0),
        (-1.0, 0.0),
        (0.0, -1.0),
    ];
    let mut mol = b.build();
    let diagnostics = apply_local_parity_from_wedges_with_diagnostics(&mut mol, &coords);
    assert!(diagnostics.is_empty());
    assert_eq!(mol.atom(center).chirality, Chirality::None);
    assert!(mol.stereo_neighbor_order(center).is_none());
}

#[test]
fn valid_stereo_produces_no_rejection_diagnostic() {
    let (mol_base, coords, c) = chfclbr(true);
    let mut mol = mol_base;
    let diagnostics = apply_local_parity_from_wedges_with_diagnostics(&mut mol, &coords);
    assert!(diagnostics.is_empty());
    assert_eq!(mol.atom(c).chirality, Chirality::CounterClockwise);
}

/// Two adjacent candidate atoms `C1` (F, Cl, C2) and `C2` (Br, I, C1) with one
/// wedge from `C1` to `C2`.
#[test]
fn a_wedge_between_two_centres_states_only_its_narrow_end() {
    let mut mol = chematic_smiles::parse("FC(Cl)C(Br)I").unwrap();
    let (bond, _) = mol
        .bond_between(AtomIdx(1), AtomIdx(3))
        .map(|(i, b)| (i, b.clone()))
        .unwrap();
    mol.set_bond_order(bond, BondOrder::Up);
    let coords = [
        (-1.3, 0.8),
        (0.0, 0.0),
        (-1.3, -0.8),
        (1.5, 0.0),
        (2.8, 0.8),
        (2.8, -0.8),
    ];
    apply_local_parity_from_wedges(&mut mol, &coords);
    assert_ne!(mol.atom(AtomIdx(1)).chirality, Chirality::None);
    assert_eq!(mol.atom(AtomIdx(3)).chirality, Chirality::None);
}

/// A wedge drawn backwards, from an isopropyl carbon to the centre, still
/// states the centre.
#[test]
fn a_backwards_wedge_still_states_the_centre() {
    let mut mol = chematic_smiles::parse("CC(C)C(F)Cl").unwrap();
    let (bond, _) = mol
        .bond_between(AtomIdx(1), AtomIdx(3))
        .map(|(i, b)| (i, b.clone()))
        .unwrap();
    mol.set_bond_order(bond, BondOrder::Up);
    let coords = [
        (-1.3, 0.8),
        (0.0, 0.0),
        (-1.3, -0.8),
        (1.5, 0.0),
        (2.8, 0.8),
        (2.8, -0.8),
    ];
    apply_local_parity_from_wedges(&mut mol, &coords);
    assert_ne!(mol.atom(AtomIdx(3)).chirality, Chirality::None);
}

#[test]
fn a_wedge_on_an_atom_with_two_identical_end_atoms_states_nothing() {
    // Isopropanol's CH with a wedge to one methyl.
    let mut mol = chematic_smiles::parse("CC(C)O").unwrap();
    let wedge = mol.bond_between(AtomIdx(1), AtomIdx(0)).unwrap().0;
    let mut builder = chematic_core::MoleculeBuilder::new();
    for (_, atom) in mol.atoms() {
        builder.add_atom(atom.clone());
    }
    for (index, bond) in mol.bonds() {
        let (a, b) = if index == wedge {
            (AtomIdx(1), AtomIdx(0))
        } else {
            (bond.atom1, bond.atom2)
        };
        let order = if index == wedge {
            BondOrder::Up
        } else {
            bond.order
        };
        builder.add_bond(a, b, order).unwrap();
    }
    mol = builder.build();
    let coords = [(-1.0, -0.5), (0.0, 0.0), (1.0, -0.5), (0.0, 1.0)];
    apply_local_parity_from_wedges(&mut mol, &coords);
    assert_eq!(mol.atom(AtomIdx(1)).chirality, Chirality::None);
}
