use super::*;

/// Build the 4 neighbor positions (in trans_pairs() slot order) for an
/// ideal, undistorted square-planar arrangement matching `tag` -- reuses
/// `trans_pairs()` (not a hand-picked per-tag layout) so this generator
/// and `classify_square_planar_geometry` agree by construction on what
/// "matches the tag" means. All points share z = 1.5 (nonzero, to avoid
/// the FlatZero ambiguity -- see RFC §10).
fn ideal_square_planar_neighbors(tag: SquarePlanarPermutation) -> [Point3; 4] {
    let [(a, b), (c, d)] = tag.trans_pairs();
    let mut pts = [Point3::zero(); 4];
    let at = |deg: f64| -> Point3 {
        let r = deg.to_radians();
        Point3::new(1.5 * r.cos(), 1.5 * r.sin(), 1.5)
    };
    pts[a as usize] = at(45.0);
    pts[b as usize] = at(225.0); // trans to a
    pts[c as usize] = at(135.0);
    pts[d as usize] = at(315.0); // trans to c
    pts
}

#[test]
fn classify_recovers_all_three_tags_from_ideal_geometry() {
    // Center must share the neighbors' z=1.5 plane (see
    // `ideal_square_planar_neighbors`) -- coplanarity is center-relative.
    let center = Point3::new(0.0, 0.0, 1.5);
    for tag in [
        SquarePlanarPermutation::SP1,
        SquarePlanarPermutation::SP2,
        SquarePlanarPermutation::SP3,
    ] {
        let neighbors = ideal_square_planar_neighbors(tag);
        assert_eq!(
            classify_square_planar_geometry(center, neighbors),
            Ok(tag),
            "failed to recover {tag:?}"
        );
    }
}

#[test]
fn classify_rejects_genuinely_tetrahedral_geometry_as_not_coplanar() {
    // Ideal tetrahedral directions (unit vectors), scaled -- never
    // coplanar with the center.
    let center = Point3::zero();
    let neighbors = [
        Point3::new(1.0, 1.0, 1.0),
        Point3::new(1.0, -1.0, -1.0),
        Point3::new(-1.0, 1.0, -1.0),
        Point3::new(-1.0, -1.0, 1.0),
    ];
    let result = classify_square_planar_geometry(center, neighbors);
    assert_eq!(result, Err(SquarePlanarRejectionReason::NotCoplanar));
    assert!(result.unwrap_err().to_string().contains("not coplanar"));
}

#[test]
fn classify_rejects_degenerate_coincident_neighbor() {
    let center = Point3::zero();
    let mut neighbors = ideal_square_planar_neighbors(SquarePlanarPermutation::SP1);
    neighbors[0] = center; // coincides with the center itself
    let result = classify_square_planar_geometry(center, neighbors);
    assert_eq!(
        result,
        Err(SquarePlanarRejectionReason::DegenerateBondVector)
    );
    assert!(
        result
            .unwrap_err()
            .to_string()
            .contains("degenerate bond vector")
    );
}

#[test]
fn classify_rejects_ambiguous_geometry_with_no_trans_pair() {
    // All 4 neighbors clustered within one 90-degree quadrant -- coplanar,
    // but no two are ever close to trans (180 degrees) apart.
    let center = Point3::new(0.0, 0.0, 1.5);
    let at = |deg: f64| -> Point3 {
        let r = deg.to_radians();
        Point3::new(1.5 * r.cos(), 1.5 * r.sin(), 1.5)
    };
    let neighbors = [at(0.0), at(20.0), at(40.0), at(60.0)];
    let result = classify_square_planar_geometry(center, neighbors);
    assert_eq!(
        result,
        Err(SquarePlanarRejectionReason::AmbiguousTransPairing)
    );
    assert!(result.unwrap_err().to_string().contains("trans-pairing"));
}

/// Build a 5-atom (center + 4 ligand) molecule plus a matching `Coords3D`
/// conformer encoding `tag`'s ideal geometry. `center_element` lets
/// callers probe the element-eligibility gate (RFC §6).
fn square_planar_fixture(
    center_element: Element,
    tag: SquarePlanarPermutation,
) -> (Molecule, Coords3D) {
    let mut b = MoleculeBuilder::new();
    let center = b.add_atom(Atom::new(center_element));
    let cl1 = b.add_atom(Atom::new(Element::CL));
    let cl2 = b.add_atom(Atom::new(Element::CL));
    let n1 = b.add_atom(Atom::new(Element::N));
    let n2 = b.add_atom(Atom::new(Element::N));
    b.add_bond(center, cl1, BondOrder::Single).unwrap();
    b.add_bond(center, cl2, BondOrder::Single).unwrap();
    b.add_bond(center, n1, BondOrder::Single).unwrap();
    b.add_bond(center, n2, BondOrder::Single).unwrap();
    let mol = b.build();

    let neighbor_pts = ideal_square_planar_neighbors(tag);
    let points = vec![
        Point3::new(0.0, 0.0, 1.5), // center
        neighbor_pts[0],
        neighbor_pts[1],
        neighbor_pts[2],
        neighbor_pts[3],
    ];
    (mol, Coords3D { points })
}

#[test]
fn perceive_assigns_all_three_tags_for_an_undefined_valence_element() {
    for tag in [
        SquarePlanarPermutation::SP1,
        SquarePlanarPermutation::SP2,
        SquarePlanarPermutation::SP3,
    ] {
        let (mut mol, conformer) = square_planar_fixture(Element::PT, tag);
        let diagnostics = perceive_square_planar_from_3d(&mut mol, &conformer);
        assert!(
            diagnostics.is_empty(),
            "{tag:?}: unexpected {diagnostics:?}"
        );
        assert_eq!(mol.atom(AtomIdx(0)).chirality, Chirality::SquarePlanar(tag));
        assert_eq!(
            mol.stereo_neighbor_order(AtomIdx(0)),
            Some([1u32, 2, 3, 4].as_slice())
        );
    }
}

#[test]
fn perceive_never_tags_an_element_with_a_defined_valence() {
    // Identical coplanar-square coordinates, but Carbon has a defined
    // (organic-subset) valence list -- RDKit itself does not perceive
    // non-tetrahedral chirality for such elements either (RFC §4/§6),
    // even from geometrically-square coordinates.
    let (mut mol, conformer) = square_planar_fixture(Element::C, SquarePlanarPermutation::SP1);
    let diagnostics = perceive_square_planar_from_3d(&mut mol, &conformer);
    assert!(diagnostics.is_empty());
    assert_eq!(mol.atom(AtomIdx(0)).chirality, Chirality::None);
}

#[test]
fn perceive_reports_a_diagnostic_for_coplanar_but_ambiguous_geometry() {
    let mut b = MoleculeBuilder::new();
    let center = b.add_atom(Atom::new(Element::PT));
    let cl1 = b.add_atom(Atom::new(Element::CL));
    let cl2 = b.add_atom(Atom::new(Element::CL));
    let n1 = b.add_atom(Atom::new(Element::N));
    let n2 = b.add_atom(Atom::new(Element::N));
    b.add_bond(center, cl1, BondOrder::Single).unwrap();
    b.add_bond(center, cl2, BondOrder::Single).unwrap();
    b.add_bond(center, n1, BondOrder::Single).unwrap();
    b.add_bond(center, n2, BondOrder::Single).unwrap();
    let mut mol = b.build();

    let at = |deg: f64| -> Point3 {
        let r = deg.to_radians();
        Point3::new(1.5 * r.cos(), 1.5 * r.sin(), 1.5)
    };
    let points = vec![
        Point3::new(0.0, 0.0, 1.5),
        at(0.0),
        at(20.0),
        at(40.0),
        at(60.0),
    ];
    let conformer = Coords3D { points };

    let diagnostics = perceive_square_planar_from_3d(&mut mol, &conformer);
    assert_eq!(
        diagnostics,
        vec![SquarePlanarPerceptionDiagnostic {
            atom: AtomIdx(0),
            reason: SquarePlanarRejectionReason::AmbiguousTransPairing,
        }]
    );
    assert_eq!(mol.atom(AtomIdx(0)).chirality, Chirality::None);
}

#[test]
fn validate_is_a_no_op_for_a_molecule_with_no_square_planar_atom() {
    let (mol, _conformer) = square_planar_fixture(Element::PT, SquarePlanarPermutation::SP1);
    // No chirality was set on this fixture yet (perceive was never
    // called) -- validate must be Ok regardless of conformer presence.
    assert!(validate_square_planar_for_write(&mol, None, MolFormat::V2000).is_ok());
}

#[test]
fn validate_rejects_no_conformer_supplied() {
    let (mut mol, _conformer) = square_planar_fixture(Element::PT, SquarePlanarPermutation::SP1);
    mol.set_chirality(
        AtomIdx(0),
        Chirality::SquarePlanar(SquarePlanarPermutation::SP1),
    );
    mol.set_stereo_neighbor_order(AtomIdx(0), vec![1, 2, 3, 4]);
    let err = validate_square_planar_for_write(&mol, None, MolFormat::V2000).unwrap_err();
    assert_eq!(err.reason, UnsupportedStereoReason::NoConformerSupplied);
    assert_eq!(err.format, MolFormat::V2000);
    assert_eq!(err.geometry, StereoGeometry::SquarePlanar);
    assert!(
        err.to_string()
            .contains("atom 0 (SquarePlanar stereo) to MOL V2000")
    );
    assert!(err.to_string().contains("no 3D conformer supplied"));
}

#[test]
fn validate_rejects_whole_molecule_flat_conformer() {
    let (mut mol, mut conformer) = square_planar_fixture(Element::PT, SquarePlanarPermutation::SP1);
    mol.set_chirality(
        AtomIdx(0),
        Chirality::SquarePlanar(SquarePlanarPermutation::SP1),
    );
    mol.set_stereo_neighbor_order(AtomIdx(0), vec![1, 2, 3, 4]);
    // Flatten every z to exactly 0 -- the ordinary "2D depiction, no
    // real 3D data" case (RFC §10), indistinguishable from wedge-only
    // MOL input by this crate's own reader.
    for p in &mut conformer.points {
        p.z = 0.0;
    }
    let err =
        validate_square_planar_for_write(&mol, Some(&conformer), MolFormat::V3000).unwrap_err();
    assert_eq!(
        err.reason,
        UnsupportedStereoReason::WholeMoleculeConformerFlat
    );
    assert!(err.to_string().contains("MOL V3000"));
    assert!(err.to_string().contains("flat/indeterminate"));
}

#[test]
fn validate_rejects_geometry_tag_mismatch() {
    // Declare SP1 but supply SP2-shaped coordinates.
    let (mut mol, conformer) = square_planar_fixture(Element::PT, SquarePlanarPermutation::SP2);
    mol.set_chirality(
        AtomIdx(0),
        Chirality::SquarePlanar(SquarePlanarPermutation::SP1),
    );
    mol.set_stereo_neighbor_order(AtomIdx(0), vec![1, 2, 3, 4]);
    let err =
        validate_square_planar_for_write(&mol, Some(&conformer), MolFormat::V2000).unwrap_err();
    assert_eq!(
        err.reason,
        UnsupportedStereoReason::GeometryTagMismatch {
            computed: SquarePlanarPermutation::SP2
        }
    );
    assert!(err.to_string().contains("geometry encodes SP2"));
    assert!(err.to_string().contains("does not match the declared tag"));
}

#[test]
fn validate_rejects_implicit_hydrogen_neighbor_slot() {
    let (mut mol, conformer) = square_planar_fixture(Element::PT, SquarePlanarPermutation::SP1);
    mol.set_chirality(
        AtomIdx(0),
        Chirality::SquarePlanar(SquarePlanarPermutation::SP1),
    );
    mol.set_stereo_neighbor_order(AtomIdx(0), vec![1, 2, 3, STEREO_H_SENTINEL]);
    let err =
        validate_square_planar_for_write(&mol, Some(&conformer), MolFormat::V2000).unwrap_err();
    assert_eq!(
        err.reason,
        UnsupportedStereoReason::ImplicitHydrogenNeighbor
    );
    assert!(err.to_string().contains("implicit-hydrogen slot"));
}

#[test]
fn validate_accepts_matching_geometry_and_checked_writer_produces_output() {
    let (mut mol, conformer) = square_planar_fixture(Element::PT, SquarePlanarPermutation::SP1);
    mol.set_chirality(
        AtomIdx(0),
        Chirality::SquarePlanar(SquarePlanarPermutation::SP1),
    );
    mol.set_stereo_neighbor_order(AtomIdx(0), vec![1, 2, 3, 4]);
    assert!(validate_square_planar_for_write(&mol, Some(&conformer), MolFormat::V2000).is_ok());

    let block = write_mol_with_conformer_checked(&mol, &MolMetadata::default(), &conformer)
        .expect("matching geometry must write successfully");
    assert!(block.contains("V2000"));
    assert!(block.contains("Pt"));
}

/// The `wedge_vs_3d_conflicts` regression this PR fixes: before the
/// `is_tetrahedral()` gate, ANY non-`None` chirality (not just
/// `Chirality::None`) fell through into a computation that only ever
/// produces `Chirality::Clockwise`/`CounterClockwise` and compares that
/// against `atom.chirality` -- which can never equal
/// `Chirality::SquarePlanar`, so every square-planar-tagged atom with a
/// real conformer would have been flagged as a spurious
/// `WedgeVs3DParityConflict`, regardless of whether its geometry was
/// actually self-consistent.
#[test]
fn wedge_vs_3d_conflicts_skips_square_planar_chirality() {
    let (mut mol, conformer) = square_planar_fixture(Element::PT, SquarePlanarPermutation::SP1);
    mol.set_chirality(
        AtomIdx(0),
        Chirality::SquarePlanar(SquarePlanarPermutation::SP1),
    );
    mol.set_stereo_neighbor_order(AtomIdx(0), vec![1, 2, 3, 4]);
    let diagnostics = wedge_vs_3d_conflicts(&mol, &conformer);
    assert!(
        diagnostics.is_empty(),
        "square-planar chirality must never reach the tetrahedral-only conflict check: {diagnostics:?}"
    );
}
