use super::*;
use chematic_smiles::parse;

fn geometry(values: &[[f64; 3]]) -> Coords3D {
    let mut result = Coords3D::new_zeroed(values.len());
    for (i, [x, y, z]) in values.iter().copied().enumerate() {
        result.set(AtomIdx(i as u32), Point3::new(x, y, z));
    }
    result
}

#[test]
fn checked_length_rejects_overflow_but_accepts_large_finite_distance() {
    let mol = parse("CC").unwrap();
    let huge = geometry(&[[1e308, 0., 0.], [-1e308, 0., 0.]]);
    assert_eq!(
        try_get_bond_length(&huge, &mol, AtomIdx(0), AtomIdx(1)),
        Err(MolTransformError::NonFiniteCoordinates)
    );
    let large = geometry(&[[0., 0., 0.], [1e200, 0., 0.]]);
    assert_eq!(
        try_get_bond_length(&large, &mol, AtomIdx(0), AtomIdx(1)),
        Ok(1e200)
    );
    assert_eq!(
        set_bond_length(&huge, &mol, AtomIdx(0), AtomIdx(1), 1.),
        Err(MolTransformError::NonFiniteCoordinates)
    );
}

#[test]
fn checked_length_edit_rejects_overflow_in_descendant_translation() {
    let mol = parse("CCC").unwrap();
    let coords = geometry(&[[0., 0., 0.], [1., 0., 0.], [1e308, 0., 0.]]);
    assert_eq!(
        set_bond_length(&coords, &mol, AtomIdx(0), AtomIdx(1), 1e308),
        Err(MolTransformError::NonFiniteCoordinates)
    );
}

#[test]
fn checked_angle_operations_reject_nonfinite_intermediates() {
    let mol = parse("CCC").unwrap();
    let coords = geometry(&[[1e200, 0., 0.], [0., 0., 0.], [1e200, 1e200, 0.]]);
    assert_eq!(
        try_get_bond_angle_deg(&coords, &mol, AtomIdx(0), AtomIdx(1), AtomIdx(2)),
        Err(MolTransformError::NonFiniteCoordinates)
    );
    assert_eq!(
        set_bond_angle(&coords, &mol, AtomIdx(0), AtomIdx(1), AtomIdx(2), 1.),
        Err(MolTransformError::NonFiniteCoordinates)
    );
}

#[test]
fn checked_dihedral_operations_reject_nonfinite_intermediates() {
    let mol = parse("CCCC").unwrap();
    let coords = geometry(&[
        [1e200, 0., 0.],
        [0., 0., 0.],
        [0., 1e200, 0.],
        [0., 1e200, 1e200],
    ]);
    assert_eq!(
        try_get_dihedral_deg(
            &coords,
            &mol,
            AtomIdx(0),
            AtomIdx(1),
            AtomIdx(2),
            AtomIdx(3)
        ),
        Err(MolTransformError::NonFiniteCoordinates)
    );
    assert_eq!(
        try_set_dihedral(
            &coords,
            &mol,
            AtomIdx(0),
            AtomIdx(1),
            AtomIdx(2),
            AtomIdx(3),
            1.
        ),
        Err(MolTransformError::NonFiniteCoordinates)
    );
}

#[test]
fn checked_angles_reject_overflow_even_when_quotient_looks_finite() {
    let mol = parse("CCC").unwrap();
    let coords = geometry(&[[1e200, 0., 0.], [0., 0., 0.], [0., 1e200, 0.]]);
    assert!(get_bond_angle_deg(&coords, AtomIdx(0), AtomIdx(1), AtomIdx(2)).is_finite());
    assert_eq!(
        try_get_bond_angle_deg(&coords, &mol, AtomIdx(0), AtomIdx(1), AtomIdx(2)),
        Err(MolTransformError::NonFiniteCoordinates)
    );
    assert_eq!(
        set_bond_angle(&coords, &mol, AtomIdx(0), AtomIdx(1), AtomIdx(2), 1.),
        Err(MolTransformError::NonFiniteCoordinates)
    );
}

#[test]
fn checked_dihedral_rejects_overflowed_orientation_sign() {
    let mol = parse("CCCC").unwrap();
    let s = 1e70;
    let coords = geometry(&[[s, 0., 0.], [0., 0., 0.], [0., s, 0.], [0., s, s]]);
    assert_eq!(
        try_get_dihedral_deg(
            &coords,
            &mol,
            AtomIdx(0),
            AtomIdx(1),
            AtomIdx(2),
            AtomIdx(3)
        ),
        Err(MolTransformError::NonFiniteCoordinates)
    );
    assert_eq!(
        try_set_dihedral(
            &coords,
            &mol,
            AtomIdx(0),
            AtomIdx(1),
            AtomIdx(2),
            AtomIdx(3),
            1.
        ),
        Err(MolTransformError::NonFiniteCoordinates)
    );
}

#[test]
fn canonical_transform_rejects_centroid_and_covariance_overflow() {
    let mol = parse("CC").unwrap();
    for values in [
        [[1e308, 0., 0.], [1e308, 0., 0.]],
        [[1e200, 0., 0.], [-1e200, 0., 0.]],
    ] {
        let coords = geometry(&values);
        assert_eq!(
            compute_canonical_transform(&coords, &mol, None, false, false),
            Err(MolTransformError::NonFiniteCoordinates)
        );
    }
}

#[test]
fn canonicalized_ignored_atoms_must_also_remain_finite() {
    let mol = parse("[H]C").unwrap();
    let coords = geometry(&[[1e308, 0., 0.], [-1e308, 0., 0.]]);
    assert_eq!(
        canonicalize_conformer(&coords, &mol, Some([-1e308, 0., 0.]), false, true),
        Err(MolTransformError::NonFiniteCoordinates)
    );
}

#[test]
fn test_get_bond_length() {
    let mol = parse("CC").unwrap();
    let coords = crate::dg::generate_coords(&mol);
    let len = get_bond_length(&coords, AtomIdx(0), AtomIdx(1));
    // C-C single bond ≈ 1.54 Å
    assert!((len - 1.54).abs() < 0.1);
}

#[test]
fn test_get_bond_angle() {
    let mol = parse("CCC").unwrap();
    let coords = crate::dg::generate_coords(&mol);
    let angle = get_bond_angle(&coords, AtomIdx(0), AtomIdx(1), AtomIdx(2));
    // C-C-C sp3 tetrahedral ≈ 109.5° ≈ 1.91 rad
    assert!((angle - std::f64::consts::PI / 2.0).abs() < 0.5);
}

#[test]
fn test_compute_centroid() {
    let mol = parse("C").unwrap();
    let coords = crate::dg::generate_coords(&mol);
    let [cx, cy, cz] = compute_centroid(&coords);
    // Single carbon — centroid should be close to its position
    assert!(cx.is_finite() && cy.is_finite() && cz.is_finite());
}

#[test]
fn test_center_on_origin() {
    let mol = parse("CC").unwrap();
    let mut coords = crate::dg::generate_coords(&mol);
    // Translate first
    let p0 = coords.get(AtomIdx(0));
    coords.set(
        AtomIdx(0),
        Point3 {
            x: p0.x + 10.0,
            y: p0.y + 20.0,
            z: p0.z + 30.0,
        },
    );

    let centered = center_on_origin(&coords);
    let [cx, cy, cz] = compute_centroid(&centered);
    assert!(cx.abs() < 1e-10 && cy.abs() < 1e-10 && cz.abs() < 1e-10);
}

#[test]
fn test_transform_matrix() {
    let mol = parse("C").unwrap();
    let coords = crate::dg::generate_coords(&mol);

    // Identity matrix
    let identity = [
        [1.0, 0.0, 0.0, 0.0],
        [0.0, 1.0, 0.0, 0.0],
        [0.0, 0.0, 1.0, 0.0],
        [0.0, 0.0, 0.0, 1.0],
    ];
    let result = transform_conformer(&coords, &identity);
    let p_orig = coords.get(AtomIdx(0));
    let p_result = result.get(AtomIdx(0));
    assert!((p_orig.x - p_result.x).abs() < 1e-10);

    // Translation by (5, 10, 15)
    let translation = [
        [1.0, 0.0, 0.0, 5.0],
        [0.0, 1.0, 0.0, 10.0],
        [0.0, 0.0, 1.0, 15.0],
        [0.0, 0.0, 0.0, 1.0],
    ];
    let result = transform_conformer(&coords, &translation);
    let p_result = result.get(AtomIdx(0));
    assert!((p_result.x - p_orig.x - 5.0).abs() < 1e-10);
    assert!((p_result.y - p_orig.y - 10.0).abs() < 1e-10);
    assert!((p_result.z - p_orig.z - 15.0).abs() < 1e-10);
}

#[test]
fn test_find_rotated_atoms_linear() {
    // Linear chain: C-C-C-C
    let mol = parse("CCCC").unwrap();
    let rotated = find_rotated_atoms(&mol, AtomIdx(1), AtomIdx(2));
    // Rotating around bond 1-2, atom 1 stays, atom 2+ rotate
    assert!(rotated.contains(&AtomIdx(2)));
    assert!(rotated.contains(&AtomIdx(3)));
    assert!(!rotated.contains(&AtomIdx(0)));
    assert!(!rotated.contains(&AtomIdx(1)));
}

#[test]
fn test_find_rotated_atoms_branched() {
    // Branched: C(C)C with bond 0-1
    let mol = parse("CC(C)C").unwrap();
    let rotated = find_rotated_atoms(&mol, AtomIdx(0), AtomIdx(1));
    // Rotating around bond 0-1, atom 0 stays, atoms 1+ rotate
    assert!(rotated.contains(&AtomIdx(1)));
    assert!(rotated.contains(&AtomIdx(2)));
    assert!(rotated.contains(&AtomIdx(3)));
    assert!(!rotated.contains(&AtomIdx(0)));
}

#[test]
fn test_set_dihedral_linear() {
    let mol = parse("CCCC").unwrap();
    let mut coords = Coords3D::new_zeroed(4);
    coords.set(AtomIdx(0), Point3::new(0.0, 0.0, 0.0));
    coords.set(AtomIdx(1), Point3::new(1.0, 0.0, 0.0));
    coords.set(AtomIdx(2), Point3::new(1.0, 1.0, 0.0));
    coords.set(AtomIdx(3), Point3::new(2.0, 1.0, 1.0));
    let original_p3 = coords.get(AtomIdx(3));

    let target = 60.0_f64.to_radians();
    let result = set_dihedral(
        &coords,
        &mol,
        AtomIdx(0),
        AtomIdx(1),
        AtomIdx(2),
        AtomIdx(3),
        target,
    );
    let new_p3 = result.get(AtomIdx(3));

    let dist_change = original_p3.distance(&new_p3);
    assert!(
        dist_change > 0.1,
        "Atom position should change for different dihedral"
    );

    let dihedral = get_dihedral(&result, AtomIdx(0), AtomIdx(1), AtomIdx(2), AtomIdx(3)).unwrap();
    assert!((dihedral - target).abs() < 1e-8);
}

#[test]
fn test_set_dihedral_degenerate() {
    let mol = parse("CCC").unwrap();
    let coords = crate::dg::generate_coords(&mol);

    // Degenerate case: C and D are too close (not a valid 4-atom chain)
    // Should return coords unchanged or early
    let result = set_dihedral(
        &coords,
        &mol,
        AtomIdx(0),
        AtomIdx(1),
        AtomIdx(2),
        AtomIdx(2),
        180.0,
    );
    let p = result.get(AtomIdx(0));
    let p_orig = coords.get(AtomIdx(0));

    // Degenerate input should not crash; coords may be unchanged
    assert!((p.x - p_orig.x).abs() < 1e-8);
}

#[test]
fn set_bond_length_moves_the_selected_side_as_a_rigid_fragment() {
    let mol = parse("CCCC").unwrap();
    let mut coords = Coords3D::new_zeroed(4);
    for i in 0..4 {
        coords.set(AtomIdx(i), Point3::new(i as f64, 0.0, 0.0));
    }

    let result = set_bond_length(&coords, &mol, AtomIdx(0), AtomIdx(1), 2.0).unwrap();
    assert!((get_bond_length(&result, AtomIdx(0), AtomIdx(1)) - 2.0).abs() < 1e-12);
    assert_eq!(result.get(AtomIdx(0)), Point3::new(0.0, 0.0, 0.0));
    assert_eq!(result.get(AtomIdx(1)), Point3::new(2.0, 0.0, 0.0));
    assert_eq!(result.get(AtomIdx(2)), Point3::new(3.0, 0.0, 0.0));
    assert_eq!(result.get(AtomIdx(3)), Point3::new(4.0, 0.0, 0.0));
}

#[test]
fn set_bond_length_rejects_ring_bonds() {
    let mol = parse("C1CCCCC1").unwrap();
    let coords = crate::dg::generate_coords(&mol);
    assert!(matches!(
        set_bond_length(&coords, &mol, AtomIdx(0), AtomIdx(1), 2.0),
        Err(MolTransformError::RingBond { .. })
    ));
}

#[test]
fn set_bond_angle_moves_the_selected_side_as_a_rigid_fragment() {
    let mol = parse("CCCC").unwrap();
    let mut coords = Coords3D::new_zeroed(4);
    coords.set(AtomIdx(0), Point3::new(1.0, 0.0, 0.0));
    coords.set(AtomIdx(1), Point3::new(0.0, 0.0, 0.0));
    coords.set(AtomIdx(2), Point3::new(0.0, 1.0, 0.0));
    coords.set(AtomIdx(3), Point3::new(0.0, 2.0, 0.0));

    let result = set_bond_angle(
        &coords,
        &mol,
        AtomIdx(0),
        AtomIdx(1),
        AtomIdx(2),
        60.0_f64.to_radians(),
    )
    .unwrap();
    assert!((get_bond_angle_deg(&result, AtomIdx(0), AtomIdx(1), AtomIdx(2)) - 60.0).abs() < 1e-10);
    assert!((get_bond_length(&result, AtomIdx(2), AtomIdx(3)) - 1.0).abs() < 1e-12);
    assert_eq!(result.get(AtomIdx(0)), coords.get(AtomIdx(0)));
    assert_eq!(result.get(AtomIdx(1)), coords.get(AtomIdx(1)));
}

#[test]
fn set_bond_angle_rejects_two_ring_bonds() {
    let mol = parse("C1CCCCC1").unwrap();
    let coords = crate::dg::generate_coords(&mol);
    assert_eq!(
        set_bond_angle(
            &coords,
            &mol,
            AtomIdx(0),
            AtomIdx(1),
            AtomIdx(2),
            90.0_f64.to_radians(),
        ),
        Err(MolTransformError::BothAngleBondsInRing)
    );
}

#[test]
fn checked_dihedral_rejects_a_ring_central_bond() {
    let mol = parse("C1CCCCC1").unwrap();
    let coords = crate::dg::generate_coords(&mol);
    assert!(matches!(
        try_set_dihedral(
            &coords,
            &mol,
            AtomIdx(0),
            AtomIdx(1),
            AtomIdx(2),
            AtomIdx(3),
            60.0_f64.to_radians(),
        ),
        Err(MolTransformError::RingBond { .. })
    ));
}

#[test]
fn checked_transforms_reject_coordinate_count_and_non_finite_targets() {
    let mol = parse("CC").unwrap();
    let coords = Coords3D::new_zeroed(1);
    assert!(matches!(
        set_bond_length(&coords, &mol, AtomIdx(0), AtomIdx(1), 1.5),
        Err(MolTransformError::CoordinateCountMismatch { .. })
    ));

    let coords = crate::dg::generate_coords(&mol);
    assert_eq!(
        set_bond_length(&coords, &mol, AtomIdx(0), AtomIdx(1), f64::NAN),
        Err(MolTransformError::NonFiniteTarget)
    );
}

#[test]
fn checked_measurements_reject_degenerate_coordinates() {
    let mol = parse("CCC").unwrap();
    let mut coords = Coords3D::new_zeroed(3);
    coords.set(AtomIdx(2), Point3::new(1.0, 0.0, 0.0));
    assert!(matches!(
        try_get_bond_angle_deg(&coords, &mol, AtomIdx(0), AtomIdx(1), AtomIdx(2)),
        Err(MolTransformError::CoincidentAtoms { .. })
    ));
}

#[test]
fn transform_errors_have_stable_actionable_messages() {
    let cases = [
        (
            MolTransformError::CoordinateCountMismatch {
                expected: 4,
                actual: 3,
            },
            "expected 4 coordinates, got 3",
        ),
        (
            MolTransformError::AtomIndexOutOfRange {
                atom: 7,
                atom_count: 4,
            },
            "atom index 7 is out of range for 4 atoms",
        ),
        (
            MolTransformError::NonFiniteCoordinates,
            "coordinates must all be finite",
        ),
        (
            MolTransformError::NonFiniteCenter,
            "canonicalization center must be finite",
        ),
        (
            MolTransformError::NonFiniteTarget,
            "target value must be finite",
        ),
        (
            MolTransformError::NoAtomsSelected,
            "canonicalization requires at least one selected atom",
        ),
        (
            MolTransformError::AtomsNotBonded { atom1: 0, atom2: 2 },
            "atoms 0 and 2 must be bonded",
        ),
        (
            MolTransformError::RingBond { atom1: 1, atom2: 2 },
            "bond (1,2) must not belong to a ring",
        ),
        (
            MolTransformError::BothAngleBondsInRing,
            "both bonds defining the angle must not belong to a ring",
        ),
        (
            MolTransformError::CoincidentAtoms { atom1: 2, atom2: 3 },
            "atoms 2 and 3 have identical 3D coordinates",
        ),
        (
            MolTransformError::CollinearAngle,
            "angle rotation axis is undefined for collinear atoms",
        ),
        (
            MolTransformError::UndefinedDihedral,
            "dihedral is undefined for collinear atoms",
        ),
    ];

    for (error, expected) in cases {
        assert_eq!(error.to_string(), expected);
    }
}

#[test]
fn checked_measurements_cover_success_and_validation_failures() {
    let mol = parse("CCCC").unwrap();
    let mut coords = Coords3D::new_zeroed(4);
    coords.set(AtomIdx(0), Point3::new(0.0, 1.0, 0.0));
    coords.set(AtomIdx(1), Point3::new(0.0, 0.0, 0.0));
    coords.set(AtomIdx(2), Point3::new(1.0, 0.0, 0.0));
    coords.set(AtomIdx(3), Point3::new(1.0, 1.0, 1.0));

    assert_eq!(
        try_get_bond_length(&coords, &mol, AtomIdx(0), AtomIdx(1)).unwrap(),
        1.0
    );
    assert!(
        (try_get_bond_angle_deg(&coords, &mol, AtomIdx(0), AtomIdx(1), AtomIdx(2)).unwrap() - 90.0)
            .abs()
            < 1e-12
    );
    assert!(
        try_get_dihedral_deg(
            &coords,
            &mol,
            AtomIdx(0),
            AtomIdx(1),
            AtomIdx(2),
            AtomIdx(3),
        )
        .unwrap()
        .is_finite()
    );

    assert!(matches!(
        try_get_bond_length(&coords, &mol, AtomIdx(0), AtomIdx(9)),
        Err(MolTransformError::AtomIndexOutOfRange { atom: 9, .. })
    ));

    let mut non_finite = coords.clone();
    non_finite.set(AtomIdx(0), Point3::new(f64::INFINITY, 0.0, 0.0));
    assert_eq!(
        try_get_bond_length(&non_finite, &mol, AtomIdx(0), AtomIdx(1)),
        Err(MolTransformError::NonFiniteCoordinates)
    );

    assert!(matches!(
        set_bond_length(&coords, &mol, AtomIdx(0), AtomIdx(2), 1.0),
        Err(MolTransformError::AtomsNotBonded { .. })
    ));
}

#[test]
fn checked_setters_classify_coincident_collinear_and_noop_geometry() {
    let bond = parse("CC").unwrap();
    let coincident_bond = Coords3D::new_zeroed(2);
    assert!(matches!(
        set_bond_length(&coincident_bond, &bond, AtomIdx(0), AtomIdx(1), 1.5,),
        Err(MolTransformError::CoincidentAtoms { .. })
    ));

    let angle = parse("CCC").unwrap();
    let mut first_coincident = Coords3D::new_zeroed(3);
    first_coincident.set(AtomIdx(2), Point3::new(1.0, 0.0, 0.0));
    assert!(matches!(
        set_bond_angle(
            &first_coincident,
            &angle,
            AtomIdx(0),
            AtomIdx(1),
            AtomIdx(2),
            1.0,
        ),
        Err(MolTransformError::CoincidentAtoms { atom1: 0, atom2: 1 })
    ));

    let mut second_coincident = Coords3D::new_zeroed(3);
    second_coincident.set(AtomIdx(0), Point3::new(1.0, 0.0, 0.0));
    assert!(matches!(
        set_bond_angle(
            &second_coincident,
            &angle,
            AtomIdx(0),
            AtomIdx(1),
            AtomIdx(2),
            1.0,
        ),
        Err(MolTransformError::CoincidentAtoms { atom1: 1, atom2: 2 })
    ));

    let mut collinear = Coords3D::new_zeroed(3);
    collinear.set(AtomIdx(0), Point3::new(-1.0, 0.0, 0.0));
    collinear.set(AtomIdx(2), Point3::new(1.0, 0.0, 0.0));
    let current = get_bond_angle(&collinear, AtomIdx(0), AtomIdx(1), AtomIdx(2));
    assert_eq!(
        set_bond_angle(
            &collinear,
            &angle,
            AtomIdx(0),
            AtomIdx(1),
            AtomIdx(2),
            current,
        )
        .unwrap(),
        collinear
    );
    assert_eq!(
        set_bond_angle(&collinear, &angle, AtomIdx(0), AtomIdx(1), AtomIdx(2), 1.0,),
        Err(MolTransformError::CollinearAngle)
    );
}

#[test]
fn checked_dihedral_measurement_distinguishes_coincident_and_undefined() {
    let mol = parse("CCCC").unwrap();
    let mut coincident = Coords3D::new_zeroed(4);
    coincident.set(AtomIdx(2), Point3::new(1.0, 0.0, 0.0));
    coincident.set(AtomIdx(3), Point3::new(1.0, 1.0, 0.0));
    assert!(matches!(
        try_get_dihedral_deg(
            &coincident,
            &mol,
            AtomIdx(0),
            AtomIdx(1),
            AtomIdx(2),
            AtomIdx(3),
        ),
        Err(MolTransformError::CoincidentAtoms { atom1: 0, atom2: 1 })
    ));

    let mut collinear = Coords3D::new_zeroed(4);
    for atom in 0..4 {
        collinear.set(AtomIdx(atom), Point3::new(atom as f64, 0.0, 0.0));
    }
    assert_eq!(
        try_get_dihedral_deg(
            &collinear,
            &mol,
            AtomIdx(0),
            AtomIdx(1),
            AtomIdx(2),
            AtomIdx(3),
        ),
        Err(MolTransformError::UndefinedDihedral)
    );
}

#[test]
fn canonical_transform_matches_rdkit_principal_axes_fixture() {
    let mol = parse("CCO").unwrap();
    let mut coords = Coords3D::new_zeroed(3);
    coords.set(AtomIdx(0), Point3::new(1.0, 2.0, 3.0));
    coords.set(AtomIdx(1), Point3::new(3.0, 2.0, 3.0));
    coords.set(AtomIdx(2), Point3::new(3.0, 4.0, 5.0));

    let transform = compute_canonical_transform(&coords, &mol, None, false, true).unwrap();
    let rdkit_rows = [
        [
            -0.4597008433809832,
            -0.6279630301995544,
            -0.6279630301995544,
        ],
        [-0.8880738339771153, 0.3250575836718682, 0.3250575836718682],
        [0.0, 0.7071067811865475, -0.7071067811865475],
    ];
    // Eigenvector signs are arbitrary. Compare each axis as a rank-one
    // projector, which proves the same RDKit principal-axis frame without
    // requiring a platform-specific sign convention.
    for axis in 0..3 {
        for row in 0..3 {
            for col in 0..3 {
                let actual = transform.matrix[axis][row] * transform.matrix[axis][col];
                let expected = rdkit_rows[axis][row] * rdkit_rows[axis][col];
                assert!((actual - expected).abs() < 1e-10);
            }
        }
    }
    assert!(rotation_determinant(&transform.matrix) > 0.0);

    let canonical = transform_conformer(&coords, &transform.matrix);
    let [cx, cy, cz] = compute_centroid(&canonical);
    assert!(cx.abs() < 1e-12 && cy.abs() < 1e-12 && cz.abs() < 1e-12);
    for i in 0..3 {
        for j in 0..3 {
            assert!(
                (coords.get(AtomIdx(i)).distance(&coords.get(AtomIdx(j)))
                    - canonical
                        .get(AtomIdx(i))
                        .distance(&canonical.get(AtomIdx(j))))
                .abs()
                    < 1e-12
            );
        }
    }
}

#[test]
fn canonicalize_conformer_is_right_handed_and_normalization_only_scales_eigenvalues() {
    let mol = parse("CC(O)N").unwrap();
    let mut coords = Coords3D::new_zeroed(4);
    coords.set(AtomIdx(0), Point3::new(0.0, 0.0, 0.0));
    coords.set(AtomIdx(1), Point3::new(1.0, 0.0, 0.0));
    coords.set(AtomIdx(2), Point3::new(0.0, 2.0, 0.0));
    coords.set(AtomIdx(3), Point3::new(0.0, 0.0, 3.0));

    let raw = compute_canonical_transform(&coords, &mol, None, false, true).unwrap();
    let normalized = compute_canonical_transform(&coords, &mol, None, true, true).unwrap();
    for row in 0..4 {
        for col in 0..4 {
            assert!((raw.matrix[row][col] - normalized.matrix[row][col]).abs() < 1e-12);
        }
    }
    for i in 0..3 {
        assert!((raw.eigenvalues[i] / 4.0 - normalized.eigenvalues[i]).abs() < 1e-12);
    }
    assert!(rotation_determinant(&raw.matrix) > 0.0);

    let canonical = canonicalize_conformer(&coords, &mol, None, false, true).unwrap();
    let original_volume = signed_tetrahedron_volume(&coords);
    let canonical_volume = signed_tetrahedron_volume(&canonical);
    assert!(original_volume * canonical_volume > 0.0);
}

#[test]
fn canonical_transform_honors_hydrogen_filter_and_explicit_center() {
    let mol = parse("[H]C").unwrap();
    let mut coords = Coords3D::new_zeroed(2);
    coords.set(AtomIdx(0), Point3::new(10.0, 0.0, 0.0));
    coords.set(AtomIdx(1), Point3::new(2.0, 0.0, 0.0));

    let heavy = canonicalize_conformer(&coords, &mol, None, false, true).unwrap();
    assert!(heavy.get(AtomIdx(1)).x.abs() < 1e-12);

    let all = canonicalize_conformer(&coords, &mol, None, false, false).unwrap();
    assert!((all.get(AtomIdx(0)).x.abs() - 4.0).abs() < 1e-12);
    assert!((all.get(AtomIdx(1)).x.abs() - 4.0).abs() < 1e-12);

    let explicit =
        canonicalize_conformer(&coords, &mol, Some([2.0, 0.0, 0.0]), false, true).unwrap();
    assert!(explicit.get(AtomIdx(1)).distance(&Point3::zero()) < 1e-12);
}

#[test]
fn canonical_transform_rejects_invalid_or_empty_selection() {
    let hydrogen = parse("[H]").unwrap();
    let coords = Coords3D::new_zeroed(1);
    assert_eq!(
        compute_canonical_transform(&coords, &hydrogen, None, false, true),
        Err(MolTransformError::NoAtomsSelected)
    );
    assert_eq!(
        compute_canonical_transform(&coords, &hydrogen, Some([f64::NAN, 0.0, 0.0]), false, false,),
        Err(MolTransformError::NonFiniteCenter)
    );

    let carbon = parse("C").unwrap();
    let mut carbon_coords = Coords3D::new_zeroed(1);
    carbon_coords.set(AtomIdx(0), Point3::new(2.0, -3.0, 4.0));
    let canonical = canonicalize_conformer(&carbon_coords, &carbon, None, false, true).unwrap();
    assert!(canonical.get(AtomIdx(0)).distance(&Point3::zero()) < 1e-12);
}

fn signed_tetrahedron_volume(coords: &Coords3D) -> f64 {
    let a = coords.get(AtomIdx(0));
    let ab = coords.get(AtomIdx(1)).sub(&a);
    let ac = coords.get(AtomIdx(2)).sub(&a);
    let ad = coords.get(AtomIdx(3)).sub(&a);
    ab.cross(&ac).dot(&ad) / 6.0
}
