use super::*;

#[test]
fn near_linear_inversion_gradient_matches_high_precision() {
    let fixture: serde_json::Value = serde_json::from_str(include_str!(
        "../../../tests/fixtures/rdkit-sequential-inversion/high-precision.json"
    ))
    .unwrap();
    let rows = fixture["rows"].as_array().unwrap();
    assert_eq!(rows.len(), 96);
    let mut max_delta = 0.0_f64;
    let mut max_scaled_delta = 0.0_f64;
    for (index, row) in rows.iter().enumerate() {
        let pos: Vec<f64> = serde_json::from_value(row["coordinates"].clone()).unwrap();
        let expected: Vec<f64> = serde_json::from_value(row["gradient"].clone()).unwrap();
        let term = inversion(
            [0, 1, 2, 3],
            row["atomic_number"].as_u64().unwrap() as usize,
            row["carbonyl"].as_bool().unwrap(),
            row["scale"].as_f64().unwrap(),
        );
        let field = Etk3dField {
            contribs: vec![Contrib::Inversions(vec![term])],
        };
        let mut actual = vec![0.0; pos.len()];
        field.grad_corrected(&pos, &mut actual);
        if row["source_index"].as_u64() == Some(9) {
            let mut legacy_gradient = vec![0.0; pos.len()];
            field.grad(&pos, &mut legacy_gradient);
            assert!((legacy_gradient[1] - expected[1]).abs() > 1.0);
        }
        for (component, (&value, &reference)) in actual.iter().zip(&expected).enumerate() {
            let delta = (value - reference).abs();
            max_delta = max_delta.max(delta);
            max_scaled_delta = max_scaled_delta.max(delta / (1.0 + reference.abs()));
            assert!(
                delta < 1e-8 * (1.0 + reference.abs()),
                "row {index}, component {component}: {value} != {reference}"
            );
        }
    }
    eprintln!(
        "maximum absolute gradient delta from high precision: {max_delta:e}; scaled: {max_scaled_delta:e}"
    );
}

#[test]
fn inversion_energy_and_gradient_match_pinned_rdkit_wheel() {
    let fixture: serde_json::Value = serde_json::from_str(include_str!(
        "../../../tests/fixtures/rdkit-sequential-inversion/rdkit-2026.09.3-macos-arm64.json"
    ))
    .unwrap();
    assert_eq!(fixture["rdkit_version"], "2026.09.3");
    let rows = fixture["rows"].as_array().unwrap();
    assert_eq!(rows.len(), 512);
    let mut max_energy_delta = 0.0_f64;
    let mut max_gradient_delta = 0.0_f64;
    for (index, row) in rows.iter().enumerate() {
        // Near collinearity the stable gradient intentionally differs from
        // RDKit's cancellation-prone result; test it against high precision.
        if matches!(index % 64, 8..=19) {
            continue;
        }
        let position: Vec<f64> = serde_json::from_value(row["coordinates"].clone()).unwrap();
        let expected_gradient: Vec<f64> = serde_json::from_value(row["gradient"].clone()).unwrap();
        let term = inversion(
            [0, 1, 2, 3],
            row["atomic_number"].as_u64().unwrap() as usize,
            row["carbonyl"].as_bool().unwrap(),
            row["scale"].as_f64().unwrap(),
        );
        let field = Etk3dField {
            contribs: vec![Contrib::Inversions(vec![term])],
        };
        let energy = field.energy(&position);
        let expected_energy = row["energy"].as_f64().unwrap();
        let delta = (energy - expected_energy).abs();
        max_energy_delta = max_energy_delta.max(delta);
        assert!(
            delta <= 2e-9 * (1.0 + expected_energy.abs()),
            "row {index}: energy {energy} != {expected_energy}"
        );
        let mut gradient = vec![0.0; position.len()];
        field.grad(&position, &mut gradient);
        for (component, (&actual, &expected)) in gradient.iter().zip(&expected_gradient).enumerate()
        {
            let delta = (actual - expected).abs();
            max_gradient_delta = max_gradient_delta.max(delta);
            assert!(
                delta <= 2e-9 * (1.0 + expected.abs()),
                "row {index}, component {component}: {actual} != {expected}"
            );
        }
    }
    eprintln!(
        "maximum absolute energy delta {max_energy_delta:e}, gradient delta {max_gradient_delta:e}"
    );
}

#[test]
fn gaussian_basic_knowledge_adds_ring_and_forced_terms() {
    let benzene = chematic_chem::add_hydrogens(&chematic_smiles::parse("c1ccccc1").unwrap());
    let view = chematic_smiles::rdkit_mol_view(&benzene).unwrap();
    let (_, ring_terms) = prepare_gaussian_v4_terms(&view, &[], false, true, false, false).unwrap();
    assert_eq!(ring_terms.len(), 6);
    let mut details = CrystalFfDetails::default();
    add_basic_impropers(&view, &mut details);
    assert_eq!(details.improper_atoms.len(), 6);

    let amide = chematic_chem::add_hydrogens(&chematic_smiles::parse("CC(=O)NC").unwrap());
    let view = chematic_smiles::rdkit_mol_view(&amide).unwrap();
    let forced = ForcedTorsion {
        atoms: [0, 1, 3, 4],
        cis: false,
    };
    let (_, terms) =
        prepare_gaussian_v4_terms(&view, &[forced], false, true, false, false).unwrap();
    assert_eq!(terms, vec![forced.atoms]);
    let experimental = super::super::gaussian_torsion_patterns::match_v4_experimental_torsions(
        &view, false, false,
    )
    .unwrap();
    assert!(experimental.iter().any(|term| term.atoms == [2, 1, 3, 4]));
    let (_, with_experimental) =
        prepare_gaussian_v4_terms(&view, &[forced], true, true, false, false).unwrap();
    assert_eq!(with_experimental, terms);
    let second = ForcedTorsion {
        atoms: [2, 1, 3, 4],
        cis: true,
    };
    let (_, repeated_forced) =
        prepare_gaussian_v4_terms(&view, &[forced, second], false, true, false, false).unwrap();
    assert_eq!(repeated_forced, terms);
}

fn close(actual: f64, expected: f64, tolerance: f64) {
    assert!(
        (actual - expected).abs() <= tolerance * (1.0 + expected.abs()),
        "{actual} != {expected}"
    );
}

fn check_gradient(field: &Etk3dField, pos: &[f64]) {
    let mut grad = vec![0.0; pos.len()];
    field.grad(pos, &mut grad);
    for i in 0..pos.len() {
        let mut plus = pos.to_vec();
        let mut minus = pos.to_vec();
        plus[i] += 1e-6;
        minus[i] -= 1e-6;
        let numerical = (field.energy(&plus) - field.energy(&minus)) / 2e-6;
        close(grad[i], numerical, 2e-5);
    }
    for axis in 0..3 {
        close(grad.iter().skip(axis).step_by(3).sum(), 0.0, 1e-8);
    }
}

fn max_gradient_error(field: &Etk3dField, pos: &[f64], corrected: bool) -> f64 {
    let mut grad = vec![0.0; pos.len()];
    if corrected {
        field.grad_corrected(pos, &mut grad);
    } else {
        field.grad(pos, &mut grad);
    }
    grad.iter()
        .enumerate()
        .map(|(i, actual)| {
            let mut plus = pos.to_vec();
            let mut minus = pos.to_vec();
            plus[i] += 1e-6;
            minus[i] -= 1e-6;
            let numerical = (field.energy(&plus) - field.energy(&minus)) / 2e-6;
            (actual - numerical).abs()
        })
        .fold(0.0, f64::max)
}

#[test]
fn gradient_orders_agree_numerically_without_high_order_terms() {
    let field = Etk3dField {
        contribs: vec![Contrib::Torsions(vec![Torsion {
            idx: [0, 1, 2, 3],
            fc: [1.0, 2.0, 3.0, 4.0, 0.0, 0.0],
            signs: [1; 6],
        }])],
    };
    for z in [0.186, 1.2, 2.821] {
        let pos = [0.2, 1.1, -0.4, 0.0, 0.0, 0.0, 1.0, 0.1, 0.2, 1.5, -0.7, z];
        let mut compatible = vec![0.0; pos.len()];
        let mut corrected = vec![0.0; pos.len()];
        field.grad(&pos, &mut compatible);
        field.grad_corrected(&pos, &mut corrected);
        for (a, b) in compatible.iter().zip(&corrected) {
            close(*a, *b, 1e-12);
        }
        assert!(max_gradient_error(&field, &pos, false) < 2e-5);
        assert!(max_gradient_error(&field, &pos, true) < 2e-5);
    }
}

#[test]
fn corrected_sixfold_torsion_gradient_matches_energy() {
    let field = Etk3dField {
        contribs: vec![Contrib::Torsions(vec![Torsion {
            idx: [0, 1, 2, 3],
            fc: [0.0, 0.0, 0.0, 0.0, 0.0, 1.0],
            signs: [1; 6],
        }])],
    };
    let pos = [0.2, 1.1, -0.4, 0.0, 0.0, 0.0, 1.0, 0.1, 0.2, 1.5, -0.7, 1.2];

    assert!(max_gradient_error(&field, &pos, true) < 2e-5);
    // RDKit fixed issue #8715 in 2026.09.2; the compatibility lane now
    // follows that fix.
    assert!(max_gradient_error(&field, &pos, false) < 2e-5);
}

#[test]
fn interval_angle_restraints_have_expected_energy_and_gradient() {
    let field = Etk3dField {
        contribs: vec![Contrib::Angles(vec![AngleC {
            idx: [0, 1, 2],
            min_angle: 60.0,
            max_angle: 120.0,
            fc: 2.0,
        }])],
    };
    for (degrees, expected) in [
        (30.0_f64, 1800.0),
        (60.0, 0.0),
        (90.0, 0.0),
        (120.0, 0.0),
        (150.0, 1800.0),
    ] {
        let theta = degrees.to_radians();
        let pos = [1.0, 0.0, 0.0, 0.0, 0.0, 0.0, theta.cos(), theta.sin(), 0.0];
        close(field.energy(&pos), expected, 1e-10);
        if degrees != 60.0 && degrees != 120.0 {
            check_gradient(&field, &pos);
        } else {
            // Central differences cross the piecewise restraint boundary.
            let mut grad = [0.0; 9];
            field.grad(&pos, &mut grad);
            assert!(grad.iter().all(|v| v.abs() < 1e-8));
        }
        let translated: Vec<_> = pos
            .as_chunks::<3>()
            .0
            .iter()
            .flat_map(|p| [p[0] + 3.0, p[1] - 2.0, p[2] + 4.0])
            .collect();
        close(field.energy(&translated), expected, 1e-10);
        let rotated: Vec<_> = pos
            .as_chunks::<3>()
            .0
            .iter()
            .flat_map(|p| [-p[1], p[0], p[2]])
            .collect();
        close(field.energy(&rotated), expected, 1e-10);
    }
    // Coincident/collinear coordinates must remain finite at the guarded denominator.
    for pos in [[0.0; 9], [1.0, 0.0, 0.0, 0.0, 0.0, 0.0, -1.0, 0.0, 0.0]] {
        assert!(field.energy(&pos).is_finite());
        let mut grad = [0.0; 9];
        field.grad(&pos, &mut grad);
        assert!(grad.iter().all(|v| v.is_finite()));
    }
}

#[test]
fn distance_interval_is_symmetric_and_its_gradient_matches_energy() {
    for (i, j) in [(0, 1), (1, 0)] {
        let field = Etk3dField {
            contribs: vec![Contrib::Distances(vec![DistC {
                i,
                j,
                min_len: 1.0,
                max_len: 2.0,
                fc: 4.0,
            }])],
        };
        for (distance, expected) in [(0.5, 0.5), (1.5, 0.0), (3.0, 2.0)] {
            let pos = [0.0, 0.0, 0.0, distance, 0.0, 0.0];
            close(field.energy(&pos), expected, 1e-12);
            check_gradient(&field, &pos);
        }
        let mut coincident = [0.0; 6];
        field.grad(&[0.0; 6], &mut coincident);
        assert_eq!(coincident, [0.0; 6]);
    }
}

#[test]
fn empty_force_field_is_already_minimized() {
    let field = Etk3dField { contribs: vec![] };
    let mut pos = [1.0, 2.0, 3.0];
    assert_eq!(field.energy(&pos), 0.0);
    assert_eq!(field.minimize(&mut pos, 100, 1e-4), 0);
    assert_eq!(pos, [1.0, 2.0, 3.0]);
    let mut grad = [0.0; 3];
    field.grad(&pos, &mut grad);
    assert_eq!(grad, [0.0; 3]);
}

#[test]
fn public_torsion_entrypoint_and_linear_improper_restraint_are_exercised() {
    let molecule = chematic_smiles::parse("C1CCC1").unwrap();
    let view = chematic_smiles::rdkit_mol_view(&molecule).unwrap();
    let details = get_experimental_torsions(&view, true, true, true, true, 2);
    assert_eq!(
        details.exp_torsion_atoms.len(),
        details.exp_torsion_angles.len()
    );

    let linear = CrystalFfDetails {
        bonds_angles: BondsAndAngles {
            bonds: vec![],
            angles: vec![[0, 1, 2, 1]],
        },
        ..Default::default()
    };
    let field = construct_3d_improper_force_field(3, &linear);
    assert!(matches!(
        field.contribs.as_slice(),
        [Contrib::Angles(angles)] if angles.len() == 1
    ));
    assert_eq!(
        field.energy(&[1.0, 0.0, 0.0, 0.0, 0.0, 0.0, -1.0, 0.0, 0.0]),
        0.0
    );
}

#[test]
fn checked_torsion_helper_rejects_unavailable_versions() {
    let molecule = chematic_smiles::parse("CCCCO").unwrap();
    let view = chematic_smiles::rdkit_mol_view(&molecule).unwrap();
    for version in [0, 3, 4, u32::MAX] {
        let result = try_get_experimental_torsions(&view, true, false, false, true, version);
        assert!(matches!(result, Err(UnsupportedTorsionVersion(v)) if v == version));
    }
    for version in [1, 2] {
        let checked =
            try_get_experimental_torsions(&view, true, false, false, true, version).unwrap();
        let legacy = get_experimental_torsions(&view, true, false, false, true, version);
        assert_eq!(checked.exp_torsion_atoms, legacy.exp_torsion_atoms);
        assert_eq!(checked.exp_torsion_angles, legacy.exp_torsion_angles);
    }
}

#[test]
fn complete_force_field_builder_covers_every_contribution_family() {
    let mut bounds = BoundsMatrix::new(4);
    for i in 0..4 {
        for j in i + 1..4 {
            bounds.set_lower(i, j, 0.8);
            bounds.set_upper(i, j, 3.0);
        }
    }
    let details = CrystalFfDetails {
        exp_torsion_atoms: vec![[0, 1, 2, 3]],
        exp_torsion_angles: vec![([1; 6], [1.0; 6])],
        improper_atoms: vec![[0, 1, 2, 3, 6, 0]],
        bonds_angles: BondsAndAngles {
            bonds: vec![(0, 1)],
            angles: vec![[0, 1, 2, 1], [0, 1, 3, 0], [1, 2, 3, 0]],
        },
        bounds_mat_force_scaling: 2.0,
    };
    let positions = [
        0.0, 0.0, 0.0, // atom 0
        1.0, 0.0, 0.0, // atom 1
        1.0, 1.0, 0.0, // atom 2
        1.0, 1.0, 1.0, // atom 3
    ];
    let field = construct_3d_force_field(&bounds, &positions, &details, &[], true);

    assert!(field.energy(&positions).is_finite());
    assert!(
        field
            .contribs
            .iter()
            .any(|entry| matches!(entry, Contrib::Torsions(_)))
    );
    assert!(
        field
            .contribs
            .iter()
            .any(|entry| matches!(entry, Contrib::Inversions(_)))
    );
    assert!(
        field
            .contribs
            .iter()
            .any(|entry| matches!(entry, Contrib::Angles(_)))
    );
    assert!(
        field
            .contribs
            .iter()
            .any(|entry| matches!(entry, Contrib::Distances(_)))
    );
}

#[test]
fn gaussian_torsion_endpoints_are_excluded_from_long_range_distance_terms() {
    let mut bounds = BoundsMatrix::new(4);
    for i in 0..4 {
        for j in i + 1..4 {
            bounds.set_lower(i, j, 1.0);
            bounds.set_upper(i, j, 2.0);
        }
    }
    let details = CrystalFfDetails {
        bounds_mat_force_scaling: 1.0,
        ..Default::default()
    };
    let positions = [0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 2.0, 0.0, 0.0, 4.0, 0.0, 0.0];
    let regular = construct_3d_force_field_with_exclusions(
        &bounds,
        &positions,
        &details,
        &[],
        false,
        &[],
        &[],
    );
    let excluded = construct_3d_force_field_with_exclusions(
        &bounds,
        &positions,
        &details,
        &[],
        false,
        &[[0, 1, 2, 3]],
        &[],
    );
    close(
        regular.energy(&positions) - excluded.energy(&positions),
        20.0,
        1e-12,
    );
    // An explicit internal constraint remains active even when a Gaussian
    // torsion normally excludes the same terminal pair from distance terms.
    let constrained = construct_3d_force_field_with_exclusions(
        &bounds,
        &positions,
        &details,
        &[],
        false,
        &[[0, 1, 2, 3]],
        &[(0, 3)],
    );
    assert!(constrained.energy(&positions) > regular.energy(&positions));
}

#[test]
fn gaussian_minimization_rejects_undefined_initial_torsion() {
    use crate::rdkit_embed::gaussian_torsion::GaussianPeak;
    use crate::rdkit_embed::gaussian_torsion_field::{GaussianTorsionField, GaussianTorsionTerm};
    let mut bounds = BoundsMatrix::new(4);
    for i in 0..4 {
        for j in i + 1..4 {
            bounds.set_lower(i, j, 1.0);
            bounds.set_upper(i, j, 3.0);
        }
    }
    let details = CrystalFfDetails {
        bounds_mat_force_scaling: 1.0,
        ..Default::default()
    };
    let field = GaussianTorsionField::new(
        4,
        vec![GaussianTorsionTerm {
            atoms: [0, 1, 2, 3],
            peaks: vec![GaussianPeak {
                height: 1.0,
                position: 0.0,
                width: 1.0,
            }],
            scale: 1.0,
        }],
    )
    .unwrap();
    let mut positions = [0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 2.0, 0.0, 0.0, 3.0, 0.0, 0.0];
    let original = positions;
    assert_eq!(
        minimize_gaussian_etdg(
            &mut positions,
            &bounds,
            &details,
            &[[0, 1, 2, 3]],
            &[],
            &field,
            1e-3,
            false,
            false
        ),
        None
    );
    assert_eq!(positions, original);
}

#[test]
fn plain_etdg_preserves_torsions_without_basic_planarity_or_linear_angle() {
    let mut bounds = BoundsMatrix::new(4);
    for i in 0..4 {
        for j in i + 1..4 {
            bounds.set_lower(i, j, 0.8);
            bounds.set_upper(i, j, 3.0);
        }
    }
    let details = CrystalFfDetails {
        exp_torsion_atoms: vec![[0, 1, 2, 3]],
        exp_torsion_angles: vec![([1; 6], [1.0; 6])],
        improper_atoms: vec![[0, 1, 2, 3, 6, 0]],
        bonds_angles: BondsAndAngles {
            bonds: vec![(0, 1)],
            angles: vec![[0, 1, 2, 1]],
        },
        bounds_mat_force_scaling: 1.0,
    };
    let positions = [0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 1.0, 1.0, 0.0, 1.0, 1.0, 1.0];
    let field = construct_3d_force_field(&bounds, &positions, &details, &[], false);
    assert!(
        field
            .contribs
            .iter()
            .any(|c| matches!(c, Contrib::Torsions(_)))
    );
    assert!(
        !field
            .contribs
            .iter()
            .any(|c| matches!(c, Contrib::Inversions(_) | Contrib::Angles(_)))
    );
    let distances: Vec<_> = field
        .contribs
        .iter()
        .filter_map(|c| match c {
            Contrib::Distances(terms) => Some(terms.as_slice()),
            _ => None,
        })
        .flatten()
        .collect();
    assert!(distances.iter().any(|d| d.i == 0
        && d.j == 2
        && (d.min_len - (2.0_f64.sqrt() - KNOWN_DIST_TOL)).abs() < 1e-12));
    assert!(field.energy(&positions).is_finite());
}

#[test]
fn inversion_normal_and_degenerate_geometry_contracts() {
    let field = Etk3dField {
        contribs: vec![Contrib::Inversions(vec![Inversion {
            idx: [0, 1, 2, 3],
            c0: 1.0,
            c1: -1.0,
            c2: 0.0,
            force_constant: 6.0,
        }])],
    };
    let planar = [1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 1.0, 0.0, -1.0, -1.0, 0.0];
    close(field.energy(&planar), 0.0, 1e-12);
    check_gradient(&field, &planar);
    let nonplanar = [1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 1.0, 0.0, -1.0, -1.0, 0.5];
    check_gradient(&field, &nonplanar);
    let orthogonal = [1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0];
    close(field.energy(&orthogonal), 6.0, 1e-12);
    for pos in [
        [0.0; 12],
        [0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0],
    ] {
        assert!(field.energy(&pos).is_finite());
        let mut grad = [0.0; 12];
        field.grad(&pos, &mut grad);
        assert!(grad.iter().all(|v| v.is_finite()));
    }
}

#[test]
fn degenerate_torsion_does_not_hide_following_valid_term() {
    let first = Torsion {
        idx: [0, 1, 2, 3],
        fc: [2.0, 0.0, 0.0, 0.0, 0.0, 0.0],
        signs: [1; 6],
    };
    let second = Torsion {
        idx: [4, 5, 6, 7],
        fc: [2.0, 0.0, 0.0, 0.0, 0.0, 0.0],
        signs: [1; 6],
    };
    let pos = [
        0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 2.0, 0.0, 0.0, 3.0, 0.0, 0.0, 0.2, 1.1, -0.4, 0.0, 0.0, 0.0,
        1.0, 0.1, 0.2, 1.5, -0.7, 1.2,
    ];
    let mut expected = vec![0.0; pos.len()];
    torsion_gradients(&[second], &pos, &mut expected);
    let second = Torsion {
        idx: [4, 5, 6, 7],
        fc: [2.0, 0.0, 0.0, 0.0, 0.0, 0.0],
        signs: [1; 6],
    };
    let mut actual = vec![0.0; pos.len()];
    torsion_gradients(&[first, second], &pos, &mut actual);
    assert_eq!(actual, expected);
    assert!(actual.iter().any(|value| *value != 0.0));
}

#[test]
fn degenerate_inversion_does_not_hide_following_valid_term() {
    let first = Inversion {
        idx: [0, 1, 2, 3],
        c0: 1.0,
        c1: -1.0,
        c2: 0.0,
        force_constant: 6.0,
    };
    let second = Inversion {
        idx: [4, 5, 6, 7],
        c0: 1.0,
        c1: -1.0,
        c2: 0.0,
        force_constant: 6.0,
    };
    let pos = [
        0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 0.0, 0.0,
        0.0, 1.0, 0.0, -1.0, -1.0, 0.5,
    ];
    let mut expected = vec![0.0; pos.len()];
    inversion_gradients(&[second], &pos, &mut expected, false);
    let second = Inversion {
        idx: [4, 5, 6, 7],
        c0: 1.0,
        c1: -1.0,
        c2: 0.0,
        force_constant: 6.0,
    };
    let mut actual = vec![0.0; pos.len()];
    inversion_gradients(&[first, second], &pos, &mut actual, false);
    assert_eq!(actual, expected);
    assert!(actual.iter().any(|value| *value != 0.0));
}

#[test]
fn all_in_one_gaussian_weights_differ_from_sequential_by_term_kind() {
    for (smiles, experimental, basic, ratio) in [
        ("CCCCO", true, false, 0.05),
        ("c1ccccc1", false, true, 0.0075),
    ] {
        let mol = chematic_chem::add_hydrogens(&chematic_smiles::parse(smiles).unwrap());
        let view = chematic_smiles::rdkit_mol_view(&mol).unwrap();
        let (seq, seq_atoms) =
            prepare_gaussian_v4_terms(&view, &[], experimental, basic, false, true).unwrap();
        let (aio, aio_atoms) =
            prepare_gaussian_v4_aio_terms(&view, &[], experimental, basic, false, true).unwrap();
        assert!(!seq_atoms.is_empty(), "{smiles}");
        assert_eq!(seq_atoms, aio_atoms);
        let coords = crate::rdkit_embed::rdkit_embed_initial_molecule(
            &mol,
            &crate::rdkit_embed::RdkitEmbedOptions::default(),
        )
        .unwrap();
        let a = aio.evaluate(&coords).unwrap();
        let b = seq.evaluate(&coords).unwrap();
        assert!((a.energy - ratio * b.energy).abs() < 1e-8, "{smiles}");
        for (x, y) in a.gradient.iter().flatten().zip(b.gradient.iter().flatten()) {
            assert!((x - ratio * y).abs() < 1e-8, "{smiles}");
        }
    }
}

#[test]
fn all_in_one_forced_amide_weight_matches_five_percent() {
    let mol = chematic_chem::add_hydrogens(&chematic_smiles::parse("CC(=O)NC").unwrap());
    let view = chematic_smiles::rdkit_mol_view(&mol).unwrap();
    let forced = ForcedTorsion {
        atoms: [0, 1, 3, 4],
        cis: false,
    };
    let (seq, a) = prepare_gaussian_v4_terms(&view, &[forced], false, true, false, false).unwrap();
    let (aio, b) =
        prepare_gaussian_v4_aio_terms(&view, &[forced], false, true, false, false).unwrap();
    assert_eq!(a, b);
    let coords = crate::rdkit_embed::rdkit_embed_initial_molecule(
        &mol,
        &crate::rdkit_embed::RdkitEmbedOptions::default(),
    )
    .unwrap();
    let x = seq.evaluate(&coords).unwrap();
    let y = aio.evaluate(&coords).unwrap();
    assert!((y.energy - 0.05 * x.energy).abs() < 1e-8);
    for (a, b) in y.gradient.iter().flatten().zip(x.gradient.iter().flatten()) {
        assert!((a - 0.05 * b).abs() < 1e-8);
    }
}

#[test]
fn electrostatic_gradient_matches_energy_and_handles_coincident_atoms() {
    let field = Etk3dField {
        contribs: vec![Contrib::Electrostatics(vec![EleC {
            i: 0,
            j: 1,
            charge_term: -0.4,
        }])],
    };
    let positions = [0.2, -0.3, 0.7, 1.1, 0.4, -0.2];
    let mut gradient = [0.0; 6];
    field.grad(&positions, &mut gradient);
    let h = 1e-5;
    for i in 0..positions.len() {
        let mut plus = positions;
        let mut minus = positions;
        plus[i] += h;
        minus[i] -= h;
        let expected = (field.energy(&plus) - field.energy(&minus)) / (2.0 * h);
        assert!((gradient[i] - expected).abs() < 1e-7, "component {i}");
        assert!((gradient[i] + gradient[(i + 3) % 6]).abs() < 1e-12);
    }
    let mut gradient = [0.0; 6];
    field.grad(&[0.0; 6], &mut gradient);
    assert_eq!(gradient, [0.02, 0.02, 0.02, -0.02, -0.02, -0.02]);
}

#[test]
fn gaussian_minimization_reduces_valid_torsion_energy() {
    use crate::rdkit_embed::gaussian_torsion::GaussianPeak;
    use crate::rdkit_embed::gaussian_torsion_field::{GaussianTorsionField, GaussianTorsionTerm};
    let mut bounds = BoundsMatrix::new(4);
    for i in 0..4 {
        for j in i + 1..4 {
            bounds.set_lower(i, j, 0.1);
            bounds.set_upper(i, j, 10.0);
        }
    }
    let details = CrystalFfDetails {
        bounds_mat_force_scaling: 1.0,
        ..Default::default()
    };
    let field = GaussianTorsionField::new(
        4,
        vec![GaussianTorsionTerm {
            atoms: [0, 1, 2, 3],
            peaks: vec![GaussianPeak {
                height: 1.0,
                position: 0.0,
                width: 1.0,
            }],
            scale: 1.0,
        }],
    )
    .unwrap();
    let start = [0.0, 1.0, 0.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 1.0, 0.5, 0.8];
    let energy = |positions: &[f64; 12]| {
        let coordinates: [[f64; 3]; 4] =
            std::array::from_fn(|i| [positions[3 * i], positions[3 * i + 1], positions[3 * i + 2]]);
        field.evaluate(&coordinates).unwrap().energy
    };
    for corrected in [false, true] {
        let mut positions = start;
        assert_eq!(
            minimize_gaussian_etdg(
                &mut positions,
                &bounds,
                &details,
                &[[0, 1, 2, 3]],
                &[],
                &field,
                1e-3,
                false,
                corrected
            ),
            Some(true)
        );
        assert!(energy(&positions) <= energy(&start) + 1e-9);
        assert!(positions.iter().all(|v| v.is_finite()));
    }
}
