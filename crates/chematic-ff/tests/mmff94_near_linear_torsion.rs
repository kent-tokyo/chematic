use chematic_ff::rdkit_mmff::{MmffVariant, RdkitMmffField};

#[test]
fn torsion_gradient_tracks_energy_at_near_linear_angles() {
    let mol = chematic_smiles::parse("CCCC").unwrap();
    let coords = [
        [0.0, 0.0, 0.0],
        [1.5, 0.0, 0.0],
        [3.0, 0.000002, 0.0],
        [4.0, 0.4, 0.8],
    ];
    let field = RdkitMmffField::with_terms(
        &mol,
        &coords,
        MmffVariant::Mmff94,
        100.0,
        true,
        [false, false, false, false, true, false, false],
    )
    .unwrap();
    let mut position = coords.as_flattened().to_vec();
    let mut grad = vec![0.0; position.len()];
    field.gradient_with_consistent_torsions(&position, &mut grad);
    for axis in 0..position.len() {
        let step = 1e-10;
        position[axis] += step;
        let plus = field.energy(&position);
        position[axis] -= 2.0 * step;
        let minus = field.energy(&position);
        position[axis] += step;
        let numeric = (plus - minus) / (2.0 * step);
        assert!(grad[axis].is_finite() && numeric.is_finite());
        assert!(
            (grad[axis] - numeric).abs() <= 0.01 * (1.0 + numeric.abs()),
            "axis {axis}: analytic {} numeric {numeric}",
            grad[axis]
        );
    }
}

#[test]
fn exactly_linear_torsion_has_zero_gradient_inside_energy_cutoff() {
    let mol = chematic_smiles::parse("CCCC").unwrap();
    let coords = [
        [0.0, 0.0, 0.0],
        [1.5, 0.0, 0.0],
        [3.0, 0.0, 0.0],
        [4.0, 0.4, 0.8],
    ];
    let field = RdkitMmffField::with_terms(
        &mol,
        &coords,
        MmffVariant::Mmff94,
        100.0,
        true,
        [false, false, false, false, true, false, false],
    )
    .unwrap();
    let mut grad = vec![0.0; coords.len() * 3];
    field.gradient_with_consistent_torsions(coords.as_flattened(), &mut grad);
    assert!(grad.iter().all(|value| *value == 0.0));
}

#[test]
fn consistent_and_compatible_torsions_agree_away_from_degeneracy() {
    let mol = chematic_smiles::parse("CCCC").unwrap();
    let coords = [
        [0.0, 0.0, 0.0],
        [1.5, 0.0, 0.0],
        [2.5, 1.0, 0.0],
        [3.0, 1.5, 1.2],
    ];
    let field = RdkitMmffField::with_terms(
        &mol,
        &coords,
        MmffVariant::Mmff94,
        100.0,
        true,
        [false, false, false, false, true, false, false],
    )
    .unwrap();
    let mut compatible = vec![0.0; coords.len() * 3];
    let mut consistent = compatible.clone();
    field.gradient(coords.as_flattened(), &mut compatible);
    field.gradient_with_consistent_torsions(coords.as_flattened(), &mut consistent);
    for (a, b) in compatible.iter().zip(consistent) {
        assert!((a - b).abs() < 1e-10);
    }
}

#[test]
fn near_linear_amine_plane_terms_match_finite_differences() {
    let fixture: serde_json::Value =
        serde_json::from_str(include_str!("mmff94_near_linear_amine.json")).unwrap();
    let smiles = fixture["smiles"].as_str().unwrap();
    let coords: Vec<[f64; 3]> = serde_json::from_value(fixture["coords"].clone()).unwrap();
    let mol = chematic_chem::add_hydrogens(&chematic_smiles::parse(smiles).unwrap());
    assert_eq!(coords.len(), mol.atom_count());
    for (terms, step) in [
        ([false, false, false, false, true, false, false], 1e-10),
        ([false, false, false, true, false, false, false], 1e-8),
    ] {
        let field =
            RdkitMmffField::with_terms(&mol, &coords, MmffVariant::Mmff94, 100.0, true, terms)
                .unwrap();
        let mut flat = coords.as_flattened().to_vec();
        let mut gradient = vec![0.0; flat.len()];
        field.gradient_with_consistent_planes(&flat, &mut gradient);
        for axis in 0..flat.len() {
            flat[axis] += step;
            let plus = field.energy(&flat);
            flat[axis] -= 2.0 * step;
            let minus = field.energy(&flat);
            flat[axis] += step;
            let numeric = (plus - minus) / (2.0 * step);
            assert!(gradient[axis].is_finite() && numeric.is_finite());
            assert!(
                (gradient[axis] - numeric).abs() <= 0.02 * (1.0 + numeric.abs()),
                "axis {axis}: analytic {} numeric {numeric}",
                gradient[axis]
            );
        }
    }
}

#[test]
fn ordinary_out_of_plane_gradient_matches_energy_and_compatible_gradient() {
    let mol = chematic_chem::add_hydrogens(&chematic_smiles::parse("c1ccccc1").unwrap());
    let mut coords = Vec::new();
    for radius in [1.4, 2.4] {
        for i in 0..6 {
            let angle = i as f64 * std::f64::consts::PI / 3.0;
            coords.push([
                radius * angle.cos(),
                radius * angle.sin(),
                0.05 * (2.0 * angle).sin(),
            ]);
        }
    }
    let field = RdkitMmffField::with_terms(
        &mol,
        &coords,
        MmffVariant::Mmff94,
        100.0,
        true,
        [false, false, false, true, false, false, false],
    )
    .unwrap();
    let mut flat = coords.as_flattened().to_vec();
    let mut gradient = vec![0.0; flat.len()];
    let mut compatible = gradient.clone();
    field.gradient_with_consistent_planes(&flat, &mut gradient);
    field.gradient(&flat, &mut compatible);
    for axis in 0..flat.len() {
        let step = 1e-6;
        flat[axis] += step;
        let plus = field.energy(&flat);
        flat[axis] -= 2.0 * step;
        let minus = field.energy(&flat);
        flat[axis] += step;
        let numeric = (plus - minus) / (2.0 * step);
        assert!((gradient[axis] - numeric).abs() < 1e-5 * (1.0 + numeric.abs()));
        assert!((gradient[axis] - compatible[axis]).abs() < 1e-10);
    }
}

#[test]
fn consistent_plane_optimizer_returns_energy_at_its_coordinates() {
    let fixture: serde_json::Value =
        serde_json::from_str(include_str!("mmff94_near_linear_amine.json")).unwrap();
    let smiles = fixture["smiles"].as_str().unwrap();
    let coords: Vec<[f64; 3]> = serde_json::from_value(fixture["coords"].clone()).unwrap();
    let mol = chematic_chem::add_hydrogens(&chematic_smiles::parse(smiles).unwrap());
    let field =
        RdkitMmffField::with_terms(&mol, &coords, MmffVariant::Mmff94, 100.0, true, [true; 7])
            .unwrap();
    let mut position = coords.as_flattened().to_vec();
    let initial = field.energy(&position);
    let mut limited = position.clone();
    let bounded = field.optimize_with_consistent_planes(&mut limited, 1);
    assert_eq!(bounded.status, 1);
    assert!(bounded.iterations <= 1);
    assert_eq!(bounded.energy, field.energy(&limited));
    for budget in 2..=8 {
        let mut candidate = coords.as_flattened().to_vec();
        let partial = field.optimize_with_consistent_planes(&mut candidate, budget);
        assert!(partial.iterations <= budget);
        assert!(partial.energy <= initial, "budget {budget}: {partial:?}");
        assert_eq!(partial.energy, field.energy(&candidate));
    }
    let result = field.optimize_with_consistent_planes(&mut position, 500);
    assert!(position.iter().all(|v| v.is_finite()));
    assert!(result.energy.is_finite());
    assert_eq!(result.energy, field.energy(&position));
    assert!(result.energy < initial, "{result:?}, initial {initial}");
    assert_eq!(result.status, 0, "{result:?}");
    assert!(result.iterations <= 500);
    assert!(result.final_gradient_test.unwrap() < 1e-4);
}

#[test]
fn consistent_plane_optimizer_improves_ordinary_geometry() {
    let mol = chematic_smiles::parse("CCCC").unwrap();
    let coords = [
        [0.0, 0.0, 0.0],
        [1.5, 0.0, 0.0],
        [2.5, 1.0, 0.0],
        [3.0, 1.5, 1.2],
    ];
    let mut field = RdkitMmffField::with_terms(
        &mol,
        &coords,
        MmffVariant::Mmff94,
        100.0,
        true,
        [false, false, false, false, true, false, false],
    )
    .unwrap();
    field.restraints_mut().add_fixed_point(0).unwrap();
    let mut position = coords.as_flattened().to_vec();
    let mut unchanged = position.clone();
    let initial = field.energy(&position);
    let zero = field.optimize_with_consistent_planes(&mut unchanged, 0);
    assert_eq!(zero.status, 1);
    assert_eq!(zero.energy, initial);
    assert_eq!(unchanged, position);
    let result = field.optimize_with_consistent_planes(&mut position, 500);
    assert_eq!(result.energy, field.energy(&position));
    assert!(result.energy < initial, "{result:?}, initial {initial}");
    assert_eq!(&position[..3], &coords[0]);
    assert_eq!(result.status, 0, "{result:?}");
}

#[test]
fn consistent_plane_optimizer_rejects_invalid_coordinates_even_without_iterations() {
    let mol = chematic_chem::add_hydrogens(&chematic_smiles::parse("CCCC").unwrap());
    let positions = vec![[0.0, 0.0, 0.0]; mol.atom_count()];
    let field = RdkitMmffField::with_terms(
        &mol,
        &positions,
        MmffVariant::Mmff94,
        100.0,
        true,
        [true; 7],
    )
    .unwrap();
    for budget in [0, 1, 10] {
        let mut coincident = positions.as_flattened().to_vec();
        assert!(
            field
                .optimize_with_consistent_planes(&mut coincident, budget)
                .status
                < 0
        );
    }
    let mut short = vec![0.0; 3];
    assert!(field.optimize_with_consistent_planes(&mut short, 1).status < 0);
    let mut nonfinite = positions.as_flattened().to_vec();
    nonfinite[0] = f64::NAN;
    assert!(
        field
            .optimize_with_consistent_planes(&mut nonfinite, 0)
            .status
            < 0
    );
}

#[test]
fn consistent_plane_stall_recovery_preserves_fixed_atoms() {
    let fixture: serde_json::Value =
        serde_json::from_str(include_str!("mmff94_near_linear_amine.json")).unwrap();
    let smiles = fixture["smiles"].as_str().unwrap();
    let coords: Vec<[f64; 3]> = serde_json::from_value(fixture["coords"].clone()).unwrap();
    let mol = chematic_chem::add_hydrogens(&chematic_smiles::parse(smiles).unwrap());
    let mut field =
        RdkitMmffField::with_terms(&mol, &coords, MmffVariant::Mmff94, 100.0, true, [true; 7])
            .unwrap();
    field.restraints_mut().add_fixed_point(0).unwrap();
    let mut positions = coords.as_flattened().to_vec();
    let initial = field.energy(&positions);
    let result = field.optimize_with_consistent_planes(&mut positions, 500);
    assert_eq!(result.status, 0, "{result:?}");
    assert!(result.energy < initial);
    assert_eq!(&positions[..3], &coords[0]);
    assert_eq!(result.energy, field.energy(&positions));
}

#[test]
fn consistent_plane_optimizer_accepts_a_field_without_terms() {
    let mol = chematic_chem::add_hydrogens(&chematic_smiles::parse("CCO").unwrap());
    let positions: Vec<[f64; 3]> = (0..mol.atom_count())
        .map(|i| [i as f64 * 1.1, (i % 2) as f64 * 0.7, 0.0])
        .collect();
    let field = RdkitMmffField::with_terms(
        &mol,
        &positions,
        MmffVariant::Mmff94,
        100.0,
        true,
        [false; 7],
    )
    .unwrap();
    let mut flat = positions.as_flattened().to_vec();
    let result = field.optimize_with_consistent_planes(&mut flat, 10);
    assert_eq!(result.status, 0);
    assert_eq!(result.energy, 0.0);
    assert_eq!(result.iterations, 0);
    assert_eq!(result.final_gradient_test, Some(0.0));
    assert_eq!(flat, positions.as_flattened());
}
