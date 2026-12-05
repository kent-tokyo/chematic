use super::*;

#[test]
fn improper_aggregate_matches_pinned_wheel_in_three_and_four_dimensions() {
    let rows: serde_json::Value =
        serde_json::from_str(include_str!("rdkit_wheel_fixture.json")).unwrap();
    for row in rows.as_array().unwrap() {
        let dim = row["dimension"].as_u64().unwrap() as usize;
        let positions: Vec<f64> = row["points"]
            .as_array()
            .unwrap()
            .iter()
            .map(|v| v.as_f64().unwrap())
            .collect();
        let impropers: Vec<[usize; 4]> = row["impropers"]
            .as_array()
            .unwrap()
            .iter()
            .map(|v| {
                v.as_array()
                    .unwrap()
                    .iter()
                    .map(|x| x.as_u64().unwrap() as usize)
                    .collect::<Vec<_>>()
                    .try_into()
                    .unwrap()
            })
            .collect();
        let field =
            PlanarityField::from_impropers(4, &impropers, row["force_constant"].as_f64().unwrap())
                .unwrap();
        let actual = field.evaluate(&positions, dim).unwrap();
        let energy = row["energy"].as_f64().unwrap();
        assert!((actual.energy - energy).abs() < 1e-9);
        for (value, expected) in actual
            .gradient
            .iter()
            .zip(row["gradient"].as_array().unwrap())
        {
            assert!((value - expected.as_f64().unwrap()).abs() < 1e-9);
        }
        if dim == 4 {
            for i in 0..4 {
                assert_eq!(actual.gradient[i * dim + 3], 0.0);
            }
        }
    }
}

#[test]
fn field_gradient_is_additive_and_matches_numerical_difference() {
    let coords = [
        0.3, -0.1, 0.6, 1.2, 0.8, -0.2, -0.5, 1.1, 0.3, 0.7, -1.3, 1.2,
    ];
    let field = PlanarityField::from_impropers(4, &[[0, 1, 2, 3], [1, 0, 3, 2]], 0.002).unwrap();
    let value = field.evaluate(&coords, 3).unwrap();
    let details = super::super::etk::CrystalFfDetails {
        improper_atoms: vec![[0, 1, 2, 3, 6, 1], [1, 0, 3, 2, 8, 0]],
        ..Default::default()
    };
    let from_details = PlanarityField::from_crystal_details(4, &details, 0.002).unwrap();
    assert_eq!(from_details.evaluate(&coords, 3).unwrap(), value);
    for k in 0..coords.len() {
        let mut plus = coords;
        let mut minus = coords;
        plus[k] += 1e-6;
        minus[k] -= 1e-6;
        let numeric = (field.evaluate(&plus, 3).unwrap().energy
            - field.evaluate(&minus, 3).unwrap().energy)
            / 2e-6;
        assert!((value.gradient[k] - numeric).abs() < 1e-6, "index {k}");
    }
    for k in 0..3 {
        assert!((0..4).map(|i| value.gradient[3 * i + k]).sum::<f64>().abs() < 1e-10);
    }
}

#[test]
fn invalid_terms_and_inputs_are_typed_errors() {
    let term = PlanarityTerm {
        atoms: [0, 1, 2, 3],
        force_constant: 1.0,
    };
    assert!(matches!(
        PlanarityField::new(3, vec![term]),
        Err(PlanarityFieldError::AtomOutOfRange { .. })
    ));
    assert!(matches!(
        PlanarityField::new(
            4,
            vec![PlanarityTerm {
                atoms: [0, 1, 1, 3],
                ..term
            }]
        ),
        Err(PlanarityFieldError::RepeatedAtom { .. })
    ));
    assert!(matches!(
        PlanarityField::new(
            4,
            vec![PlanarityTerm {
                force_constant: f64::NAN,
                ..term
            }]
        ),
        Err(PlanarityFieldError::InvalidForceConstant { .. })
    ));
    let field = PlanarityField::new(4, vec![term]).unwrap();
    assert!(matches!(
        field.evaluate(&[0.0; 12], 2),
        Err(PlanarityFieldError::InvalidDimension { .. })
    ));
    assert!(matches!(
        field.evaluate(&[0.0; 11], 3),
        Err(PlanarityFieldError::CoordinateCount { .. })
    ));
    let mut nan = [0.0; 12];
    nan[2] = f64::NAN;
    assert!(matches!(
        field.evaluate(&nan, 3),
        Err(PlanarityFieldError::NonFiniteCoordinate { index: 2 })
    ));
    let mut nan_fourth = [0.0; 16];
    nan_fourth[3] = f64::NAN;
    assert!(matches!(
        field.evaluate(&nan_fourth, 4),
        Err(PlanarityFieldError::NonFiniteCoordinate { index: 3 })
    ));
    assert!(matches!(
        field.evaluate(&[0.0; 12], 3),
        Err(PlanarityFieldError::InvalidGeometry { term: 0, .. })
    ));
    assert!(matches!(
        PlanarityField::from_impropers(4, &[], -1.0),
        Err(PlanarityFieldError::InvalidForceConstant { .. })
    ));
    let empty = PlanarityField::new(4, vec![]).unwrap();
    assert_eq!(
        empty.evaluate(&[0.0; 12], 3).unwrap(),
        PlanarityFieldValue {
            energy: 0.0,
            gradient: vec![0.0; 12]
        }
    );
    let oversized = PlanarityField::new(usize::MAX, vec![]).unwrap();
    assert!(matches!(
        oversized.evaluate(&[], 4),
        Err(PlanarityFieldError::CoordinateCountOverflow)
    ));
}
