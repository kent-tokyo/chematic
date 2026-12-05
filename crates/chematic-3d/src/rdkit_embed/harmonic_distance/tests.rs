use super::*;

#[test]
fn pinned_wheel_parity_and_corrected_four_dimensional_derivative() {
    let rows: serde_json::Value =
        serde_json::from_str(include_str!("rdkit_wheel_fixture.json")).unwrap();
    for row in rows.as_array().unwrap() {
        let dim = row["dim"].as_u64().unwrap() as usize;
        let coords: Vec<f64> = row["coords"]
            .as_array()
            .unwrap()
            .iter()
            .map(|v| v.as_f64().unwrap())
            .collect();
        let terms: Vec<_> = row["terms"]
            .as_array()
            .unwrap()
            .iter()
            .map(|v| {
                let a = v.as_array().unwrap();
                HarmonicDistanceTerm {
                    atoms: [
                        a[0].as_u64().unwrap() as usize,
                        a[1].as_u64().unwrap() as usize,
                    ],
                    lower: a[2].as_f64().unwrap(),
                    upper: a[3].as_f64().unwrap(),
                    force_constant: a[4].as_f64().unwrap(),
                }
            })
            .collect();
        let field = HarmonicDistanceField::new(coords.len() / dim, terms).unwrap();
        let compatible = field
            .evaluate(&coords, dim, HarmonicGradientMode::RdkitCompatible)
            .unwrap();
        let corrected = field
            .evaluate(&coords, dim, HarmonicGradientMode::AllDimensions)
            .unwrap();
        if dim == 3 {
            assert_eq!(compatible, corrected);
        }
        assert!((compatible.energy - row["energy"].as_f64().unwrap()).abs() < 1e-10);
        assert_eq!(compatible.energy, corrected.energy);
        for (i, &g) in compatible.gradient.iter().enumerate() {
            assert!(
                (g - row["gradient"][i].as_f64().unwrap()).abs() < 1e-10,
                "coordinate {i}"
            );
            let finite = row["finite_difference"][i].as_f64().unwrap();
            assert!(
                (corrected.gradient[i] - finite).abs() < 1e-6,
                "coordinate {i}"
            );
        }
    }
}

#[test]
fn fourth_only_separation_exposes_the_reference_gradient_gap() {
    let term = HarmonicDistanceTerm {
        atoms: [0, 1],
        lower: 0.0,
        upper: 1.0,
        force_constant: 10.0,
    };
    let field = HarmonicDistanceField::new(2, vec![term]).unwrap();
    let coords = [0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 2.0];
    let legacy = field
        .evaluate(&coords, 4, HarmonicGradientMode::RdkitCompatible)
        .unwrap();
    let corrected = field
        .evaluate(&coords, 4, HarmonicGradientMode::AllDimensions)
        .unwrap();
    assert_eq!(legacy.energy, 5.0);
    assert_eq!(legacy.gradient, vec![0.0; 8]);
    assert_eq!(corrected.gradient[3], -10.0);
    assert_eq!(corrected.gradient[7], 10.0);
}

#[test]
fn invalid_inputs_fail_closed_and_empty_field_is_zero() {
    let valid = HarmonicDistanceTerm {
        atoms: [0, 1],
        lower: 1.0,
        upper: 2.0,
        force_constant: 10.0,
    };
    assert!(matches!(
        HarmonicDistanceField::new(1, vec![valid]),
        Err(HarmonicDistanceError::AtomOutOfRange { .. })
    ));
    assert!(matches!(
        HarmonicDistanceField::new(
            2,
            vec![HarmonicDistanceTerm {
                atoms: [0, 0],
                ..valid
            }]
        ),
        Err(HarmonicDistanceError::RepeatedAtom { .. })
    ));
    for (lower, upper) in [(-1.0, 1.0), (2.0, 1.0), (0.0, f64::INFINITY)] {
        assert!(matches!(
            HarmonicDistanceField::new(
                2,
                vec![HarmonicDistanceTerm {
                    lower,
                    upper,
                    ..valid
                }]
            ),
            Err(HarmonicDistanceError::InvalidBounds { .. })
        ));
    }
    assert!(matches!(
        HarmonicDistanceField::new(
            2,
            vec![HarmonicDistanceTerm {
                force_constant: f64::NAN,
                ..valid
            }]
        ),
        Err(HarmonicDistanceError::InvalidForceConstant { .. })
    ));
    let field = HarmonicDistanceField::new(2, vec![valid]).unwrap();
    assert!(matches!(
        field.evaluate(&[0.0; 6], 2, HarmonicGradientMode::AllDimensions),
        Err(HarmonicDistanceError::InvalidDimension { .. })
    ));
    assert!(matches!(
        field.evaluate(&[0.0; 5], 3, HarmonicGradientMode::AllDimensions),
        Err(HarmonicDistanceError::CoordinateCount { .. })
    ));
    let mut nonfinite = [0.0; 8];
    nonfinite[3] = f64::NAN;
    assert!(matches!(
        field.evaluate(&nonfinite, 4, HarmonicGradientMode::AllDimensions),
        Err(HarmonicDistanceError::NonFiniteCoordinate { index: 3 })
    ));
    let oversized = HarmonicDistanceField::new(usize::MAX, vec![]).unwrap();
    assert!(matches!(
        oversized.evaluate(&[], 4, HarmonicGradientMode::AllDimensions),
        Err(HarmonicDistanceError::CoordinateCountOverflow)
    ));
    let empty = HarmonicDistanceField::new(2, vec![]).unwrap();
    assert_eq!(
        empty
            .evaluate(&[0.0; 6], 3, HarmonicGradientMode::AllDimensions)
            .unwrap(),
        HarmonicDistanceValue {
            energy: 0.0,
            gradient: vec![0.0; 6]
        }
    );
}
