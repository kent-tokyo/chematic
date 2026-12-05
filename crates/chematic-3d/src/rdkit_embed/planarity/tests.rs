use super::*;

#[test]
fn energy_and_gradient_match_pinned_rdkit_wheel() {
    let fixtures: serde_json::Value =
        serde_json::from_str(include_str!("rdkit_wheel_fixture.json")).unwrap();
    for row in fixtures.as_array().unwrap() {
        let dim = row["dimension"].as_u64().unwrap() as usize;
        let flat = row["points"].as_array().unwrap();
        let points: [[f64; 3]; 4] =
            std::array::from_fn(|i| std::array::from_fn(|j| flat[i * dim + j].as_f64().unwrap()));
        let result = evaluate(points, row["weight"].as_f64().unwrap()).unwrap();
        assert!((result.energy - row["energy"].as_f64().unwrap()).abs() < 1e-9);
        let expected = row["gradient"].as_array().unwrap();
        for i in 0..4 {
            for j in 0..3 {
                let want = expected[i * dim + j].as_f64().unwrap();
                assert!(
                    (result.gradient[i][j] - want).abs() < 1e-9,
                    "atom {i}, axis {j}: {} vs {want}",
                    result.gradient[i][j]
                );
            }
        }
        if dim == 4 {
            for i in 0..4 {
                assert_eq!(expected[i * dim + 3].as_f64().unwrap(), 0.0);
            }
        }
    }
}

#[test]
fn gradient_matches_energy_difference_and_conserves_translation() {
    let p = [
        [0.3, -0.1, 0.6],
        [1.2, 0.8, -0.2],
        [-0.5, 1.1, 0.3],
        [0.7, -1.3, 1.2],
    ];
    let result = evaluate(p, 0.02).unwrap();
    let h = 1e-6;
    for atom in 0..4 {
        for axis in 0..3 {
            let mut plus = p;
            let mut minus = p;
            plus[atom][axis] += h;
            minus[atom][axis] -= h;
            let numerical = (evaluate(plus, 0.02).unwrap().energy
                - evaluate(minus, 0.02).unwrap().energy)
                / (2.0 * h);
            assert!((numerical - result.gradient[atom][axis]).abs() < 1e-6);
        }
    }
    for axis in 0..3 {
        assert!((0..4).map(|i| result.gradient[i][axis]).sum::<f64>().abs() < 1e-10);
    }
    let translated = p.map(|v| [v[0] + 11.0, v[1] - 7.0, v[2] + 2.0]);
    assert!((evaluate(translated, 0.02).unwrap().energy - result.energy).abs() < 1e-10);
}

#[test]
fn invalid_inputs_fail_without_nan() {
    let p = [
        [1.0, 0.0, 0.0],
        [0.0, 0.0, 0.0],
        [0.0, 1.0, 0.0],
        [0.0, 0.0, 1.0],
    ];
    assert_eq!(evaluate(p, -1.0), Err(PlanarityError::InvalidForceConstant));
    assert_eq!(
        evaluate(p, f64::NAN),
        Err(PlanarityError::InvalidForceConstant)
    );
    let mut bad = p;
    bad[0][0] = f64::INFINITY;
    assert_eq!(
        evaluate(bad, 1.0),
        Err(PlanarityError::NonFiniteCoordinates)
    );
    let mut coincident = p;
    coincident[0] = coincident[1];
    assert_eq!(
        evaluate(coincident, 1.0),
        Err(PlanarityError::DegenerateGeometry)
    );
    let mut collinear = p;
    collinear[2] = [-1.0, 0.0, 0.0];
    assert_eq!(
        evaluate(collinear, 1.0),
        Err(PlanarityError::DegenerateGeometry)
    );
}
