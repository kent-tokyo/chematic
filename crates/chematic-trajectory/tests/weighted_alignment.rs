use chematic_trajectory::{Error, RmsfAccumulator, weighted_aligned_rmsd};

const REF: [[f64; 3]; 5] = [
    [0., 0., 0.],
    [1., 0., 0.],
    [0., 2., 0.],
    [0., 0., 3.],
    [1., 2., 3.],
];
const MOBILE: [[f64; 3]; 5] = [
    [1., 2., 3.],
    [1.1, 3., 3.],
    [-0.8, 2.2, 3.],
    [1., 2., 6.2],
    [-1., 3.1, 6.],
];

#[test]
fn weighted_fit_matches_independent_svd_and_weight_rescaling() {
    let expected: Vec<f64> = include_str!("fixtures/weighted_alignment/reference.txt")
        .split_whitespace()
        .map(|s| s.parse().unwrap())
        .collect();
    let selection = [0, 1, 2, 3, 4];
    let result = weighted_aligned_rmsd(&REF, &MOBILE, &selection, &[1., 2., 3., 4., 5.]).unwrap();
    assert!((result.rmsd - expected[0]).abs() < 1e-10);
    for i in 0..3 {
        for j in 0..3 {
            assert!((result.rotation[i][j] - expected[1 + i * 3 + j]).abs() < 1e-10);
        }
    }
    for i in 0..3 {
        assert!((result.translation[i] - expected[10 + i]).abs() < 1e-10);
    }
    let scaled = weighted_aligned_rmsd(
        &REF,
        &MOBILE,
        &selection,
        &[1e100, 2e100, 3e100, 4e100, 5e100],
    )
    .unwrap();
    assert!((scaled.rmsd - result.rmsd).abs() < 1e-12);
    let uniform = weighted_aligned_rmsd(&REF, &MOBILE, &selection, &[1.; 5]).unwrap();
    let regular = chematic_3d::align_coords(&REF, &MOBILE);
    assert!((uniform.rmsd - regular.rmsd).abs() < 1e-12);
}

#[test]
fn verifies_weights_and_mean_transactionally() {
    assert!(matches!(
        weighted_aligned_rmsd(&REF, &MOBILE, &[0, 1], &[1., 0.]),
        Err(Error::InvalidWeights)
    ));
    assert!(matches!(
        weighted_aligned_rmsd(&REF, &MOBILE, &[0, 1], &[1.]),
        Err(Error::InvalidWeights)
    ));
    let mut a = RmsfAccumulator::new(1);
    assert_eq!(a.mean_positions(), Err(Error::NoFrames));
    a.push(&[[1., 2., 3.]]).unwrap();
    assert!(a.push(&[[f64::NAN, 0., 0.]]).is_err());
    a.push(&[[3., 4., 5.]]).unwrap();
    assert_eq!(a.mean_positions().unwrap(), &[[2., 3., 4.]]);
}
