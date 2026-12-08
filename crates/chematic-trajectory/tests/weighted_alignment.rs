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

#[test]
fn weighted_fits_match_seeded_independent_svd_cases() {
    let mut words = include_str!("fixtures/weighted_alignment/random_svd.txt").split_whitespace();
    let count: usize = words.next().unwrap().parse().unwrap();
    assert_eq!(count, 120);
    for case in 0..count {
        let n: usize = words.next().unwrap().parse().unwrap();
        let scale: f64 = words.next().unwrap().parse().unwrap();
        let expected: f64 = words.next().unwrap().parse().unwrap();
        let mut reference = Vec::with_capacity(n);
        let mut mobile = Vec::with_capacity(n);
        let mut weights = Vec::with_capacity(n);
        for _ in 0..n {
            let vals: Vec<f64> = (0..7)
                .map(|_| words.next().unwrap().parse().unwrap())
                .collect();
            reference.push([vals[0], vals[1], vals[2]]);
            mobile.push([vals[3], vals[4], vals[5]]);
            weights.push(vals[6]);
        }
        let selection: Vec<usize> = (0..n).collect();
        let result = weighted_aligned_rmsd(&reference, &mobile, &selection, &weights).unwrap();
        assert!(
            (result.rmsd - expected).abs() <= 2e-9 * scale.max(1.),
            "case {case}: {} vs {expected}",
            result.rmsd
        );
        let r = result.rotation;
        for i in 0..3 {
            for j in 0..3 {
                let product: f64 = (0..3).map(|k| r[k][i] * r[k][j]).sum();
                let wanted = if i == j { 1. } else { 0. };
                assert!((product - wanted).abs() < 1e-10, "case {case}");
            }
        }
        let det = r[0][0] * (r[1][1] * r[2][2] - r[1][2] * r[2][1])
            - r[0][1] * (r[1][0] * r[2][2] - r[1][2] * r[2][0])
            + r[0][2] * (r[1][0] * r[2][1] - r[1][1] * r[2][0]);
        assert!((det - 1.).abs() < 1e-10, "case {case}");
    }
    assert!(words.next().is_none());
}

#[test]
fn uniform_weighted_rmsd_remains_consistent_after_large_translation() {
    let mut state = 3_141_592_653_589_793_u64;
    let mut random = || {
        state ^= state << 13;
        state ^= state >> 7;
        state ^= state << 17;
        (state % 1_000_000) as f64 * 0.00001 - 5.0
    };
    for case in 0..500 {
        let mut reference = Vec::new();
        let mut mobile = Vec::new();
        for _ in 0..8 {
            let (x, y, z) = (random(), random(), random());
            reference.push([1e12 + x, 1e12 + y, 1e12 + z]);
            mobile.push([
                -1e12 + 0.6 * x - 0.8 * y,
                -1e12 + 0.8 * x + 0.6 * y,
                -1e12 + z,
            ]);
        }
        let weighted =
            weighted_aligned_rmsd(&reference, &mobile, &[0, 1, 2, 3, 4, 5, 6, 7], &[1.; 8])
                .unwrap();
        let regular = chematic_3d::align_coords(&reference, &mobile);
        assert!(
            (weighted.rmsd - regular.rmsd).abs() < 1e-11,
            "case {case}: weighted={}, unweighted={}",
            weighted.rmsd,
            regular.rmsd
        );
    }
}
