//! Standalone 3D coordinate alignment using the Kabsch algorithm.
//!
//! [`align_coords`] finds the rotation and translation that minimises the RMSD
//! between two sets of paired 3D coordinates. The implementation uses
//! a symmetric quaternion eigenproblem to retain accuracy for nearly planar
//! or linear point clouds.
//!
//! [`rmsd_no_align`] computes the raw RMSD without any superposition.

// ---------------------------------------------------------------------------
// Public types
// ---------------------------------------------------------------------------

/// Result of a Kabsch alignment.
#[derive(Debug, Clone)]
pub struct AlignResult {
    /// RMSD after optimal superposition (Å or whatever unit `reference` uses).
    pub rmsd: f64,
    /// 3×3 rotation matrix R such that `R * mobile_centred ≈ reference_centred`.
    pub rotation: [[f64; 3]; 3],
    /// Translation in `aligned = rotation * mobile + translation`.
    pub translation: [f64; 3],
}

// ---------------------------------------------------------------------------
// Public API
// ---------------------------------------------------------------------------

/// Compute the RMSD between two sets of paired coordinates **without** any
/// rotation or translation.
///
/// `a` and `b` must have the same length.  Returns `0.0` for empty slices.
pub fn rmsd_no_align(a: &[[f64; 3]], b: &[[f64; 3]]) -> f64 {
    let n = a.len().min(b.len());
    if n == 0 {
        return 0.0;
    }
    let sum_sq: f64 = a
        .iter()
        .zip(b.iter())
        .map(|(pa, pb)| (0..3).map(|i| (pa[i] - pb[i]).powi(2)).sum::<f64>())
        .sum();
    (sum_sq / n as f64).sqrt()
}

/// Find the optimal superposition of `mobile` onto `reference` using the
/// Kabsch algorithm and return the RMSD plus the rotation matrix and
/// translation vector.
///
/// The two slices must have the same length (atom-correspondence is assumed).
/// Returns an [`AlignResult`] with `rmsd = 0.0` for empty or single-atom inputs.
///
/// To obtain the aligned coordinates, apply:
/// ```text
/// aligned[i][j] = Σ_k rotation[j][k] * mobile[i][k] + translation[j]
/// ```
/// Or use [`apply_alignment`].
pub fn align_coords(reference: &[[f64; 3]], mobile: &[[f64; 3]]) -> AlignResult {
    let n = reference.len().min(mobile.len());
    if n == 0 {
        return AlignResult {
            rmsd: 0.0,
            rotation: [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]],
            translation: [0.0, 0.0, 0.0],
        };
    }

    let reference_centroid = centroid(&reference[..n]);
    let mobile_centroid = centroid(&mobile[..n]);
    let rotation = kabsch_rotation(
        &reference[..n],
        &mobile[..n],
        reference_centroid,
        mobile_centroid,
    );
    let rmsd = aligned_rmsd(
        &reference[..n],
        &mobile[..n],
        reference_centroid,
        mobile_centroid,
        rotation,
    );
    let translation = std::array::from_fn(|axis| {
        reference_centroid[axis]
            - (0..3)
                .map(|column| rotation[axis][column] * mobile_centroid[column])
                .sum::<f64>()
    });

    AlignResult {
        rmsd,
        rotation,
        translation,
    }
}

/// Error from weighted rigid alignment.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum WeightedAlignError {
    Empty,
    LengthMismatch,
    InvalidWeight,
    NonFiniteCoordinate,
    NumericOverflow,
}

/// Weighted proper-rotation alignment. Weights must be finite and strictly
/// positive, and both coordinate arrays and weights must have equal lengths.
/// A constant rescaling of all weights does not change the result. Degenerate
/// geometries can have more than one optimal rotation. RMSD is evaluated in
/// centered coordinates; applying the returned affine transform to very large
/// absolute coordinates can introduce additional floating-point rounding.
pub fn align_coords_weighted(
    reference: &[[f64; 3]],
    mobile: &[[f64; 3]],
    weights: &[f64],
) -> Result<AlignResult, WeightedAlignError> {
    if reference.is_empty() {
        return Err(WeightedAlignError::Empty);
    }
    if reference.len() != mobile.len() || reference.len() != weights.len() {
        return Err(WeightedAlignError::LengthMismatch);
    }
    if reference
        .iter()
        .chain(mobile)
        .flatten()
        .any(|v| !v.is_finite())
    {
        return Err(WeightedAlignError::NonFiniteCoordinate);
    }
    if weights.iter().any(|w| !w.is_finite() || *w <= 0.) {
        return Err(WeightedAlignError::InvalidWeight);
    }
    let scale = weights.iter().copied().fold(0., f64::max);
    let scaled_sum: f64 = weights.iter().map(|w| w / scale).sum();
    if !scaled_sum.is_finite() || scaled_sum <= 0. {
        return Err(WeightedAlignError::NumericOverflow);
    }
    let normalized: Vec<f64> = weights.iter().map(|w| (w / scale) / scaled_sum).collect();
    // A positive finite weight may underflow during normalization; reject it
    // rather than silently dropping a selected atom.
    if normalized.contains(&0.) {
        return Err(WeightedAlignError::NumericOverflow);
    }
    let mut a = [0.; 3];
    let mut b = [0.; 3];
    for ((r, m), &w) in reference.iter().zip(mobile).zip(&normalized) {
        for axis in 0..3 {
            a[axis] += w * r[axis];
            b[axis] += w * m[axis];
        }
    }
    if a.iter().chain(&b).any(|v| !v.is_finite()) {
        return Err(WeightedAlignError::NumericOverflow);
    }
    let mut h = [[0.; 3]; 3];
    for ((r, m), &w) in reference.iter().zip(mobile).zip(&normalized) {
        let r = centered(r, a);
        let m = centered(m, b);
        for i in 0..3 {
            for j in 0..3 {
                h[i][j] += w * m[i] * r[j];
            }
        }
    }
    if h.iter().flatten().any(|v| !v.is_finite()) {
        return Err(WeightedAlignError::NumericOverflow);
    }
    let rotation = rotation_from_covariance(h);
    let translation =
        std::array::from_fn(|i| a[i] - (0..3).map(|j| rotation[i][j] * b[j]).sum::<f64>());
    // Evaluate the objective around the centroids to avoid subtracting large
    // translated absolute coordinates. Applying the returned translation to
    // large absolute coordinates can still incur its own rounding error.
    let mut sum = 0.;
    for ((r, m), &w) in reference.iter().zip(mobile).zip(&normalized) {
        let r = centered(r, a);
        let m = centered(m, b);
        for i in 0..3 {
            let rotated = (0..3).map(|j| rotation[i][j] * m[j]).sum::<f64>();
            sum += w * (r[i] - rotated).powi(2);
        }
    }
    let rmsd = sum.sqrt();
    if !rmsd.is_finite()
        || translation
            .iter()
            .chain(rotation.iter().flatten())
            .any(|v| !v.is_finite())
    {
        return Err(WeightedAlignError::NumericOverflow);
    }
    Ok(AlignResult {
        rmsd,
        rotation,
        translation,
    })
}

#[cfg(test)]
mod weighted_error_tests {
    use super::*;

    #[test]
    fn weighted_alignment_rejects_invalid_or_unrepresentable_inputs() {
        let point = [[0.; 3]];
        for (reference, mobile, weights, expected) in [
            (&[][..], &[][..], &[][..], WeightedAlignError::Empty),
            (
                &point[..],
                &point[..],
                &[][..],
                WeightedAlignError::LengthMismatch,
            ),
            (
                &[[f64::NAN, 0., 0.]][..],
                &point[..],
                &[1.][..],
                WeightedAlignError::NonFiniteCoordinate,
            ),
            (
                &point[..],
                &point[..],
                &[0.][..],
                WeightedAlignError::InvalidWeight,
            ),
            (
                &point[..],
                &point[..],
                &[f64::INFINITY][..],
                WeightedAlignError::InvalidWeight,
            ),
        ] {
            assert_eq!(
                align_coords_weighted(reference, mobile, weights).unwrap_err(),
                expected
            );
        }

        let extreme = [[-1e200, 0., 0.], [1e200, 0., 0.]];
        assert_eq!(
            align_coords_weighted(&extreme, &extreme, &[1., 1.]).unwrap_err(),
            WeightedAlignError::NumericOverflow
        );
        let ordinary = [[-1., 0., 0.], [1., 0., 0.]];
        assert_eq!(
            align_coords_weighted(&extreme, &ordinary, &[1., 1.]).unwrap_err(),
            WeightedAlignError::NumericOverflow
        );
    }
}

fn centroid(coords: &[[f64; 3]]) -> [f64; 3] {
    let mut centroid = [0.0; 3];
    for point in coords {
        for axis in 0..3 {
            centroid[axis] += point[axis];
        }
    }
    for value in &mut centroid {
        *value /= coords.len() as f64;
    }
    centroid
}

fn centered(point: &[f64; 3], centroid: [f64; 3]) -> [f64; 3] {
    [
        point[0] - centroid[0],
        point[1] - centroid[1],
        point[2] - centroid[2],
    ]
}

// The largest eigenvector of Horn's symmetric quaternion matrix gives the
// optimal *proper* rotation. Unlike diagonalizing C^T C, this does not square
// the covariance condition number. Scaling keeps the eigensolver's stopping
// criterion meaningful for small or large coordinate units.
fn kabsch_rotation(
    reference: &[[f64; 3]],
    mobile: &[[f64; 3]],
    reference_centroid: [f64; 3],
    mobile_centroid: [f64; 3],
) -> [[f64; 3]; 3] {
    let mut h = [[0.0; 3]; 3];
    for (reference, mobile) in reference.iter().zip(mobile) {
        let reference = centered(reference, reference_centroid);
        let mobile = centered(mobile, mobile_centroid);
        for i in 0..3 {
            for j in 0..3 {
                h[i][j] += mobile[i] * reference[j];
            }
        }
    }
    rotation_from_covariance(h)
}

fn rotation_from_covariance(mut h: [[f64; 3]; 3]) -> [[f64; 3]; 3] {
    let scale = h.iter().flatten().fold(0.0_f64, |m, x| m.max(x.abs()));
    if scale == 0.0 {
        return [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
    }
    for row in &mut h {
        for x in row {
            *x /= scale;
        }
    }
    let [[xx, xy, xz], [yx, yy, yz], [zx, zy, zz]] = h;
    let mut a = [
        [xx + yy + zz, yz - zy, zx - xz, xy - yx],
        [yz - zy, xx - yy - zz, xy + yx, zx + xz],
        [zx - xz, xy + yx, -xx + yy - zz, yz + zy],
        [xy - yx, zx + xz, yz + zy, -xx - yy + zz],
    ];
    let mut v = [[0.0; 4]; 4];
    for (i, row) in v.iter_mut().enumerate() {
        row[i] = 1.0;
    }
    for _ in 0..100 {
        let mut p = 0;
        let mut q = 1;
        let mut largest = 0.0_f64;
        for (i, row) in a.iter().enumerate() {
            for (j, value) in row.iter().enumerate().skip(i + 1) {
                if value.abs() > largest {
                    p = i;
                    q = j;
                    largest = value.abs();
                }
            }
        }
        if largest <= 4.0 * f64::EPSILON {
            break;
        }
        let tau = (a[q][q] - a[p][p]) / (2.0 * a[p][q]);
        let t = tau.signum() / (tau.abs() + (1.0 + tau * tau).sqrt());
        let t = if tau == 0.0 { 1.0 } else { t };
        let c = 1.0 / (1.0 + t * t).sqrt();
        let sn = t * c;
        let apq = a[p][q];
        a[p][p] -= t * apq;
        a[q][q] += t * apq;
        a[p][q] = 0.0;
        a[q][p] = 0.0;
        for r in 0..4 {
            if r != p && r != q {
                let rp = a[r][p];
                let rq = a[r][q];
                a[r][p] = c * rp - sn * rq;
                a[p][r] = a[r][p];
                a[r][q] = sn * rp + c * rq;
                a[q][r] = a[r][q];
            }
            let vp = v[r][p];
            let vq = v[r][q];
            v[r][p] = c * vp - sn * vq;
            v[r][q] = sn * vp + c * vq;
        }
    }
    let best = (0..4).max_by(|&i, &j| a[i][i].total_cmp(&a[j][j])).unwrap();
    let [w, x, y, z] = std::array::from_fn(|i| v[i][best]);
    [
        [
            1.0 - 2.0 * (y * y + z * z),
            2.0 * (x * y - z * w),
            2.0 * (x * z + y * w),
        ],
        [
            2.0 * (x * y + z * w),
            1.0 - 2.0 * (x * x + z * z),
            2.0 * (y * z - x * w),
        ],
        [
            2.0 * (x * z - y * w),
            2.0 * (y * z + x * w),
            1.0 - 2.0 * (x * x + y * y),
        ],
    ]
}

fn aligned_rmsd(
    reference: &[[f64; 3]],
    mobile: &[[f64; 3]],
    reference_centroid: [f64; 3],
    mobile_centroid: [f64; 3],
    rotation: [[f64; 3]; 3],
) -> f64 {
    let sum = reference
        .iter()
        .zip(mobile)
        .map(|(reference, mobile)| {
            let reference = centered(reference, reference_centroid);
            let mobile = centered(mobile, mobile_centroid);
            (0..3)
                .map(|row| {
                    let rotated = (0..3)
                        .map(|column| rotation[row][column] * mobile[column])
                        .sum::<f64>();
                    (reference[row] - rotated).powi(2)
                })
                .sum::<f64>()
        })
        .sum::<f64>();
    (sum / reference.len() as f64).sqrt()
}

/// Apply an [`AlignResult`] to transform `mobile` coordinates.
///
/// Returns a new `Vec` of aligned coordinates.
pub fn apply_alignment(mobile: &[[f64; 3]], result: &AlignResult) -> Vec<[f64; 3]> {
    mobile
        .iter()
        .map(|v| {
            let mut out = [0.0f64; 3];
            for row in 0..3 {
                out[row] = (0..3).map(|k| result.rotation[row][k] * v[k]).sum::<f64>()
                    + result.translation[row];
            }
            out
        })
        .collect()
}

#[cfg(test)]
fn det3(m: [[f64; 3]; 3]) -> f64 {
    m[0][0] * (m[1][1] * m[2][2] - m[1][2] * m[2][1])
        - m[0][1] * (m[1][0] * m[2][2] - m[1][2] * m[2][0])
        + m[0][2] * (m[1][0] * m[2][1] - m[1][1] * m[2][0])
}

// ---------------------------------------------------------------------------
// Tests
// ---------------------------------------------------------------------------

#[cfg(test)]
mod tests {
    use super::*;

    fn approx_eq(a: f64, b: f64, tol: f64) -> bool {
        (a - b).abs() < tol
    }

    #[test]
    fn test_rmsd_no_align_identical() {
        let coords = vec![[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]];
        assert!(approx_eq(rmsd_no_align(&coords, &coords), 0.0, 1e-10));
    }

    #[test]
    fn test_rmsd_no_align_empty() {
        assert_eq!(rmsd_no_align(&[], &[]), 0.0);
    }

    #[test]
    fn test_rmsd_no_align_translated() {
        let a = vec![[0.0, 0.0, 0.0], [1.0, 0.0, 0.0]];
        let b = vec![[1.0, 0.0, 0.0], [2.0, 0.0, 0.0]]; // translated by 1 Å along x
        // RMSD without align = 1.0
        assert!(approx_eq(rmsd_no_align(&a, &b), 1.0, 1e-9));
    }

    #[test]
    fn test_align_identical() {
        let coords = vec![[0.0, 0.0, 0.0], [1.5, 0.0, 0.0], [0.75, 1.3, 0.0]];
        let result = align_coords(&coords, &coords);
        assert!(
            approx_eq(result.rmsd, 0.0, 1e-9),
            "identical coords → RMSD 0"
        );
    }

    #[test]
    fn test_align_pure_translation() {
        // Two identical shapes offset by a constant translation → RMSD after align = 0.
        let reference = vec![[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.5, 1.0, 0.0]];
        let mobile: Vec<[f64; 3]> = reference
            .iter()
            .map(|v| [v[0] + 3.0, v[1] - 2.0, v[2] + 1.0])
            .collect();
        let result = align_coords(&reference, &mobile);
        assert!(
            approx_eq(result.rmsd, 0.0, 1e-6),
            "pure translation → RMSD 0 after Kabsch"
        );
    }

    #[test]
    fn test_align_different_shapes_nonzero_rmsd() {
        let reference = vec![[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.5, 1.0, 0.0]];
        let mobile = vec![[0.0, 0.0, 0.0], [1.0, 0.1, 0.0], [0.5, 1.1, 0.0]]; // perturbed
        let result = align_coords(&reference, &mobile);
        assert!(result.rmsd > 0.0, "different shapes → RMSD > 0");
    }

    #[test]
    fn test_apply_alignment_reduces_rmsd() {
        let reference = vec![[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.5, 1.0, 0.0]];
        let mobile: Vec<[f64; 3]> = reference
            .iter()
            .map(|v| [v[0] + 2.0, v[1] + 2.0, v[2]])
            .collect();
        let result = align_coords(&reference, &mobile);
        let aligned = apply_alignment(&mobile, &result);
        let rmsd_after = rmsd_no_align(&reference, &aligned);
        assert!(
            approx_eq(rmsd_after, result.rmsd, 1e-6),
            "apply_alignment should match reported RMSD"
        );
    }

    /// Regression test for a rotation-direction bug: `align_coords` once
    /// returned the reference→mobile rotation instead of mobile→reference,
    /// which is invisible under pure translation (H is symmetric there, so
    /// U == V and the two directions coincide) but produces a large bogus
    /// RMSD once an actual rotation is involved.
    #[test]
    fn test_align_pure_rotation_recovers_zero_rmsd() {
        let reference = vec![
            [0.0, 0.0, 0.0],
            [2.0, 0.0, 0.0],
            [0.0, 3.0, 0.0],
            [1.0, 1.0, 4.0],
        ];
        // 90° rotation about z (x,y,z) -> (-y,x,z), plus a translation.
        let mobile: Vec<[f64; 3]> = reference
            .iter()
            .map(|p| [-p[1] + 5.0, p[0] - 3.0, p[2] + 2.0])
            .collect();
        let result = align_coords(&reference, &mobile);
        assert!(
            approx_eq(result.rmsd, 0.0, 1e-6),
            "pure rotation + translation → RMSD ~0 after Kabsch, got {}",
            result.rmsd
        );
    }

    #[test]
    fn test_apply_alignment_under_rotation_matches_reference_pointwise() {
        let reference = vec![
            [0.0, 0.0, 0.0],
            [2.0, 0.0, 0.0],
            [0.0, 3.0, 0.0],
            [1.0, 1.0, 4.0],
        ];
        let mobile: Vec<[f64; 3]> = reference
            .iter()
            .map(|p| [-p[1] + 5.0, p[0] - 3.0, p[2] + 2.0])
            .collect();
        let result = align_coords(&reference, &mobile);
        let aligned = apply_alignment(&mobile, &result);
        for (r, a) in reference.iter().zip(aligned.iter()) {
            for k in 0..3 {
                assert!(
                    approx_eq(r[k], a[k], 1e-6),
                    "aligned point {a:?} should match reference point {r:?}"
                );
            }
        }
    }

    /// Forces the det<0 reflection-correction branch: a mirror image of a
    /// genuinely non-planar (chiral) point set cannot be superposed by any
    /// proper rotation, so the corrected result must still have det(R) = +1
    /// and a nonzero residual RMSD (never a silent improper "rotation").
    #[test]
    fn test_align_mirror_image_forces_reflection_correction() {
        let reference = vec![
            [0.0, 0.0, 0.0],
            [2.0, 0.0, 0.0],
            [0.0, 3.0, 0.0],
            [1.0, 1.0, 4.0],
        ];
        // Reflect through the xy-plane (z -> -z): improper for a non-planar set.
        let mobile: Vec<[f64; 3]> = reference.iter().map(|p| [p[0], p[1], -p[2]]).collect();
        let result = align_coords(&reference, &mobile);
        assert!(
            approx_eq(det3(result.rotation), 1.0, 1e-6),
            "corrected rotation must be proper (det=+1), got det={}",
            det3(result.rotation)
        );
        assert!(
            result.rmsd > 0.5,
            "a chiral point set can't be superposed onto its mirror image by any rotation, rmsd={}",
            result.rmsd
        );
    }

    #[test]
    fn nearly_planar_alignment_remains_a_rigid_rotation() {
        // These two eight-point clouds differ only by a rotation and translation.
        // Their small third singular value used to produce a non-orthogonal fit.
        let reference = [
            [
                0.4597984602629162,
                1.0200895826750387,
                2.236366085957157e-05,
            ],
            [
                0.17310956564346355,
                0.4228729658677022,
                6.925732569739006e-05,
            ],
            [
                0.6950560440081718,
                0.6984756274360432,
                0.00017026229417692486,
            ],
            [
                0.7989898562248662,
                -1.3063201633725379,
                -8.9834870681782e-05,
            ],
            [
                0.7423273821003491,
                -1.1071005308722,
                -0.00016713918239114053,
            ],
            [
                0.8490011199070333,
                0.6190999052308637,
                -3.1362856497475735e-05,
            ],
            [
                -0.3932196991717369,
                0.0179827175768506,
                -8.480193019352838e-05,
            ],
            [
                -0.6884839168869207,
                -1.080005076156884,
                -0.0001438476938080425,
            ],
        ];
        let mobile = [
            [1.3714236880486952, -1.3558389116738485, -0.7115199100446283],
            [0.8895550378253031, -1.2006101768065698, -0.2842438216763107],
            [1.4550502692619336, -1.09847045508831, -0.41903100212247196],
            [0.7766788853232662, -0.10239741736780361, 1.1864780251942886],
            [0.8033120235006179, -0.22211023862008528, 1.0195690071572658],
            [1.560198468840313, -0.9923928384028631, -0.3313324976565344],
            [0.23533186101869846, -1.261312428990405, -0.0540868218038521],
            [-0.4463895767324664, -0.8727034864645323, 0.7687115301858941],
        ];
        let fit = align_coords(&reference, &mobile);
        assert!(fit.rmsd < 1e-9, "near-planar rigid fit: {}", fit.rmsd);
        assert!((det3(fit.rotation) - 1.0).abs() < 1e-10);
        for i in 0..3 {
            for j in 0..3 {
                let dot: f64 = (0..3)
                    .map(|k| fit.rotation[k][i] * fit.rotation[k][j])
                    .sum();
                let expected = if i == j { 1.0 } else { 0.0 };
                assert!(
                    (dot - expected).abs() < 1e-10,
                    "rotation is not orthonormal"
                );
            }
        }
    }

    #[test]
    fn near_linear_and_small_scale_fits_are_accurate() {
        let points = [
            [-2.0, 1.0, 0.4],
            [-1.0, -0.7, 1.0],
            [-0.2, 0.3, -1.2],
            [0.3, -1.2, -0.6],
            [1.0, 0.8, 0.2],
            [2.0, -0.2, 0.8],
        ];
        for scales in [[1.0, 1e-5, 1e-8], [1e-6, 1e-6, 1e-6]] {
            let reference: Vec<[f64; 3]> = points
                .iter()
                .map(|point| std::array::from_fn(|i| point[i] * scales[i]))
                .collect();
            // A proper, non-axis-aligned rotation followed by translation.
            let mobile: Vec<[f64; 3]> = reference
                .iter()
                .map(|p| {
                    [
                        0.36 * p[0] - 0.48 * p[1] + 0.8 * p[2] + 1.0,
                        0.8 * p[0] + 0.60 * p[1] - 2.0,
                        -0.48 * p[0] + 0.64 * p[1] + 0.60 * p[2] + 3.0,
                    ]
                })
                .collect();
            let fit = align_coords(&reference, &mobile);
            assert!(fit.rmsd < 1e-10, "scale {scales:?}: {}", fit.rmsd);
            assert!((det3(fit.rotation) - 1.0).abs() < 1e-10);
        }
    }

    #[test]
    fn planar_fit_is_a_proper_rotation_and_transforms_extra_atoms() {
        let reference = [[0.0, 0.0, 0.0], [2.0, 0.0, 0.0], [0.0, 3.0, 0.0]];
        let mobile = [[5.0, -3.0, 2.0], [5.0, -1.0, 2.0], [2.0, -3.0, 2.0]];
        let fit = align_coords(&reference, &mobile);
        assert!(fit.rmsd < 1e-8);
        assert!((det3(fit.rotation) - 1.0).abs() < 1e-8);
        let extra = [4.0, -2.0, 4.0];
        let transformed = apply_alignment(&[extra], &fit)[0];
        let expected = [1.0, 1.0, 2.0];
        for axis in 0..3 {
            assert!((transformed[axis] - expected[axis]).abs() < 1e-8);
        }
        for (found, expected) in apply_alignment(&mobile, &fit).iter().zip(reference) {
            for axis in 0..3 {
                assert!((found[axis] - expected[axis]).abs() < 1e-8);
            }
        }
    }

    #[test]
    fn linear_fit_preserves_distances_off_axis() {
        let reference = [[3.0, 4.0, 5.0], [3.0, 6.0, 5.0]];
        let mobile = [[0.0, 0.0, 0.0], [2.0, 0.0, 0.0]];
        let fit = align_coords(&reference, &mobile);
        assert!(fit.rmsd < 1e-8);
        assert!((det3(fit.rotation) - 1.0).abs() < 1e-8);
        let transformed = apply_alignment(&[[0.0, 1.0, 0.0]], &fit)[0];
        let dx = transformed[0] - reference[0][0];
        let dy = transformed[1] - reference[0][1];
        let dz = transformed[2] - reference[0][2];
        assert!((dx * dx + dy * dy + dz * dz - 1.0).abs() < 1e-8);
    }
}
