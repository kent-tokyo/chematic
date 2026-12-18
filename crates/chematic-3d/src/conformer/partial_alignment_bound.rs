//! Conservative alignment-based lower bound for a partially mapped graph.
use super::*;

pub(super) struct PartialAlignmentBound {
    left: Vec<[f64; 3]>,
    right: Vec<[f64; 3]>,
    limit: f64,
    margin: f64,
}

impl PartialAlignmentBound {
    pub(super) fn new(a: &Coords3D, b: &Coords3D, threshold: f64) -> Option<Self> {
        let n = a.atom_count();
        if !(8..=256).contains(&n)
            || b.atom_count() != n
            || !threshold.is_finite()
            || !(1e-6..=10_000.0).contains(&threshold)
        {
            return None;
        }
        let mut max_abs = 0.0_f64;
        let mut convert = |coords: &Coords3D| -> Option<Vec<[f64; 3]>> {
            (0..n)
                .map(|i| {
                    let p = coords.get(AtomIdx(i as u32));
                    let v = [p.x, p.y, p.z];
                    if v.iter().any(|x| !x.is_finite() || x.abs() > 10_000.0) {
                        return None;
                    }
                    max_abs = v.iter().fold(max_abs, |m, x| m.max(x.abs()));
                    Some(v)
                })
                .collect()
        };
        let left = convert(a)?;
        let right = convert(b)?;
        Some(Self {
            left,
            right,
            limit: n as f64 * threshold * threshold,
            margin: 1e-6 * (1.0 + (n as f64).powi(2) * (max_abs + 1.0).powi(2)),
        })
    }

    /// Any full alignment with RMSD below the threshold has total squared
    /// residual below `n * threshold²`. Its restriction to mapped atoms is
    /// no better than the optimal alignment of that subset. The latter is
    /// `norm - 2 * largest_eigenvalue`, using Horn's quaternion matrix.
    /// Orthogonal rotations and Gershgorin give an upper eigenvalue bound,
    /// hence a lower residual bound. A generous rounding margin retains
    /// uncertain branches; nonfinite results cannot prune.
    pub(super) fn may_extend(&self, mapping: &[u32], depth: usize) -> bool {
        if depth < 8 || (!depth.is_multiple_of(8) && depth != self.left.len()) {
            return true;
        }
        let mut a = [0.0; 3];
        let mut b = [0.0; 3];
        let mut count = 0;
        for (i, &target) in mapping.iter().enumerate() {
            if target == u32::MAX {
                continue;
            }
            for axis in 0..3 {
                a[axis] += self.left[i][axis];
                b[axis] += self.right[target as usize][axis];
            }
            count += 1;
        }
        if count != depth {
            return true;
        }
        for axis in 0..3 {
            a[axis] /= count as f64;
            b[axis] /= count as f64;
        }
        let mut h = [[0.0; 3]; 3];
        let mut norm = 0.0;
        for (i, &target) in mapping.iter().enumerate() {
            if target == u32::MAX {
                continue;
            }
            let x = std::array::from_fn::<_, 3, _>(|j| self.left[i][j] - a[j]);
            let y = std::array::from_fn::<_, 3, _>(|j| self.right[target as usize][j] - b[j]);
            norm += x.iter().chain(y.iter()).map(|v| v * v).sum::<f64>();
            for r in 0..3 {
                for c in 0..3 {
                    h[r][c] += y[r] * x[c];
                }
            }
        }
        let [[xx, xy, xz], [yx, yy, yz], [zx, zy, zz]] = h;
        let mut m = [
            [xx + yy + zz, yz - zy, zx - xz, xy - yx],
            [yz - zy, xx - yy - zz, xy + yx, zx + xz],
            [zx - xz, xy + yx, -xx + yy - zz, yz + zy],
            [xy - yx, zx + xz, yz + zy, -xx - yy + zz],
        ];
        // Orthogonal Jacobi rotations followed by a Gershgorin upper bound on
        // the largest eigenvalue; never use an approximate eigenvector as a
        // lower bound on residual error.
        for _ in 0..24 {
            let (mut p, mut q, mut largest) = (0, 1, 0.0_f64);
            for (i, row) in m.iter().enumerate() {
                for (j, value) in row.iter().enumerate().skip(i + 1) {
                    if value.abs() > largest {
                        p = i;
                        q = j;
                        largest = value.abs();
                    }
                }
            }
            if largest == 0.0 {
                break;
            }
            let theta = 0.5 * (2.0 * m[p][q]).atan2(m[q][q] - m[p][p]);
            let (s, c) = theta.sin_cos();
            let (pp, qq, pq) = (m[p][p], m[q][q], m[p][q]);
            m[p][p] = c * c * pp - 2.0 * s * c * pq + s * s * qq;
            m[q][q] = s * s * pp + 2.0 * s * c * pq + c * c * qq;
            m[p][q] = 0.0;
            m[q][p] = 0.0;
            for r in 0..4 {
                if r != p && r != q {
                    let (rp, rq) = (m[r][p], m[r][q]);
                    m[r][p] = c * rp - s * rq;
                    m[p][r] = m[r][p];
                    m[r][q] = s * rp + c * rq;
                    m[q][r] = m[r][q];
                }
            }
        }
        let upper = m
            .iter()
            .enumerate()
            .map(|(i, row)| {
                row[i]
                    + row
                        .iter()
                        .enumerate()
                        .filter(|(j, _)| *j != i)
                        .map(|(_, x)| x.abs())
                        .sum::<f64>()
            })
            .fold(f64::NEG_INFINITY, f64::max);
        !upper.is_finite() || norm - 2.0 * upper <= self.limit + self.margin
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::coords::Point3;

    #[test]
    fn never_prunes_known_near_threshold_alignments() {
        let n = 16;
        for seed in 0..64 {
            let mut a = Coords3D::new_zeroed(n);
            let mut b = Coords3D::new_zeroed(n);
            let mut mapping = vec![u32::MAX; n];
            for (i, target) in mapping.iter_mut().enumerate() {
                let x = ((i * 17 + seed * 3) as f64 * 0.23).sin();
                let y = ((i * 7 + seed * 11) as f64 * 0.19).cos();
                let z = ((i * 13 + seed * 5) as f64 * 0.31).sin();
                a.set(AtomIdx(i as u32), Point3::new(x, y, z));
                *target = (n - i - 1) as u32;
                b.set(
                    AtomIdx(*target),
                    Point3::new(-y + 5.0 + (i as f64) * 0.001, x - 3.0, z),
                );
            }
            let mut ordered = Coords3D::new_zeroed(n);
            for (i, target) in mapping.iter().enumerate() {
                ordered.set(AtomIdx(i as u32), b.get(AtomIdx(*target)));
            }
            let actual = kabsch_rmsd(&a, &ordered, n);
            let bound = PartialAlignmentBound::new(&a, &b, actual + 1e-5).unwrap();
            assert!(bound.may_extend(&mapping, n), "seed {seed}");
            let mut partial = mapping.clone();
            for item in &mut partial[8..] {
                *item = u32::MAX;
            }
            assert!(bound.may_extend(&partial, 8), "partial seed {seed}");
        }
    }

    #[test]
    fn rejects_a_clear_distortion() {
        let mut a = Coords3D::new_zeroed(16);
        let mut b = Coords3D::new_zeroed(16);
        let mapping: Vec<u32> = (0..16).collect();
        for i in 0..16 {
            a.set(AtomIdx(i), Point3::new(i as f64, 0.0, 0.0));
            b.set(AtomIdx(i), Point3::new(2.0 * i as f64, 0.0, 0.0));
        }
        assert!(
            !PartialAlignmentBound::new(&a, &b, 0.5)
                .unwrap()
                .may_extend(&mapping, 16)
        );
    }

    #[test]
    fn bound_keeps_arbitrary_shapes_near_the_alignment_threshold() {
        let n = 16;
        for seed in 0..512 {
            let mut a = Coords3D::new_zeroed(n);
            let mut b = Coords3D::new_zeroed(n);
            let mut reordered = Coords3D::new_zeroed(n);
            let mapping: Vec<u32> = (0..n).map(|i| (n - i - 1) as u32).collect();
            for (i, &target) in mapping.iter().enumerate() {
                let z_scale = if seed % 4 == 0 { 0.0 } else { 1.0 };
                let p = Point3::new(
                    ((i * 37 + seed) as f64 * 0.21).sin() * 4.0,
                    ((i * 13 + seed * 7) as f64 * 0.29).cos() * 3.0,
                    ((i * 11 + seed * 3) as f64 * 0.17).sin() * z_scale,
                );
                let q = Point3::new(
                    ((i * 23 + seed * 2) as f64 * 0.15).cos() * 5.0,
                    ((i * 19 + seed * 5) as f64 * 0.11).sin() * 2.0,
                    ((i * 29 + seed) as f64 * 0.09).cos() * z_scale,
                );
                a.set(AtomIdx(i as u32), p);
                b.set(AtomIdx(target), q);
                reordered.set(AtomIdx(i as u32), q);
            }
            let threshold = kabsch_rmsd(&a, &reordered, n) + 1e-5;
            let bound = PartialAlignmentBound::new(&a, &b, threshold).unwrap();
            assert!(bound.may_extend(&mapping, n), "seed {seed}");
            let mut partial = mapping.clone();
            for value in &mut partial[8..] {
                *value = u32::MAX;
            }
            assert!(bound.may_extend(&partial, 8), "partial seed {seed}");
        }
    }

    #[test]
    fn witness_matches_exhaustive_search_on_small_symmetric_molecules() {
        for smiles in ["CC", "CCO", "CCF"] {
            let molecule = chematic_chem::add_hydrogens(&chematic_smiles::parse(smiles).unwrap());
            let n = molecule.atom_count();
            for seed in 0..12 {
                let mut a = Coords3D::new_zeroed(n);
                let mut b = Coords3D::new_zeroed(n);
                for i in 0..n {
                    let point = |mult: usize, phase: usize| {
                        Point3::new(
                            ((i * mult + phase + seed) as f64 * 0.31).sin(),
                            ((i * (mult + 2) + seed * 3) as f64 * 0.23).cos(),
                            ((i * (mult + 4) + phase) as f64 * 0.13).sin(),
                        )
                    };
                    a.set(AtomIdx(i as u32), point(7, 3));
                    b.set(AtomIdx(i as u32), point(11, 5));
                }
                let exact = rmsd_symmetric(&molecule, &a, &b);
                let ensemble = ConformerEnsemble::with_conformer(molecule.clone(), b).unwrap();
                for threshold in [0.05, 0.2, 0.5, 1.0, exact + 1e-5] {
                    let found = ensemble
                        .find_duplicate_symmetry_witness(&a, threshold, 10_000, 1_000_000)
                        .unwrap();
                    assert_eq!(
                        found.is_some(),
                        exact < threshold,
                        "{smiles}, seed={seed}, threshold={threshold}"
                    );
                }
            }
        }
    }
}
