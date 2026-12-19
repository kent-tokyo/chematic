//! Conservative partial-mapping distance bound for symmetry search.
use super::*;

pub(super) struct PartialDistanceBound {
    n: usize,
    left: Vec<f64>,
    right: Vec<f64>,
    per_mapped_limit: f64,
    margin: f64,
}

impl PartialDistanceBound {
    pub(super) fn new(a: &Coords3D, b: &Coords3D, threshold: f64) -> Option<Self> {
        let n = a.atom_count();
        if !(2..=256).contains(&n)
            || b.atom_count() != n
            || !threshold.is_finite()
            || !(1e-6..=10_000.0).contains(&threshold)
        {
            return None;
        }
        let mut max_abs = 0.0_f64;
        let mut matrices = [vec![0.0; n * n], vec![0.0; n * n]];
        for (coords, matrix) in [a, b].into_iter().zip(matrices.iter_mut()) {
            let mut points = Vec::with_capacity(n);
            for i in 0..n {
                let p = coords.get(AtomIdx(i as u32));
                if [p.x, p.y, p.z]
                    .iter()
                    .any(|v| !v.is_finite() || v.abs() > 10_000.0)
                {
                    return None;
                }
                max_abs = max_abs.max(p.x.abs()).max(p.y.abs()).max(p.z.abs());
                points.push(p);
            }
            for i in 0..n {
                for j in 0..i {
                    let (p, q) = (points[i], points[j]);
                    let (x, y, z) = (p.x - q.x, p.y - q.y, p.z - q.z);
                    let d = (x * x + y * y + z * z).sqrt();
                    matrix[i * n + j] = d;
                    matrix[j * n + i] = d;
                }
            }
        }
        let n2 = (n as f64) * (n as f64);
        // Rounding slack: in uncertain cases retain the branch.
        let margin = 1e-6 * (1.0 + n2 * (max_abs + 1.0).powi(2));
        let [left, right] = matrices;
        Some(Self {
            n,
            left,
            right,
            per_mapped_limit: n as f64 * threshold * threshold,
            margin,
        })
    }

    /// A full alignment with RMSD below threshold implies that the sum of
    /// squared distance discrepancies across k mapped atoms is no more than
    /// k*n*threshold². A partial sum above it rules out every extension.
    /// For alignment errors eᵢ, the reverse triangle inequality bounds each
    /// distance discrepancy by |eᵢ-eⱼ|; summing squared differences gives
    /// k∑₍mapped₎|eᵢ|² - |∑₍mapped₎eᵢ|², at most k*n RMSD². Slack in `new`
    /// makes this screen deliberately conservative rather than an exact
    /// boundary classifier.
    pub(super) fn may_extend(&self, mapping: &[u32], depth: usize) -> bool {
        if depth < 8 || (!depth.is_multiple_of(8) && depth != self.n) {
            return true;
        }
        let limit = depth as f64 * self.per_mapped_limit + self.margin;
        let mut sum = 0.0;
        for i in 0..self.n {
            let ti = mapping[i];
            if ti == u32::MAX {
                continue;
            }
            for j in 0..i {
                let tj = mapping[j];
                if tj == u32::MAX {
                    continue;
                }
                let d = self.left[i * self.n + j] - self.right[ti as usize * self.n + tj as usize];
                sum += d * d;
                if sum > limit {
                    return false;
                }
            }
        }
        true
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::coords::Point3;

    fn geometry(n: usize, seed: usize) -> Coords3D {
        let mut c = Coords3D::new_zeroed(n);
        for i in 0..n {
            c.set(
                AtomIdx(i as u32),
                Point3 {
                    x: ((i * 13 + seed * 7) as f64 * 0.37).sin(),
                    y: ((i * 5 + seed * 11) as f64 * 0.21).cos(),
                    z: ((i * 17 + seed * 3) as f64 * 0.19).sin(),
                },
            );
        }
        c
    }

    #[test]
    fn partial_bound_preserves_permuted_rigid_matches() {
        let a = geometry(10, 1);
        let mut b = Coords3D::new_zeroed(10);
        let mut mapping = vec![u32::MAX; 10];
        for i in 0..10 {
            let target = 9 - i;
            let p = a.get(AtomIdx(i as u32));
            b.set(
                AtomIdx(target as u32),
                Point3 {
                    x: -p.y + 5.0,
                    y: p.x - 3.0,
                    z: p.z + 1.0,
                },
            );
            mapping[i] = target as u32;
        }
        let bound = PartialDistanceBound::new(&a, &b, 1e-4).unwrap();
        assert!(bound.may_extend(&mapping, 10));
        mapping[8] = u32::MAX;
        mapping[9] = u32::MAX;
        assert!(bound.may_extend(&mapping, 8));
    }

    #[test]
    fn partial_bound_rejects_when_only_mapped_subset_proves_it() {
        let mut a = Coords3D::new_zeroed(16);
        let mut b = Coords3D::new_zeroed(16);
        let mut mapping = vec![u32::MAX; 16];
        for (i, entry) in mapping.iter_mut().enumerate().take(8) {
            a.set(
                AtomIdx(i as u32),
                Point3 {
                    x: i as f64,
                    y: 0.,
                    z: 0.,
                },
            );
            b.set(
                AtomIdx(i as u32),
                Point3 {
                    x: i as f64 * 1.7,
                    y: 0.,
                    z: 0.,
                },
            );
            *entry = i as u32;
        }
        let bound = PartialDistanceBound::new(&a, &b, 1.0).unwrap();
        // For these eight mapped atoms the squared pair-distance difference
        // is 164.64: above k*n=128 but below the old n²=256 bound.
        assert!(!bound.may_extend(&mapping, 8));
    }

    #[test]
    fn witness_decisions_agree_with_exhaustive_symmetric_rmsd() {
        let mol = chematic_chem::add_hydrogens(&chematic_smiles::parse("CCF").unwrap());
        let n = mol.atom_count();
        for i in 0..6 {
            for j in 0..6 {
                let a = geometry(n, i);
                let b = geometry(n, j);
                let exact = rmsd_symmetric(&mol, &a, &b);
                let ens = ConformerEnsemble::with_conformer(mol.clone(), b).unwrap();
                for threshold in [0.05, 0.2, 0.5, 1.0] {
                    let witness = ens
                        .find_duplicate_symmetry_witness(&a, threshold, 10_000, 1_000_000)
                        .unwrap();
                    assert_eq!(
                        witness.is_some(),
                        exact < threshold,
                        "exact={exact}, threshold={threshold}"
                    );
                }
            }
        }
    }
}
