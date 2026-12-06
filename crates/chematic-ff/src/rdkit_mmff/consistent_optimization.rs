//! MMFF optimization with energy-consistent plane derivatives.

use super::{DistanceCache, RdkitMmffField, RdkitMmffOptimization, RefCell};

impl RdkitMmffField {
    /// Minimize using the torsion and out-of-plane derivatives used by
    /// [`Self::gradient_with_consistent_planes`]. Other gradients retain their
    /// existing behavior, including at singular geometries and cutoffs.
    ///
    /// This is opt-in and can follow a different trajectory from RDKit. The
    /// returned energy is recomputed at the returned coordinates, including
    /// after an unsuccessful line search. A tiny BFGS step is reported as
    /// unfinished when the normalized gradient remains above tolerance; a
    /// non-finite gradient is reported as failure. This avoids treating a
    /// stalled line search as convergence. Status 1 therefore includes both
    /// the iteration limit and a nonconverged stall. Convergence does not
    /// guarantee a valid geometry or a global minimum.
    pub fn optimize_with_consistent_planes(
        &self,
        pos: &mut [f64],
        max_iters: u32,
    ) -> RdkitMmffOptimization {
        if self.is_empty() {
            return RdkitMmffOptimization {
                status: 0,
                energy: 0.0,
                iterations: 0,
                final_gradient_test: Some(0.0),
            };
        }
        let cache = RefCell::new(DistanceCache::new(self.n));
        let cached = crate::rdkit_bfgs::bfgs_minimize_detailed_with_cached_energy(
            pos,
            1e-4,
            max_iters,
            |p| self.cached_energy(p, &cache),
            |p, g| {
                g.fill(0.0);
                let mut distances = cache.borrow_mut();
                distances.prepare(p);
                self.gradient_with_distance_fn(p, g, true, true, |i, j| distances.get(p, i, j));
                crate::rdkit_bfgs::scale_gradient(g)
            },
        );
        let mut result = self.optimization_from_cached(pos, cached);
        result.energy = self.energy(pos);
        if result.status == 0 && result.final_gradient_test.is_none() {
            let mut gradient = vec![0.0; pos.len()];
            self.gradient_with_consistent_planes(pos, &mut gradient);
            if !result.energy.is_finite() || gradient.iter().any(|g| !g.is_finite()) {
                result.status = -1;
                return result;
            }
            let scale = crate::rdkit_bfgs::scale_gradient(&mut gradient);
            let denom = (result.energy.abs() * scale).max(1.0);
            let test = pos.iter().zip(gradient).fold(0.0_f64, |max, (x, g)| {
                max.max(g.abs() * x.abs().max(1.0) / denom)
            });
            result.final_gradient_test = Some(test);
            if !test.is_finite() {
                result.status = -1;
            } else if test >= 1e-4 {
                result.status = 1;
            }
        }
        result
    }
}
