//! MMFF optimization with energy-consistent plane derivatives.

use super::{DistanceCache, RdkitMmffField, RdkitMmffOptimization, RefCell};

impl RdkitMmffField {
    /// Minimize using the torsion and out-of-plane derivatives used by
    /// [`Self::gradient_with_consistent_planes`]. Other gradients retain their
    /// existing behavior, including at singular geometries and cutoffs.
    ///
    /// This is opt-in and can follow a different trajectory from RDKit. The
    /// returned energy is recomputed at the returned coordinates, including
    /// after an unsuccessful line search. On a nonconverged BFGS stall, up
    /// to eight bounded gradient steps may be tried before restarting BFGS.
    /// Each accepted step must lower energy and consumes one iteration from
    /// `max_iters`. Failure to find such a step is reported as unfinished;
    /// a non-finite gradient is reported as failure. Status 1 therefore
    /// includes both the iteration limit and a nonconverged stall. Convergence
    /// does not guarantee a valid geometry or a global minimum.
    pub fn optimize_with_consistent_planes(
        &self,
        pos: &mut [f64],
        max_iters: u32,
    ) -> RdkitMmffOptimization {
        let mut used = 0;
        let mut repairs = 0;
        loop {
            let budget = max_iters - used;
            let mut result = self.optimize_once_consistent_planes(pos, budget);
            let stalled = result.status == 1 && result.iterations < budget;
            used += result.iterations;
            if !stalled || used >= max_iters || repairs >= 8 {
                result.iterations = used;
                return result;
            }
            if !self.consistent_descent_step(pos, result.energy) {
                result.iterations = used;
                return result;
            }
            used += 1;
            repairs += 1;
        }
    }

    fn optimize_once_consistent_planes(
        &self,
        pos: &mut [f64],
        max_iters: u32,
    ) -> RdkitMmffOptimization {
        if pos.len() != self.n * 3 || pos.iter().any(|x| !x.is_finite()) {
            return RdkitMmffOptimization {
                status: -1,
                energy: f64::NAN,
                iterations: 0,
                final_gradient_test: None,
            };
        }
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
        if pos.iter().any(|x| !x.is_finite()) {
            result.status = -1;
            result.energy = f64::NAN;
            result.final_gradient_test = None;
            return result;
        }
        result.energy = self.energy(pos);
        if !result.energy.is_finite() {
            result.status = -1;
            result.final_gradient_test = None;
            return result;
        }
        if result.status >= 0 {
            let mut gradient = vec![0.0; pos.len()];
            self.gradient_with_consistent_planes(pos, &mut gradient);
            if gradient.iter().any(|g| !g.is_finite()) {
                result.status = -1;
                result.final_gradient_test = None;
                return result;
            }
            if result.status != 0 || result.final_gradient_test.is_some() {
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

    fn consistent_descent_step(&self, pos: &mut [f64], energy: f64) -> bool {
        let mut gradient = vec![0.0; pos.len()];
        self.gradient_with_consistent_planes(pos, &mut gradient);
        if !energy.is_finite() || gradient.iter().any(|g| !g.is_finite()) {
            return false;
        }
        let max_grad = gradient.iter().fold(0.0_f64, |m, g| m.max(g.abs()));
        if max_grad == 0.0 {
            return false;
        }
        for g in &mut gradient {
            *g /= max_grad;
        }
        let slope = max_grad * gradient.iter().map(|g| g * g).sum::<f64>();
        if !slope.is_finite() {
            return false;
        }
        let mut trial = vec![0.0; pos.len()];
        let mut step = 0.1;
        for _ in 0..64 {
            for ((trial, x), g) in trial.iter_mut().zip(pos.iter()).zip(&gradient) {
                *trial = x - step * g;
            }
            if trial.iter().all(|x| x.is_finite()) {
                let next = self.energy(&trial);
                if next.is_finite() && next < energy && next <= energy - 1e-4 * step * slope {
                    pos.copy_from_slice(&trial);
                    return true;
                }
            }
            step *= 0.5;
        }
        false
    }
}
