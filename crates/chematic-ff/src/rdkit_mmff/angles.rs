//! Angle bend and stretch-bend terms.
//!
//! A stretch-bend term acts on an angle that nearly always has a bend term
//! too, and both need its cosine, its arc cosine and, for the gradient, the
//! same derivatives. They are computed once per angle and evaluation here.
//! The terms themselves are added in RDKit's order: every bend, then every
//! stretch-bend.

use super::{DEG2RAD, MDYNE_A_TO_KCAL_MOL, P3, RAD2DEG, RdkitMmffField, clip_to_one, smax};
use crate::rdkit_fp::fmadd;
use rustc_hash::FxHashMap;

/// The distinct `(i, j, k)` angles (`j` in the middle) of one field.
#[derive(Clone, Debug)]
pub(super) struct AngleAtoms {
    /// Every bend's angle, in term order, then the angles that only a
    /// stretch-bend uses.
    atoms: Vec<[usize; 3]>,
    /// For each stretch-bend, its index in `atoms`.
    of_stretch_bend: Vec<usize>,
}

/// What the energies need of one angle.
pub(super) struct EnergyGeometry {
    /// Lengths of `i-j` and `j-k`.
    dist: [f64; 2],
    cos_theta: f64,
    theta: f64,
}

/// What the gradients need of one angle.
pub(super) struct GradientGeometry {
    dist: [f64; 2],
    /// Unit vectors from `j` to `i` and to `k`.
    r: [[f64; 3]; 2],
    sin_theta: f64,
    theta: f64,
    /// Derivatives of the cosine by the coordinates of `i`, then of `k`.
    dcos: [[f64; 3]; 2],
}

impl AngleAtoms {
    pub(super) fn new(
        angles: &[(usize, usize, usize, f64, f64, bool)],
        stretch_bends: &[(usize, usize, usize, f64, f64, f64, f64, f64)],
    ) -> Self {
        let mut atoms: Vec<_> = angles.iter().map(|a| [a.0, a.1, a.2]).collect();
        let mut index: FxHashMap<_, _> = atoms.iter().enumerate().map(|(n, a)| (*a, n)).collect();
        let of_stretch_bend = stretch_bends
            .iter()
            .map(|t| {
                let key = [t.0, t.1, t.2];
                *index.entry(key).or_insert_with(|| {
                    atoms.push(key);
                    atoms.len() - 1
                })
            })
            .collect();
        Self {
            atoms,
            of_stretch_bend,
        }
    }

    pub(super) fn for_energy(
        &self,
        pos: &[f64],
        pair_distance: &mut impl FnMut(usize, usize) -> f64,
    ) -> Vec<EnergyGeometry> {
        self.atoms
            .iter()
            .map(|&[i, j, k]| {
                let dist = [pair_distance(i, j), pair_distance(j, k)];
                let (p1, p2, p3) = (P3::at(pos, i), P3::at(pos, j), P3::at(pos, k));
                let cos_theta = clip_to_one(p1.sub(p2).dot(p3.sub(p2)) / (dist[0] * dist[1]));
                EnergyGeometry {
                    dist,
                    cos_theta,
                    theta: cos_theta.acos(),
                }
            })
            .collect()
    }

    pub(super) fn for_gradient(
        &self,
        pos: &[f64],
        pair_distance: &mut impl FnMut(usize, usize) -> f64,
    ) -> Vec<GradientGeometry> {
        self.atoms
            .iter()
            .map(|&[i, j, k]| {
                let dist = [pair_distance(i, j), pair_distance(j, k)];
                let (p1, p2, p3) = (P3::at(pos, i), P3::at(pos, j), P3::at(pos, k));
                let r = [p1.sub(p2).div(dist[0]), p3.sub(p2).div(dist[1])];
                let cos_theta = clip_to_one(r[0].dot(r[1]));
                // Not negative: the cosine is at most 1 in magnitude.
                let sin_theta_sq = fmadd(-cos_theta, cos_theta, 1.0);
                let r = r.map(|v| [v.x, v.y, v.z]);
                // As clang contracts RDKit's expressions on its arm64 wheels
                // (`fmadd` is a plain multiply-add elsewhere).
                let inverse = [1.0 / dist[0], 1.0 / dist[1]];
                let dcos = std::array::from_fn(|e| {
                    std::array::from_fn(|c| inverse[e] * fmadd(-cos_theta, r[e][c], r[1 - e][c]))
                });
                GradientGeometry {
                    dist,
                    r,
                    sin_theta: smax(sin_theta_sq.sqrt(), 1.0e-8),
                    theta: cos_theta.acos(),
                    dcos,
                }
            })
            .collect()
    }
}

impl RdkitMmffField {
    /// Whether the field has angle bends and stretch-bends to evaluate.
    pub(super) fn active_angle_terms(&self) -> (bool, bool) {
        (
            self.terms[1] && !self.angles.is_empty(),
            self.terms[2] && !self.stretch_bends.is_empty(),
        )
    }

    pub(super) fn angle_energy(&self, geometry: &[EnergyGeometry]) -> f64 {
        let mut res = 0.0;
        for (&(_, _, _, theta0, ka, linear), g) in self.angles.iter().zip(geometry) {
            let angle = fmadd(RAD2DEG, g.theta, -theta0);
            let cb = -0.006981317;
            let c2 = MDYNE_A_TO_KCAL_MOL * DEG2RAD * DEG2RAD;
            res += if linear {
                MDYNE_A_TO_KCAL_MOL * ka * (1.0 + g.cos_theta)
            } else {
                0.5 * c2 * ka * angle * angle * fmadd(cb, angle, 1.0)
            };
        }
        res
    }

    pub(super) fn angle_grad(&self, geometry: &[GradientGeometry], grad: &mut [f64]) {
        for (&(i, j, k, theta0, ka, linear), g) in self.angles.iter().zip(geometry) {
            let angle_term = fmadd(RAD2DEG, g.theta, -theta0);
            let cb = -0.006981317;
            let c2 = MDYNE_A_TO_KCAL_MOL * DEG2RAD * DEG2RAD;
            let de_dtheta = if linear {
                -MDYNE_A_TO_KCAL_MOL * ka * g.sin_theta
            } else {
                RAD2DEG * c2 * ka * angle_term * fmadd(1.5 * cb, angle_term, 1.0)
            };
            for d in 0..3 {
                grad[3 * i + d] += de_dtheta * g.dcos[0][d] / (-g.sin_theta);
            }
            for d in 0..3 {
                grad[3 * j + d] += de_dtheta * (-g.dcos[0][d] - g.dcos[1][d]) / (-g.sin_theta);
            }
            for d in 0..3 {
                grad[3 * k + d] += de_dtheta * g.dcos[1][d] / (-g.sin_theta);
            }
        }
    }

    pub(super) fn stbn_energy(&self, geometry: &[EnergyGeometry]) -> f64 {
        let mut total = 0.0;
        let places = &self.angle_atoms.of_stretch_bend;
        for (&(_, _, _, r1, r2, theta0, k1, k2), &place) in self.stretch_bends.iter().zip(places) {
            let g = &geometry[place];
            let delta_theta = fmadd(RAD2DEG, g.theta, -theta0);
            let factor = MDYNE_A_TO_KCAL_MOL * DEG2RAD * delta_theta;
            let e1 = factor * k1 * (g.dist[0] - r1);
            let e2 = factor * k2 * (g.dist[1] - r2);
            total += e1 + e2;
        }
        total
    }

    pub(super) fn stbn_grad(&self, geometry: &[GradientGeometry], grad: &mut [f64]) {
        let places = &self.angle_atoms.of_stretch_bend;
        for (&(i, j, k, rest1, rest2, theta0, fc1, fc2), &place) in
            self.stretch_bends.iter().zip(places)
        {
            let g = &geometry[place];
            let ([p12, p32], [dcos1, dcos2]) = (&g.r, &g.dcos);
            let (sin_theta, [dist1, dist2]) = (g.sin_theta, g.dist);
            let c5 = MDYNE_A_TO_KCAL_MOL * DEG2RAD;
            let angle_term = fmadd(RAD2DEG, g.theta, -theta0);
            let dist_term = RAD2DEG * fmadd(fc1, dist1 - rest1, fc2 * (dist2 - rest2));
            // As clang contracts RDKit's expressions on its arm64 wheels
            // (`fmadd` is a plain multiply-add elsewhere).
            for c in 0..3 {
                let first = fmadd(
                    p12[c] * fc1,
                    angle_term,
                    dcos1[c] / (-sin_theta) * dist_term,
                );
                grad[3 * i + c] = fmadd(c5, first, grad[3 * i + c]);
                let middle = fmadd(
                    fmadd(-p12[c], fc1, -(p32[c] * fc2)),
                    angle_term,
                    (-dcos1[c] - dcos2[c]) / (-sin_theta) * dist_term,
                );
                grad[3 * j + c] = fmadd(c5, middle, grad[3 * j + c]);
                let last = fmadd(
                    p32[c] * fc2,
                    angle_term,
                    dcos2[c] / (-sin_theta) * dist_term,
                );
                grad[3 * k + c] = fmadd(c5, last, grad[3 * k + c]);
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::AngleAtoms;

    #[test]
    fn stretch_bends_share_the_bend_angles_and_add_missing_ones() {
        let bend = |i, j, k| (i, j, k, 109.5, 1.0, false);
        let stretch_bend = |i, j, k| (i, j, k, 1.0, 1.0, 109.5, 0.1, 0.1);
        let angles = AngleAtoms::new(
            &[bend(0, 1, 2), bend(1, 2, 3)],
            &[
                stretch_bend(1, 2, 3),
                stretch_bend(2, 3, 4),
                stretch_bend(0, 1, 2),
                stretch_bend(2, 3, 4),
            ],
        );
        assert_eq!(angles.atoms, [[0, 1, 2], [1, 2, 3], [2, 3, 4]]);
        assert_eq!(angles.of_stretch_bend, [1, 2, 0, 2]);
    }
}
