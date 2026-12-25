//! Per-contribution energy and gradient terms of the UFF force field.

use super::*;

// ─── Contributions ───────────────────────────────────────────────────────────

#[derive(Clone, Copy, Debug)]
pub(super) struct AngleTerm {
    pub(super) i: usize,
    pub(super) j: usize,
    pub(super) k: usize,
    pub(super) theta0: f64,
    pub(super) ka: f64,
    pub(super) order: u32,
    pub(super) c0: f64,
    pub(super) c1: f64,
    pub(super) c2: f64,
}

impl AngleTerm {
    #[allow(clippy::too_many_arguments)]
    pub(super) fn new(
        i: usize,
        j: usize,
        k: usize,
        bo12: f64,
        bo23: f64,
        p1: &AtomicParams,
        p2: &AtomicParams,
        p3: &AtomicParams,
        order: u32,
    ) -> Self {
        let mut theta0 = p2.theta0;
        let mut order = order;
        if order >= 30 {
            match order {
                30 => theta0 = 150.0 / 180.0 * std::f64::consts::PI,
                35 => theta0 = 60.0 / 180.0 * std::f64::consts::PI,
                40 => theta0 = 135.0 / 180.0 * std::f64::consts::PI,
                45 => theta0 = 90.0 / 180.0 * std::f64::consts::PI,
                _ => {}
            }
            order = 0;
        }
        let ka = calc_angle_force_constant(theta0, bo12, bo23, p1, p2, p3);
        let (mut c0, mut c1, mut c2) = (0.0, 0.0, 0.0);
        if order == 0 {
            let sin_theta0 = theta0.sin();
            let cos_theta0 = theta0.cos();
            c2 = 1. / (4. * smax(sin_theta0 * sin_theta0, 1e-8));
            c1 = -4. * c2 * cos_theta0;
            c0 = c2 * (2. * cos_theta0 * cos_theta0 + 1.);
        }
        AngleTerm {
            i,
            j,
            k,
            theta0,
            ka,
            order,
            c0,
            c1,
            c2,
        }
    }

    pub(super) fn energy_term(&self, cos_theta: f64, sin_theta_sq: f64) -> f64 {
        let cos2_theta = cos_theta * cos_theta - sin_theta_sq;
        if self.order == 0 {
            self.c0 + self.c1 * cos_theta + self.c2 * cos2_theta
        } else {
            let res = match self.order {
                1 => -cos_theta,
                2 => cos2_theta,
                3 => cos_theta * (cos_theta * cos_theta - 3. * sin_theta_sq),
                4 => {
                    int_pow(cos_theta, 4) - 6. * cos_theta * cos_theta * sin_theta_sq
                        + sin_theta_sq * sin_theta_sq
                }
                _ => 0.0,
            };
            (1. - res) / (self.order * self.order) as f64
        }
    }

    pub(super) fn theta_deriv(&self, cos_theta: f64, sin_theta: f64) -> f64 {
        let sin2_theta = 2. * sin_theta * cos_theta;
        if self.order == 0 {
            -1. * self.ka * (self.c1 * sin_theta + 2. * self.c2 * sin2_theta)
        } else {
            let d = match self.order {
                1 => -sin_theta,
                2 => sin2_theta,
                3 => sin_theta * (3. - 4. * sin_theta * sin_theta),
                4 => cos_theta * sin_theta * (4. - 8. * sin_theta * sin_theta),
                _ => 0.0,
            };
            d * (self.ka / self.order as f64)
        }
    }

    pub(super) fn energy(&self, pos: &[f64], dpos: &[f64]) -> f64 {
        let dist1 = distance(dpos, self.i, self.j);
        let dist2 = distance(dpos, self.j, self.k);
        let p1 = P3::at(pos, self.i);
        let p2 = P3::at(pos, self.j);
        let p3 = P3::at(pos, self.k);
        let p12 = p1.sub(p2);
        let p32 = p3.sub(p2);
        let cos_theta = clip_to_one(p12.dot(p32) / (dist1 * dist2));
        let sin_theta_sq = 1. - cos_theta * cos_theta;
        let angle_term = self.energy_term(cos_theta, sin_theta_sq);
        let mut res = self.ka * angle_term;
        if self.order != 0 && self.order < 5 && cos_theta > ANGLE_CORRECTION_THRESHOLD {
            let theta = cos_theta.acos();
            res += (-20.0 * (theta - self.theta0 + 0.25)).exp();
        }
        res
    }

    pub(super) fn grad(&self, pos: &[f64], grad: &mut [f64]) {
        let dist = [distance(pos, self.i, self.j), distance(pos, self.j, self.k)];
        let p1 = P3::at(pos, self.i);
        let p2 = P3::at(pos, self.j);
        let p3 = P3::at(pos, self.k);
        let r = [p1.sub(p2).div(dist[0]), p3.sub(p2).div(dist[1])];
        let cos_theta = clip_to_one(r[0].dot(r[1]));
        let sin_theta_sq = 1.0 - cos_theta * cos_theta;
        let sin_theta = smax(sin_theta_sq.sqrt(), 1.0e-8);
        let mut de_dtheta = self.theta_deriv(cos_theta, sin_theta);
        if self.order != 0 && self.order < 5 && cos_theta > ANGLE_CORRECTION_THRESHOLD {
            let theta = cos_theta.acos();
            let corr = -20.0 * (-20.0 * (theta - self.theta0 + 0.25)).exp();
            de_dtheta += corr;
        }
        angle_bend_grad(
            &r, &dist, grad, self.i, self.j, self.k, de_dtheta, cos_theta, sin_theta,
        );
    }
}

/// `UFF::Utils::calcAngleBendGrad`.
#[allow(clippy::too_many_arguments)]
pub(super) fn angle_bend_grad(
    r: &[P3; 2],
    dist: &[f64; 2],
    grad: &mut [f64],
    i: usize,
    j: usize,
    k: usize,
    de_dtheta: f64,
    cos_theta: f64,
    sin_theta: f64,
) {
    let dcos = [
        1.0 / dist[0] * (r[1].x - cos_theta * r[0].x),
        1.0 / dist[0] * (r[1].y - cos_theta * r[0].y),
        1.0 / dist[0] * (r[1].z - cos_theta * r[0].z),
        1.0 / dist[1] * (r[0].x - cos_theta * r[1].x),
        1.0 / dist[1] * (r[0].y - cos_theta * r[1].y),
        1.0 / dist[1] * (r[0].z - cos_theta * r[1].z),
    ];
    let ms = -sin_theta;
    grad[3 * i] += de_dtheta * dcos[0] / ms;
    grad[3 * i + 1] += de_dtheta * dcos[1] / ms;
    grad[3 * i + 2] += de_dtheta * dcos[2] / ms;
    grad[3 * j] += de_dtheta * (-dcos[0] - dcos[3]) / ms;
    grad[3 * j + 1] += de_dtheta * (-dcos[1] - dcos[4]) / ms;
    grad[3 * j + 2] += de_dtheta * (-dcos[2] - dcos[5]) / ms;
    grad[3 * k] += de_dtheta * dcos[3] / ms;
    grad[3 * k + 1] += de_dtheta * dcos[4] / ms;
    grad[3 * k + 2] += de_dtheta * dcos[5] / ms;
}

#[derive(Clone, Copy, Debug)]
pub(super) struct TorsionTerm {
    pub(super) i: usize,
    pub(super) j: usize,
    pub(super) k: usize,
    pub(super) l: usize,
    pub(super) force_constant: f64,
    pub(super) order: u32,
    pub(super) cos_term: f64,
}

impl TorsionTerm {
    pub(super) fn energy(&self, pos: &[f64]) -> f64 {
        let p1 = P3::at(pos, self.i);
        let p2 = P3::at(pos, self.j);
        let p3 = P3::at(pos, self.k);
        let p4 = P3::at(pos, self.l);
        // UFF::Utils::calculateCosTorsion
        let r1 = p1.sub(p2);
        let r2 = p3.sub(p2);
        let r3 = p2.sub(p3);
        let r4 = p4.sub(p3);
        let t1 = r1.cross(r2);
        let t2 = r3.cross(r4);
        let d1 = t1.length();
        let d2 = t2.length();
        let cos_phi = if is_double_zero(d1) || is_double_zero(d2) {
            0.0
        } else {
            clip_to_one(t1.dot(t2) / (d1 * d2))
        };
        let sin_phi_sq = 1.0 - cos_phi * cos_phi;
        let cos_n_phi = match self.order {
            2 => 1.0 - 2.0 * sin_phi_sq,
            3 => cos_phi * (cos_phi * cos_phi - 3. * sin_phi_sq),
            6 => 1.0 + sin_phi_sq * (-32. * sin_phi_sq * sin_phi_sq + 48. * sin_phi_sq - 18.),
            _ => 0.0,
        };
        self.force_constant / 2.0 * (1. - self.cos_term * cos_n_phi)
    }

    pub(super) fn theta_deriv(&self, cos_theta: f64, sin_theta: f64) -> f64 {
        let sin_theta_sq = sin_theta * sin_theta;
        let res = match self.order {
            2 => 2.0 * sin_theta * cos_theta,
            3 => sin_theta * (3.0 - 4.0 * sin_theta_sq),
            6 => cos_theta * sin_theta * (32.0 * sin_theta_sq * (sin_theta_sq - 1.0) + 6.0),
            _ => 0.0,
        };
        res * (self.force_constant / 2.0 * self.cos_term * -1.0 * self.order as f64)
    }

    pub(super) fn grad(&self, pos: &[f64], grad: &mut [f64]) {
        let (i, j, k, l) = (self.i, self.j, self.k, self.l);
        let p1 = P3::at(pos, i);
        let p2 = P3::at(pos, j);
        let p3 = P3::at(pos, k);
        let p4 = P3::at(pos, l);
        // ForceFieldsHelper::computeDihedral
        let r0 = p1.sub(p2);
        let r1 = p3.sub(p2);
        let r2 = r1.neg();
        let r3 = p4.sub(p3);
        let mut t0 = r0.cross(r1);
        let d0 = smax(t0.length(), 1.0e-5);
        t0 = t0.div(d0);
        let mut t1 = r2.cross(r3);
        let d1 = smax(t1.length(), 1.0e-5);
        t1 = t1.div(d1);
        let dp = t0.dot(t1);
        let cos_phi = smax(-1.0, if 1.0 < dp { 1.0 } else { dp });
        let sin_phi_sq = 1.0 - cos_phi * cos_phi;
        let sin_phi = if sin_phi_sq > 0.0 {
            sin_phi_sq.sqrt()
        } else {
            0.0
        };
        let de_dphi = self.theta_deriv(cos_phi, sin_phi);
        let sin_term = de_dphi
            * (if is_double_zero(sin_phi) {
                1.0 / cos_phi
            } else {
                1.0 / sin_phi
            });
        let dc = [
            1.0 / d0 * (t1.x - cos_phi * t0.x),
            1.0 / d0 * (t1.y - cos_phi * t0.y),
            1.0 / d0 * (t1.z - cos_phi * t0.z),
            1.0 / d1 * (t0.x - cos_phi * t1.x),
            1.0 / d1 * (t0.y - cos_phi * t1.y),
            1.0 / d1 * (t0.z - cos_phi * t1.z),
        ];
        let r = [r0, r1, r2, r3];
        grad[3 * i] += sin_term * (dc[2] * r[1].y - dc[1] * r[1].z);
        grad[3 * i + 1] += sin_term * (dc[0] * r[1].z - dc[2] * r[1].x);
        grad[3 * i + 2] += sin_term * (dc[1] * r[1].x - dc[0] * r[1].y);
        grad[3 * j] += sin_term
            * (dc[1] * (r[1].z - r[0].z)
                + dc[2] * (r[0].y - r[1].y)
                + dc[4] * (-r[3].z)
                + dc[5] * (r[3].y));
        grad[3 * j + 1] += sin_term
            * (dc[0] * (r[0].z - r[1].z)
                + dc[2] * (r[1].x - r[0].x)
                + dc[3] * (r[3].z)
                + dc[5] * (-r[3].x));
        grad[3 * j + 2] += sin_term
            * (dc[0] * (r[1].y - r[0].y)
                + dc[1] * (r[0].x - r[1].x)
                + dc[3] * (-r[3].y)
                + dc[4] * (r[3].x));
        grad[3 * k] += sin_term
            * (dc[1] * (r[0].z)
                + dc[2] * (-r[0].y)
                + dc[4] * (r[3].z - r[2].z)
                + dc[5] * (r[2].y - r[3].y));
        grad[3 * k + 1] += sin_term
            * (dc[0] * (-r[0].z)
                + dc[2] * (r[0].x)
                + dc[3] * (r[2].z - r[3].z)
                + dc[5] * (r[3].x - r[2].x));
        grad[3 * k + 2] += sin_term
            * (dc[0] * (r[0].y)
                + dc[1] * (-r[0].x)
                + dc[3] * (r[3].y - r[2].y)
                + dc[4] * (r[2].x - r[3].x));
        grad[3 * l] += sin_term * (dc[4] * r[2].z - dc[5] * r[2].y);
        grad[3 * l + 1] += sin_term * (dc[5] * r[2].x - dc[3] * r[2].z);
        grad[3 * l + 2] += sin_term * (dc[3] * r[2].y - dc[4] * r[2].x);
    }
}

#[derive(Clone, Copy, Debug)]
pub(super) struct InversionTerm {
    pub(super) i: usize,
    pub(super) j: usize,
    pub(super) k: usize,
    pub(super) l: usize,
    pub(super) force_constant: f64,
    pub(super) c0: f64,
    pub(super) c1: f64,
    pub(super) c2: f64,
}

impl InversionTerm {
    pub(super) fn energy(&self, pos: &[f64]) -> f64 {
        let p1 = P3::at(pos, self.i);
        let p2 = P3::at(pos, self.j);
        let p3 = P3::at(pos, self.k);
        let p4 = P3::at(pos, self.l);
        // UFF::Utils::calculateCosY
        const ZERO_TOL: f64 = 1.0e-16;
        let r_ji = p1.sub(p2);
        let r_jk = p3.sub(p2);
        let r_jl = p4.sub(p2);
        let l2_ji = r_ji.dot(r_ji);
        let l2_jk = r_jk.dot(r_jk);
        let l2_jl = r_jl.dot(r_jl);
        let cos_y = if l2_ji < ZERO_TOL || l2_jk < ZERO_TOL || l2_jl < ZERO_TOL {
            0.0
        } else {
            let n = r_ji.cross(r_jk).div(l2_ji.sqrt() * l2_jk.sqrt());
            let l2n = n.dot(n);
            if l2n < ZERO_TOL {
                0.0
            } else {
                n.dot(r_jl) / (l2_jl.sqrt() * l2n.sqrt())
            }
        };
        let sin_y_sq = 1.0 - cos_y * cos_y;
        let sin_y = if sin_y_sq > 0.0 { sin_y_sq.sqrt() } else { 0.0 };
        let cos2w = 2.0 * sin_y * sin_y - 1.0;
        self.force_constant * (self.c0 + self.c1 * sin_y + self.c2 * cos2w)
    }

    pub(super) fn grad(&self, pos: &[f64], grad: &mut [f64]) {
        let p1 = P3::at(pos, self.i);
        let p2 = P3::at(pos, self.j);
        let p3 = P3::at(pos, self.k);
        let p4 = P3::at(pos, self.l);
        let mut r_ji = p1.sub(p2);
        let mut r_jk = p3.sub(p2);
        let mut r_jl = p4.sub(p2);
        let d_ji = r_ji.length();
        let d_jk = r_jk.length();
        let d_jl = r_jl.length();
        if is_double_zero(d_ji) || is_double_zero(d_jk) || is_double_zero(d_jl) {
            return;
        }
        r_ji = r_ji.div(d_ji);
        r_jk = r_jk.div(d_jk);
        r_jl = r_jl.div(d_jl);
        let mut n = r_ji.neg().cross(r_jk);
        n = n.div(n.length());
        let cos_y = clip_to_one(n.dot(r_jl));
        let sin_y_sq = 1.0 - cos_y * cos_y;
        let sin_y = smax(sin_y_sq.sqrt(), 1.0e-8);
        let cos_theta = clip_to_one(r_ji.dot(r_jk));
        let sin_theta_sq = 1.0 - cos_theta * cos_theta;
        let sin_theta = smax(sin_theta_sq.sqrt(), 1.0e-8);
        // RDKit corrected the sign of the C2 term in 2026.03.2 (issue #9229).
        let de_dw = -self.force_constant * (self.c1 * cos_y + 4.0 * self.c2 * cos_y * sin_y);
        let t1 = r_jl.cross(r_jk);
        let t2 = r_ji.cross(r_jl);
        let t3 = r_jk.cross(r_ji);
        let term1 = sin_y * sin_theta;
        let term2 = cos_y / (sin_y * sin_theta_sq);
        let tg1 = [
            (t1.x / term1 - (r_ji.x - r_jk.x * cos_theta) * term2) / d_ji,
            (t1.y / term1 - (r_ji.y - r_jk.y * cos_theta) * term2) / d_ji,
            (t1.z / term1 - (r_ji.z - r_jk.z * cos_theta) * term2) / d_ji,
        ];
        let tg3 = [
            (t2.x / term1 - (r_jk.x - r_ji.x * cos_theta) * term2) / d_jk,
            (t2.y / term1 - (r_jk.y - r_ji.y * cos_theta) * term2) / d_jk,
            (t2.z / term1 - (r_jk.z - r_ji.z * cos_theta) * term2) / d_jk,
        ];
        let tg4 = [
            (t3.x / term1 - r_jl.x * cos_y / sin_y) / d_jl,
            (t3.y / term1 - r_jl.y * cos_y / sin_y) / d_jl,
            (t3.z / term1 - r_jl.z * cos_y / sin_y) / d_jl,
        ];
        for d in 0..3 {
            grad[3 * self.i + d] += de_dw * tg1[d];
            grad[3 * self.j + d] += -de_dw * (tg1[d] + tg3[d] + tg4[d]);
            grad[3 * self.k + d] += de_dw * tg3[d];
            grad[3 * self.l + d] += de_dw * tg4[d];
        }
    }
}
