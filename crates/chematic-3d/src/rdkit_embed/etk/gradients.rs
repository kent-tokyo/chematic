//! Analytic gradients of the ETKDG force-field terms.

use super::*;

#[derive(Clone, Copy)]
pub(super) enum TorsionGradientMode {
    /// Follow the gradient expression and operation order in RDKit 2026.09.3.
    /// Cross-build bitwise equality is not guaranteed (RDKit fixed the sixth
    /// Fourier term of 2026.09.1, issue #8715, in 2026.09.2).
    Rdkit2026_09,
    /// Differentiate the sixth Fourier term in [`torsion_energy_m6`] exactly.
    Corrected,
}

#[cfg(test)]
pub(super) fn torsion_gradients(terms: &[Torsion], pos: &[f64], grad: &mut [f64]) {
    torsion_gradients_with_mode(terms, pos, grad, TorsionGradientMode::Rdkit2026_09);
}

pub(super) fn torsion_gradients_with_mode(
    terms: &[Torsion],
    pos: &[f64],
    grad: &mut [f64],
    mode: TorsionGradientMode,
) {
    for term in terms {
        let [ip, jp, kp, lp] = term.idx.map(|i| pt(pos, i));
        let r = [sub(ip, jp), sub(kp, jp), sub(jp, kp), sub(lp, kp)];
        let mut tt = [cross(r[0], r[1]), cross(r[2], r[3])];
        let d = [length(tt[0]), length(tt[1])];
        if is_double_zero(d[0]) || is_double_zero(d[1]) {
            continue;
        }
        tt[0] = div(tt[0], d[0]);
        tt[1] = div(tt[1], d[1]);
        let cos_phi = dot(tt[0], tt[1]).clamp(-1.0, 1.0);
        let sin_phi = fmadd(-cos_phi, cos_phi, 1.0).max(0.0).sqrt();
        let c2 = cos_phi * cos_phi;
        let c3 = cos_phi * c2;
        let c4 = cos_phi * c3;
        let c5 = cos_phi * c4;
        let fc = &term.fc;
        let signs = term.signs.map(f64::from);
        // The products and differences as clang contracts them on RDKit's
        // arm64 wheels (`fmadd` is a plain multiply-add elsewhere).
        let mut common = fmadd(
            -fc[0] * signs[0],
            sin_phi,
            -(2.0 * fc[1] * signs[1] * (2.0 * cos_phi * sin_phi)),
        );
        common = fmadd(
            -(3.0 * fc[2] * signs[2]),
            fmadd(4.0 * c2, sin_phi, -sin_phi),
            common,
        );
        common = fmadd(
            -(4.0 * fc[3] * signs[3]),
            fmadd(8.0 * c3, sin_phi, -(4.0 * cos_phi * sin_phi)),
            common,
        );
        common = fmadd(
            -(5.0 * fc[4] * signs[4]),
            fmadd(16.0 * c4, sin_phi, -(12.0 * c2 * sin_phi)) + sin_phi,
            common,
        );
        let sin_term = match mode {
            TorsionGradientMode::Rdkit2026_09 => {
                // RDKit 2026.09.3 `TorsionAngleContribs::getGrad`, in its
                // evaluation order: the sixfold term multiplies sin(phi)
                // inside the bracket and the result is scaled by the
                // reciprocal of sin(phi) (or cos(phi)).
                let de_dphi = fmadd(
                    -(6.0 * fc[5] * signs[5]),
                    fmadd(
                        6.0 * cos_phi,
                        sin_phi,
                        fmadd(32.0 * c5, sin_phi, -(32.0 * c3 * sin_phi)),
                    ),
                    common,
                );
                -de_dphi
                    * (if is_double_zero(sin_phi) {
                        1.0 / cos_phi
                    } else {
                        1.0 / sin_phi
                    })
            }
            TorsionGradientMode::Corrected => {
                let sixth = fc[5] * signs[5] * (32.0 * c5 - 32.0 * c3 + 6.0 * cos_phi);
                let de_dphi = common - 6.0 * sixth * sin_phi;
                let divisor = if is_double_zero(sin_phi) {
                    cos_phi
                } else {
                    sin_phi
                };
                -de_dphi / divisor
            }
        };
        torsion_grad(&r, &tt, &d, term.idx, grad, sin_term, cos_phi);
    }
}

// Differentiate the plane normal using an orthogonal projection. Unlike the
// generic angular formula, this avoids subtracting nearly equal 1/sin(theta)^2
// terms when the first two bonds are almost collinear.
pub(super) fn near_linear_inversion_gradient(
    term: &Inversion,
    a: P3,
    b: P3,
    w: P3,
    grad: &mut [f64],
) -> bool {
    let normal = cross(a, b);
    let normal_sq = len_sq(normal);
    let w_sq = len_sq(w);
    if normal_sq <= 1e-24 || w_sq <= 1e-20 {
        return false;
    }
    let denominator = (normal_sq * w_sq).sqrt();
    let projection = dot(normal, w) / normal_sq;
    let cosine = (dot(normal, w) / denominator).clamp(-1.0, 1.0);
    let sin_y = length(cross(normal, w)) / denominator;
    if sin_y < 1e-8 || !sin_y.is_finite() {
        return false;
    }
    let perpendicular = std::array::from_fn(|i| w[i] - projection * normal[i]);
    let first = div(cross(b, perpendicular), denominator);
    let third = div(cross(perpendicular, a), denominator);
    let fourth = std::array::from_fn(|i| normal[i] / denominator - cosine * w[i] / w_sq);
    let factor = -term.force_constant * (term.c1 + 4.0 * term.c2 * sin_y) * cosine / sin_y;
    apply_inversion_gradient(term.idx, grad, factor, first, third, fourth);
    true
}

pub(super) fn inversion_gradients(
    terms: &[Inversion],
    pos: &[f64],
    grad: &mut [f64],
    corrected: bool,
) {
    for term in terms {
        let [p1, p2, p3, p4] = term.idx.map(|i| pt(pos, i));
        let mut rji = sub(p1, p2);
        let mut rjk = sub(p3, p2);
        let mut rjl = sub(p4, p2);
        if corrected {
            let normal_sq = len_sq(cross(rji, rjk));
            let product_sq = len_sq(rji) * len_sq(rjk);
            if product_sq > 0.0
                && normal_sq >= 1e-16 * product_sq
                && normal_sq < 1e-4 * product_sq
                && near_linear_inversion_gradient(term, rji, rjk, rjl, grad)
            {
                continue;
            }
        }
        let dji = length(rji);
        let djk = length(rjk);
        let djl = length(rjl);
        if is_double_zero(dji) || is_double_zero(djk) || is_double_zero(djl) {
            continue;
        }
        rji = normalize(rji);
        rjk = normalize(rjk);
        rjl = normalize(rjl);
        let normal = normalize(cross([-rji[0], -rji[1], -rji[2]], rjk));
        let cos_y = dot(normal, rjl).clamp(-1.0, 1.0);
        let sin_y = f64::max(fmadd(-cos_y, cos_y, 1.0).sqrt(), 1.0e-8);
        let cos_theta = dot(rji, rjk).clamp(-1.0, 1.0);
        let sin_theta_sq = fmadd(-cos_theta, cos_theta, 1.0);
        let sin_theta = f64::max(sin_theta_sq.sqrt(), 1.0e-8);
        // RDKit 2026.09.3 adds the C2 term; every ETKDG inversion has C2 = 0.
        let de_dw = -term.force_constant * fmadd(term.c1, cos_y, 4.0 * term.c2 * cos_y * sin_y);
        let vectors = [cross(rjl, rjk), cross(rji, rjl), cross(rjk, rji)];
        let term1 = sin_y * sin_theta;
        let term2 = cos_y / (sin_y * sin_theta_sq);
        let tg1 = std::array::from_fn(|k| {
            fmadd(
                -fmadd(-rjk[k], cos_theta, rji[k]),
                term2,
                vectors[0][k] / term1,
            ) / dji
        });
        let tg3 = std::array::from_fn(|k| {
            fmadd(
                -fmadd(-rji[k], cos_theta, rjk[k]),
                term2,
                vectors[1][k] / term1,
            ) / djk
        });
        let tg4 = std::array::from_fn(|k| (vectors[2][k] / term1 - rjl[k] * cos_y / sin_y) / djl);
        apply_inversion_gradient(term.idx, grad, de_dw, tg1, tg3, tg4);
    }
}

pub(super) fn apply_inversion_gradient(
    idx: [usize; 4],
    grad: &mut [f64],
    factor: f64,
    first: P3,
    third: P3,
    fourth: P3,
) {
    for k in 0..3 {
        let g = |a: usize| 3 * idx[a] + k;
        grad[g(0)] = fmadd(factor, first[k], grad[g(0)]);
        grad[g(1)] = fmadd(-factor, first[k] + third[k] + fourth[k], grad[g(1)]);
        grad[g(2)] = fmadd(factor, third[k], grad[g(2)]);
        grad[g(3)] = fmadd(factor, fourth[k], grad[g(3)]);
    }
}

pub(super) fn distance_gradients(terms: &[DistC], pos: &[f64], grad: &mut [f64]) {
    for term in terms {
        let squared_distance = ff_distance2(pos, term.i, term.j);
        let (distance, target) = if squared_distance < term.min_len * term.min_len {
            (squared_distance.sqrt(), term.min_len)
        } else if squared_distance > term.max_len * term.max_len {
            (squared_distance.sqrt(), term.max_len)
        } else {
            continue;
        };
        let prefactor = (distance - target) * term.fc / f64::max(1.0e-8, distance);
        for k in 0..3 {
            let value = prefactor * (pos[3 * term.i + k] - pos[3 * term.j + k]);
            grad[3 * term.i + k] += value;
            grad[3 * term.j + k] -= value;
        }
    }
}

/// `ForceField::distance2`: summed coordinate by coordinate (`res += d * d`,
/// fused on RDKit's arm64 wheels). RDKit takes the pair in ascending index
/// order, which only changes the sign of the squared differences.
#[inline]
pub(super) fn ff_distance2(pos: &[f64], i: usize, j: usize) -> f64 {
    let d = sub(pt(pos, i), pt(pos, j));
    fmadd(d[2], d[2], fmadd(d[1], d[1], d[0] * d[0]))
}

/// `ForceField::distance`.
pub(super) fn ff_distance(pos: &[f64], i: usize, j: usize) -> f64 {
    ff_distance2(pos, i, j).sqrt()
}

/// `MMFF::EleContrib::getGrad` with `dielModel` 1 (CONSTANT) and no 1-4
/// scaling.
pub(super) fn electrostatic_gradients(terms: &[EleC], pos: &[f64], grad: &mut [f64]) {
    for term in terms {
        let dist = ff_distance(pos, term.i, term.j);
        let mut corr_dist = dist + 0.05;
        corr_dist *= corr_dist;
        let de_dr = -332.0716 * 1.0 * term.charge_term / corr_dist * 1.0;
        for k in 0..3 {
            let value = if dist > 0.0 {
                de_dr * (pos[3 * term.i + k] - pos[3 * term.j + k]) / dist
            } else {
                0.02
            };
            grad[3 * term.i + k] += value;
            grad[3 * term.j + k] -= value;
        }
    }
}

pub(in crate::rdkit_embed) fn linear_angle_value(
    points: [[f64; 3]; 3],
    force_constant: f64,
) -> (f64, [f64; 9]) {
    let pos: [f64; 9] = std::array::from_fn(|i| points[i / 3][i % 3]);
    let term = AngleC {
        idx: [0, 1, 2],
        min_angle: 179.0,
        max_angle: 180.0,
        fc: force_constant,
    };
    let deviation = angle_term(angle_deg(&pos, term.idx), &term);
    let energy = term.fc * deviation * deviation;
    let mut grad = [0.0; 9];
    angle_gradients(&[term], &pos, &mut grad);
    (energy, grad)
}

pub(super) fn angle_gradients(terms: &[AngleC], pos: &[f64], grad: &mut [f64]) {
    for term in terms {
        let [p1, p2, p3] = term.idx.map(|i| pt(pos, i));
        let r = [sub(p1, p2), sub(p3, p2)];
        let lengths = [
            f64::max(1.0e-5, len_sq(r[0])),
            f64::max(1.0e-5, len_sq(r[1])),
        ];
        let cosine = (dot(r[0], r[1]) / (lengths[0] * lengths[1]).sqrt()).clamp(-1.0, 1.0);
        let de_dtheta = 2.0 * RAD2DEG * term.fc * angle_term(RAD2DEG * cosine.acos(), term);
        let normal = cross(r[1], r[0]);
        let prefactor = de_dtheta / f64::max(1.0e-5, length(normal));
        let scales = [-prefactor / lengths[0], prefactor / lengths[1]];
        let d0 = cross(r[0], normal).map(|value| value * scales[0]);
        let d2 = cross(r[1], normal).map(|value| value * scales[1]);
        let d1 = [-d0[0] - d2[0], -d0[1] - d2[1], -d0[2] - d2[2]];
        for (atom, delta) in term.idx.iter().zip([d0, d1, d2]) {
            grad[3 * atom] += delta[0];
            grad[3 * atom + 1] += delta[1];
            grad[3 * atom + 2] += delta[2];
        }
    }
}

pub(super) fn angle_deg(pos: &[f64], idx: [usize; 3]) -> f64 {
    let [p1, p2, p3] = idx.map(|i| pt(pos, i));
    let r = [sub(p1, p2), sub(p3, p2)];
    let rl = [
        f64::max(1.0e-5, len_sq(r[0])),
        f64::max(1.0e-5, len_sq(r[1])),
    ];
    let cos_t = (dot(r[0], r[1]) / (rl[0] * rl[1]).sqrt()).clamp(-1.0, 1.0);
    RAD2DEG * cos_t.acos()
}

pub(super) fn angle_term(angle: f64, c: &AngleC) -> f64 {
    if angle < c.min_angle {
        angle - c.min_angle
    } else if angle > c.max_angle {
        angle - c.max_angle
    } else {
        0.0
    }
}
