#![allow(dead_code)]

type P3 = [f64;3];

fn pt(pos: &[f64], i: usize) -> P3 {
    [pos[3 * i], pos[3 * i + 1], pos[3 * i + 2]]
}

fn sub(a: P3, b: P3) -> P3 {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

fn cross(a: P3, b: P3) -> P3 {
    [
        a[1] * b[2] - a[2] * b[1],
        -a[0] * b[2] + a[2] * b[0],
        a[0] * b[1] - a[1] * b[0],
    ]
}

fn dot(a: P3, b: P3) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

fn len_sq(a: P3) -> f64 {
    a[0] * a[0] + a[1] * a[1] + a[2] * a[2]
}

fn length(a: P3) -> f64 {
    len_sq(a).sqrt()
}

fn div(a: P3, s: f64) -> P3 {
    [a[0] / s, a[1] / s, a[2] / s]
}

fn is_double_zero(x: f64) -> bool {
    x < 1.0e-10 && x > -1.0e-10
}

struct Torsion {
    idx: [usize; 4],
    fc: [f64; 6],
    signs: [i32; 6],
}

#[derive(Clone, Copy)]
enum TorsionGradientMode {
    /// Follow the gradient expression and operation order in RDKit 2026.09.3.
    /// Cross-build bitwise equality is not guaranteed (RDKit fixed the sixth
    /// Fourier term of 2026.09.1, issue #8715, in 2026.09.2).
    Rdkit2026_09,
    /// Differentiate the sixth Fourier term in [`torsion_energy_m6`] exactly.
    Corrected,
}

fn torsion_cos_phi(i: P3, j: P3, k: P3, l: P3) -> f64 {
    let r1 = sub(i, j);
    let r2 = sub(k, j);
    let r3 = sub(j, k);
    let r4 = sub(l, k);
    let fused_cross = |a: P3, b: P3| -> P3 {
        [a[1].mul_add(b[2], -(a[2] * b[1])),
         (-a[0]).mul_add(b[2], a[2] * b[0]),
         a[0].mul_add(b[1], -(a[1] * b[0]))]
    };
    let fused_dot = |a: P3, b: P3| -> f64 {
        a[2].mul_add(b[2], a[0].mul_add(b[0], a[1] * b[1]))
    };
    let t1 = fused_cross(r1, r2);
    let t2 = fused_cross(r3, r4);
    let t1_len = fused_dot(t1, t1).sqrt();
    let t2_len = fused_dot(t2, t2).sqrt();
    if is_double_zero(t1_len) || is_double_zero(t2_len) {
        return 0.0;
    }
    (fused_dot(t1, t2) / (t1_len * t2_len)).clamp(-1.0, 1.0)
}

fn torsion_energy_m6(fc: &[f64; 6], s: &[i32; 6], cos_phi: f64) -> f64 {
    let c2 = cos_phi * cos_phi;
    let c3 = cos_phi * c2;
    let c4 = cos_phi * c3;
    let c5 = cos_phi * c4;
    let c6 = cos_phi * c5;
    let cos2 = c2.mul_add(2.0, -1.0);
    let cos3 = c3.mul_add(4.0, -3.0 * cos_phi);
    let cos4 = c4.mul_add(8.0, -8.0 * c2) + 1.0;
    let cos5 = cos_phi.mul_add(5.0, c5.mul_add(16.0, -20.0 * c3));
    let cos6 = c2.mul_add(18.0, c6.mul_add(32.0, -48.0 * c4)) - 1.0;
    let mut sum = fc[0].mul_add(f64::from(s[0]).mul_add(cos_phi, 1.0), fc[1] * f64::from(s[1]).mul_add(cos2, 1.0));
    for (n, c) in [(2, cos3), (3, cos4), (4, cos5), (5, cos6)] {
        sum = fc[n].mul_add(f64::from(s[n]).mul_add(c, 1.0), sum);
    }
    sum
}

fn torsion_gradients_with_mode(
    terms: &[Torsion],
    pos: &[f64],
    grad: &mut [f64],
    mode: TorsionGradientMode,
) {
    for term in terms {
        let [ip, jp, kp, lp] = term.idx.map(|i| pt(pos, i));
        let r = [sub(ip, jp), sub(kp, jp), sub(jp, kp), sub(lp, kp)];
        let fused_cross = |a: P3, b: P3| -> P3 {
            [a[1].mul_add(b[2], -(a[2] * b[1])),
             (-a[0]).mul_add(b[2], a[2] * b[0]),
             a[0].mul_add(b[1], -(a[1] * b[0]))]
        };
        let fused_dot = |a: P3, b: P3| -> f64 {
            a[2].mul_add(b[2], a[0].mul_add(b[0], a[1] * b[1]))
        };
        let mut tt = [fused_cross(r[0], r[1]), fused_cross(r[2], r[3])];
        let d = [fused_dot(tt[0], tt[0]).sqrt(), fused_dot(tt[1], tt[1]).sqrt()];
        if is_double_zero(d[0]) || is_double_zero(d[1]) {
            continue;
        }
        tt[0] = div(tt[0], d[0]);
        tt[1] = div(tt[1], d[1]);
        let cos_phi = fused_dot(tt[0], tt[1]).clamp(-1.0, 1.0);
        let sin_phi = (-cos_phi).mul_add(cos_phi, 1.0).max(0.0).sqrt();
        let c2 = cos_phi * cos_phi;
        let c3 = cos_phi * c2;
        let c4 = cos_phi * c3;
        let c5 = cos_phi * c4;
        let fc = &term.fc;
        let signs = term.signs.map(f64::from);
        let common = -fc[0] * signs[0] * sin_phi
            - 2.0 * fc[1] * signs[1] * (2.0 * cos_phi * sin_phi)
            - 3.0 * fc[2] * signs[2] * (4.0 * c2 * sin_phi - sin_phi)
            - 4.0 * fc[3] * signs[3] * (8.0 * c3 * sin_phi - 4.0 * cos_phi * sin_phi)
            - 5.0 * fc[4] * signs[4] * (16.0 * c4 * sin_phi - 12.0 * c2 * sin_phi + sin_phi);
        let sin_term = match mode {
            TorsionGradientMode::Rdkit2026_09 => {
                // RDKit 2026.09.3 `TorsionAngleContribs::getGrad`, in its
                // evaluation order: the sixfold term multiplies sin(phi)
                // inside the bracket and the result is scaled by the
                // reciprocal of sin(phi) (or cos(phi)).
                let mut de_dphi = (-fc[0] * signs[0]).mul_add(sin_phi,
                    ((-2.0 * fc[1]) * signs[1]) * ((cos_phi + cos_phi) * sin_phi));
                let third = (4.0 * c2).mul_add(sin_phi, -sin_phi);
                de_dphi = ((-3.0 * fc[2]) * signs[2]).mul_add(third, de_dphi);
                let fourth = (8.0 * c3).mul_add(sin_phi, (-4.0 * cos_phi) * sin_phi);
                de_dphi = ((-4.0 * fc[3]) * signs[3]).mul_add(fourth, de_dphi);
                let fifth = (16.0 * c4).mul_add(sin_phi, (-12.0 * c2) * sin_phi) + sin_phi;
                de_dphi = ((-5.0 * fc[4]) * signs[4]).mul_add(fifth, de_dphi);
                let sixth = (6.0 * cos_phi).mul_add(sin_phi,
                    (32.0 * c5).mul_add(sin_phi, (-32.0 * c3) * sin_phi));
                de_dphi = ((-6.0 * fc[5]) * signs[5]).mul_add(sixth, de_dphi);
                (-1.0 / if is_double_zero(sin_phi) { cos_phi } else { sin_phi }) * de_dphi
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

fn torsion_grad(
    r: &[P3; 4],
    t: &[P3; 2],
    d: &[f64; 2],
    idx: [usize; 4],
    grad: &mut [f64],
    sin_term: f64,
    cos_phi: f64,
) {
    let dc = [
        (1.0 / d[0]) * (-cos_phi).mul_add(t[0][0], t[1][0]),
        (1.0 / d[0]) * (-cos_phi).mul_add(t[0][1], t[1][1]),
        (1.0 / d[0]) * (-cos_phi).mul_add(t[0][2], t[1][2]),
        (1.0 / d[1]) * (-cos_phi).mul_add(t[1][0], t[0][0]),
        (1.0 / d[1]) * (-cos_phi).mul_add(t[1][1], t[0][1]),
        (1.0 / d[1]) * (-cos_phi).mul_add(t[1][2], t[0][2]),
    ];
    let g = |k: usize, c: usize| 3 * idx[k] + c;
    let add = |grad: &mut [f64], k, c, v| { let i = g(k,c); grad[i] = sin_term.mul_add(v, grad[i]); };
    add(grad, 0, 0, dc[2].mul_add(r[1][1], -(dc[1] * r[1][2])));
    add(grad, 0, 1, dc[0].mul_add(r[1][2], -(dc[2] * r[1][0])));
    add(grad, 0, 2, dc[1].mul_add(r[1][0], -(dc[0] * r[1][1])));
    add(grad, 1, 0, dc[5].mul_add(r[3][1], (-dc[4]).mul_add(r[3][2], dc[1].mul_add(r[1][2] - r[0][2], dc[2] * (r[0][1] - r[1][1])))));
    add(grad, 1, 1, (-dc[5]).mul_add(r[3][0], dc[3].mul_add(r[3][2], dc[0].mul_add(r[0][2] - r[1][2], dc[2] * (r[1][0] - r[0][0])))));
    add(grad, 1, 2, dc[4].mul_add(r[3][0], (-dc[3]).mul_add(r[3][1], dc[0].mul_add(r[1][1] - r[0][1], dc[1] * (r[0][0] - r[1][0])))));
    add(grad, 2, 0, dc[5].mul_add(r[2][1] - r[3][1], dc[4].mul_add(r[3][2] - r[2][2], dc[1].mul_add(r[0][2], -(dc[2] * r[0][1])))));
    add(grad, 2, 1, dc[5].mul_add(r[3][0] - r[2][0], dc[3].mul_add(r[2][2] - r[3][2], dc[0].mul_add(-r[0][2], dc[2] * r[0][0]))));
    add(grad, 2, 2, dc[4].mul_add(r[2][0] - r[3][0], dc[3].mul_add(r[3][1] - r[2][1], dc[0].mul_add(r[0][1], -(dc[1] * r[0][0])))));
    add(grad, 3, 0, dc[4].mul_add(r[2][2], -(dc[5] * r[2][1])));
    add(grad, 3, 1, dc[5].mul_add(r[2][0], -(dc[3] * r[2][2])));
    add(grad, 3, 2, dc[3].mul_add(r[2][1], -(dc[4] * r[2][0])));
}

#[no_mangle]
pub unsafe extern "C" fn evaluate(pos: *const f64, npos: usize, inds: *const usize, fc: *const f64, signs: *const i32, nterms: usize, grad: *mut f64) -> f64 {
    let p = std::slice::from_raw_parts(pos, npos);
    let ii = std::slice::from_raw_parts(inds, 4*nterms);
    let ff = std::slice::from_raw_parts(fc, 6*nterms);
    let ss = std::slice::from_raw_parts(signs, 6*nterms);
    let g = std::slice::from_raw_parts_mut(grad, npos);
    g.fill(0.0);
    let terms: Vec<Torsion> = (0..nterms).map(|n| Torsion{idx: ii[4*n..4*n+4].try_into().unwrap(),fc: ff[6*n..6*n+6].try_into().unwrap(),signs:ss[6*n..6*n+6].try_into().unwrap()}).collect();
    let mut acc=0.0;
    for t in &terms {let [a,b,c,d]=t.idx.map(|i|pt(p,i)); acc+=torsion_energy_m6(&t.fc,&t.signs,torsion_cos_phi(a,b,c,d));}
    torsion_gradients_with_mode(&terms,p,g,TorsionGradientMode::Rdkit2026_09);
    acc
}
mod bfgs {
//! RDKit's BFGS minimizer (`Code/Numerics/Optimizer/BFGSOpt.h`) and the
//! gradient scaling of `ForceFieldsHelper::calcGradient`, shared by the
//! RDKit-exact force fields ([`crate::rdkit_mmff`], [`crate::rdkit_uff`]) and
//! usable by any other port of an RDKit minimization (e.g. ETKDG's
//! distance-geometry and 3D force fields).

/// `std::max(a, b)`: `b` only when `a < b`.
fn smax(a: f64, b: f64) -> f64 {
    if a < b { b } else { a }
}

/// `ForceFieldsHelper::calcGradient`'s scaling of a freshly computed raw
/// gradient: multiply by 0.1, then, if any component still exceeds 10 in
/// magnitude, keep halving the scale until it does not and apply it again.
/// Returns the final scale factor (the value `calcGradient` returns).
pub fn scale_gradient(grad: &mut [f64]) -> f64 {
    let mut max_grad = -1e8_f64;
    let mut grad_scale = 0.1;
    for g in grad.iter_mut() {
        *g *= grad_scale;
        if g.abs() > max_grad {
            max_grad = g.abs();
        }
    }
    if max_grad > 10.0 {
        while max_grad * grad_scale > 10.0 {
            grad_scale *= 0.5;
        }
        for g in grad.iter_mut() {
            *g *= grad_scale;
        }
    }
    grad_scale
}

/// RDKit 2026.09.3 `BFGSOpt::minimize` (Numerical Recipes `dfpmin`)
/// with `BFGSOpt::linearSearch`. Floating-point and platform differences can
/// still affect the minimization trajectory.
///
/// * `pos`: flat coordinates (`3 * n_atoms`), updated in place.
/// * `grad_tol`: RDKit's `forceTol` (`ForceField::minimize` default 1e-4).
/// * `max_its`: maximum iterations (`maxIts`).
/// * `func`: energy at a position.
/// * `grad_fn`: fills the gradient at a position and returns the scale
///   applied to it. `ForceField::minimize` passes RDKit's
///   `ForceFieldsHelper::calcGradient`, i.e. the raw gradient followed by
///   [`scale_gradient`]; the returned scale feeds the convergence test.
///
/// Returns RDKit's status: 0 converged, 1 `max_its` reached, -1 when the
/// line search fails (RDKit throws "bad direction in linearSearch" there).
///
/// `ForceField::minimize(maxIts, forceTol, energyTol)` is this call with
/// `grad_fn = |p, g| { g.fill(0.0); raw_grad(p, g); scale_gradient(g) }`,
/// after RDKit's early return of 0 when the force field has no
/// contributions. (`energyTol` is unused by RDKit's BFGS.)
pub fn bfgs_minimize(
    pos: &mut [f64],
    grad_tol: f64,
    max_its: u32,
    func: impl Fn(&[f64]) -> f64,
    grad_fn: impl Fn(&[f64], &mut [f64]) -> f64,
) -> i32 {
    bfgs_minimize_detailed(pos, grad_tol, max_its, func, grad_fn).status
}

/// Outcome of [`bfgs_minimize_detailed`].
#[derive(Clone, Debug, PartialEq)]
pub struct BfgsOutcome {
    /// RDKit's status: 0 converged, 1 `max_its` reached, -1 line-search
    /// failure.
    pub status: i32,
    /// The point of the last energy evaluation when it is not the returned
    /// position. RDKit's `ForceField` caches interatomic distances per
    /// evaluation and its `calcEnergy()` (no positions argument) reuses that
    /// cache, so after such a minimization RDKit's reported energy takes
    /// its distances from this point and everything else from the final
    /// position. This happens only when the last line search gives up
    /// (step below `MOVETOL`): RDKit then restores the previous point and
    /// reports convergence.
    pub stale_distance_point: Option<Vec<f64>>,
}

/// [`bfgs_minimize`], also reporting whether RDKit's distance cache is
/// stale afterwards (see [`BfgsOutcome::stale_distance_point`]).
pub fn bfgs_minimize_detailed(
    pos: &mut [f64],
    grad_tol: f64,
    max_its: u32,
    func: impl Fn(&[f64]) -> f64,
    grad_fn: impl Fn(&[f64], &mut [f64]) -> f64,
) -> BfgsOutcome {
    bfgs_minimize_detailed_with_cached_energy(pos, grad_tol, max_its, func, grad_fn).outcome
}

/// A cooperative optimization either finishes normally or is interrupted.
/// On interruption `pos` remains the most recent accepted position. The
/// initial energy is `None` if cancellation happened before it was evaluated.
#[derive(Clone, Debug, PartialEq)]
pub enum BfgsInterruptibleOutcome {
    Finished(BfgsOutcome),
    Interrupted {
        completed_iterations: u32,
        energy_at_position: Option<f64>,
    },
}

/// Run BFGS while polling `should_cancel` between evaluations and iterations.
/// An individual energy or gradient evaluation cannot itself be interrupted.
/// With a callback that always returns false this follows the ordinary path.
pub fn bfgs_minimize_interruptible(
    pos: &mut [f64],
    grad_tol: f64,
    max_its: u32,
    func: impl Fn(&[f64]) -> f64,
    grad_fn: impl Fn(&[f64], &mut [f64]) -> f64,
    mut should_cancel: impl FnMut() -> bool,
) -> BfgsInterruptibleOutcome {
    match bfgs_minimize_controlled(pos, grad_tol, max_its, func, grad_fn, &mut should_cancel) {
        BfgsExecution::Complete(result) => BfgsInterruptibleOutcome::Finished(result.outcome),
        BfgsExecution::Interrupted {
            completed_iterations,
            energy_at_position,
        } => BfgsInterruptibleOutcome::Interrupted {
            completed_iterations,
            energy_at_position,
        },
    }
}

pub(crate) enum BfgsExecution {
    Complete(BfgsCachedOutcome),
    Interrupted {
        completed_iterations: u32,
        energy_at_position: Option<f64>,
    },
}

pub(crate) struct BfgsCachedOutcome {
    pub outcome: BfgsOutcome,
    /// Energy already evaluated at the returned position. This is unavailable
    /// only when RDKit restores the previous position while retaining its last
    /// trial-point distance cache.
    pub energy_at_returned_position: Option<f64>,
    /// Number of completed BFGS iterations.
    pub iterations: u32,
    /// RDKit's normalized gradient convergence test at the returned point.
    ///
    /// This is unavailable when convergence is detected from a tiny position
    /// change before RDKit evaluates the gradient at the new point.
    pub final_gradient_test: Option<f64>,
}

fn gradient_test(pos: &[f64], energy: f64, grad: &[f64], grad_scale: f64) -> f64 {
    let term = smax(energy.abs() * grad_scale, 1.0);
    pos.iter()
        .zip(grad)
        .fold(0.0_f64, |test, (&coordinate, &component)| {
            smax(test, component.abs() * smax(coordinate.abs(), 1.0) / term)
        })
}

/// Match RDKit's reduction order while replacing the previous gradient by
/// its change for the inverse-Hessian update.
fn gradient_test_and_delta(
    pos: &[f64],
    energy: f64,
    grad: &[f64],
    old_grad: &mut [f64],
    grad_scale: f64,
) -> f64 {
    let mut test = 0.0;
    let term = smax(energy.abs() * grad_scale, 1.0);
    for i in 0..pos.len() {
        let temp = grad[i].abs() * smax(pos[i].abs(), 1.0);
        test = smax(test, temp);
        old_grad[i] = grad[i] - old_grad[i];
    }
    test / term
}

pub(crate) fn bfgs_minimize_detailed_with_cached_energy(
    pos: &mut [f64],
    grad_tol: f64,
    max_its: u32,
    func: impl Fn(&[f64]) -> f64,
    grad_fn: impl Fn(&[f64], &mut [f64]) -> f64,
) -> BfgsCachedOutcome {
    match bfgs_minimize_controlled(pos, grad_tol, max_its, func, grad_fn, &mut || false) {
        BfgsExecution::Complete(result) => result,
        BfgsExecution::Interrupted { .. } => unreachable!("disabled cancellation"),
    }
}

pub(crate) fn bfgs_minimize_controlled(
    pos: &mut [f64],
    grad_tol: f64,
    max_its: u32,
    func: impl Fn(&[f64]) -> f64,
    grad_fn: impl Fn(&[f64], &mut [f64]) -> f64,
    should_cancel: &mut impl FnMut() -> bool,
) -> BfgsExecution {
    let done = |status: i32, stale: Option<Vec<f64>>, energy, iterations, final_gradient_test| {
        BfgsExecution::Complete(BfgsCachedOutcome {
            outcome: BfgsOutcome {
                status,
                stale_distance_point: stale,
            },
            energy_at_returned_position: energy,
            iterations,
            final_gradient_test,
        })
    };
    let interrupted = |completed_iterations, energy_at_position| BfgsExecution::Interrupted {
        completed_iterations,
        energy_at_position,
    };
    if should_cancel() {
        return interrupted(0, None);
    }
    const EPS: f64 = 3e-8;
    const TOLX: f64 = 4.0 * EPS;
    const MAXSTEP: f64 = 100.0;
    let dim = pos.len();
    let mut grad = vec![0.0; dim];
    let mut dgrad = vec![0.0; dim];
    let mut hess_dgrad = vec![0.0; dim];
    let mut xi = vec![0.0; dim];
    let mut inv_hessian = vec![0.0; dim * dim];
    let mut new_pos = vec![0.0; dim];
    let mut fp = func(pos);
    if should_cancel() {
        return interrupted(0, Some(fp));
    }
    let initial_grad_scale = grad_fn(pos, &mut grad);
    if should_cancel() {
        return interrupted(0, Some(fp));
    }
    let mut final_gradient_test = Some(gradient_test(pos, fp, &grad, initial_grad_scale));
    let sum = initialize_bfgs_state(pos, &grad, &mut xi, &mut inv_hessian);
    let max_step = MAXSTEP * smax(sum.sqrt(), dim as f64);
    for iteration in 1..=max_its {
        if should_cancel() {
            return interrupted(iteration - 1, Some(fp));
        }
        let Some((status, func_val, stale)) = linear_search_controlled(
            pos,
            fp,
            &grad,
            &mut xi,
            &mut new_pos,
            &func,
            max_step,
            should_cancel,
        ) else {
            return interrupted(iteration - 1, Some(fp));
        };
        if should_cancel() {
            return interrupted(iteration - 1, Some(fp));
        }
        if status < 0 {
            // RDKit's CHECK_INVARIANT("bad direction in linearSearch").
            return done(-1, None, Some(fp), iteration - 1, final_gradient_test);
        }
        fp = func_val;
        let mut test = 0.0_f64;
        for i in 0..dim {
            xi[i] = new_pos[i] - pos[i];
            pos[i] = new_pos[i];
            let temp = xi[i].abs() / smax(pos[i].abs(), 1.0);
            if temp > test {
                test = temp;
            }
            dgrad[i] = grad[i];
        }
        if test < TOLX {
            let cached_energy = stale.is_none().then_some(fp);
            return done(0, stale, cached_energy, iteration, None);
        }
        if should_cancel() {
            return interrupted(iteration, Some(fp));
        }
        let grad_scale = grad_fn(pos, &mut grad);
        if should_cancel() {
            return interrupted(iteration, Some(fp));
        }
        test = gradient_test_and_delta(pos, func_val, &grad, &mut dgrad, grad_scale);
        final_gradient_test = Some(test);
        if test < grad_tol {
            return done(0, None, Some(fp), iteration, final_gradient_test);
        }
        if should_cancel() {
            return interrupted(iteration, Some(fp));
        }
        if !update_inverse_hessian_and_direction(
            &mut inv_hessian,
            &mut dgrad,
            &mut hess_dgrad,
            &mut xi,
            &grad,
            should_cancel,
        ) {
            return interrupted(iteration, Some(fp));
        }
    }
    done(1, None, Some(fp), max_its, final_gradient_test)
}

fn initialize_bfgs_state(pos: &[f64], grad: &[f64], xi: &mut [f64], hessian: &mut [f64]) -> f64 {
    let mut sum = 0.0;
    for i in 0..pos.len() {
        hessian[i * pos.len() + i] = 1.0;
        xi[i] = -grad[i];
        sum += pos[i] * pos[i];
    }
    sum
}

// Keep the Hessian update's summation order identical to the ordinary path.
//
// RDKit's loops are kept term for term; only the memory traversal changes,
// so every value is bit-identical. The matrix is symmetric and RDKit writes
// each updated upper entry to its mirror; here only the upper triangle is
// stored and updated, row by row, and the products read entry `(i, j)` for
// `j < i` from `(j, i)` (see [`symmetric_upper_times_vector_with`]).
fn update_inverse_hessian_and_direction(
    inv_hessian: &mut [f64],
    dgrad: &mut [f64],
    hess_dgrad: &mut [f64],
    xi: &mut [f64],
    grad: &[f64],
    should_cancel: &mut impl FnMut() -> bool,
) -> bool {
    const EPS: f64 = 3e-8;
    let dim = grad.len();
    if !symmetric_upper_times_vector_with::<false>(
        inv_hessian,
        dim,
        dgrad,
        hess_dgrad,
        should_cancel,
        |_, _, _| {},
    ) {
        return false;
    }
    let (mut fac, mut fae, mut sum_dgrad, mut sum_xi) = (0.0, 0.0, 0.0, 0.0);
    for i in 0..dim {
        fac = dgrad[i].mul_add(xi[i], fac);
        fae = dgrad[i].mul_add(hess_dgrad[i], fae);
        sum_dgrad = dgrad[i].mul_add(dgrad[i], sum_dgrad);
        sum_xi = xi[i].mul_add(xi[i], sum_xi);
    }
    if fac > (EPS * sum_dgrad * sum_xi).sqrt() {
        fac = 1.0 / fac;
        let fad = 1.0 / fae;
        for i in 0..dim {
            dgrad[i] = fac.mul_add(xi[i], -(fad * hess_dgrad[i]));
        }
        // The update and the new direction share one pass over the matrix:
        // each block of rows is updated just before the product reads it.
        // The product overwrites `xi`, so the update reads a copy.
        let old_xi = xi.to_vec();
        let (hess_dgrad, dgrad) = (&*hess_dgrad, &*dgrad);
        symmetric_upper_times_vector_with::<true>(
            inv_hessian,
            dim,
            grad,
            xi,
            should_cancel,
            |m, start, end| {
                for i in start..end {
                    let pxi = fac * old_xi[i];
                    let hdgi = fad * hess_dgrad[i];
                    let dgi = fae * dgrad[i];
                    let row = &mut m[i * dim + i..(i + 1) * dim];
                    for (((h, x), hd), dg) in row
                        .iter_mut()
                        .zip(&old_xi[i..])
                        .zip(&hess_dgrad[i..])
                        .zip(&dgrad[i..])
                    {
                        *h += dgi.mul_add(*dg, pxi.mul_add(*x, -(hdgi * hd)));
                    }
                }
            },
        )
    } else {
        symmetric_upper_times_vector_with::<true>(
            inv_hessian,
            dim,
            grad,
            xi,
            should_cancel,
            |_, _, _| {},
        )
    }
}

/// Rows per block in [`symmetric_upper_times_vector_with`].
const MATVEC_BLOCK: usize = 8;

#[inline(always)]
fn fma_order<const NEG: bool>(acc: f64, a: f64, x: f64) -> f64 {
    if NEG { (-a).mul_add(x, acc) } else { a.mul_add(x, acc) }
}

/// `out = M v` (or `out = -M v` with `NEG`, accumulated as
/// `0.0 - m[i][0] * v[0] - m[i][1] * v[1] - ...`) for the symmetric
/// `dim` x `dim` matrix whose upper triangle is stored row-major in `m`.
///
/// Each `out[i]` is summed over `j` ascending, as a dense row-times-vector
/// loop would: the terms `j < i` are added while scanning the earlier rows
/// (row `j` holds `(j, i)` for every `i > j`), then the terms `j >= i` from
/// row `i`. Every access is contiguous. `false` when `should_cancel` stops it.
///
/// [`MATVEC_BLOCK`] rows go at a time: their row sums are independent chains,
/// and one pass over the columns after the block both extends those chains
/// and adds the block's column terms to the later outputs. Every output still
/// receives its terms in ascending column order, so the result is
/// bit-identical to the one-row-at-a-time loop. `before_block(m, start, end)`
/// runs before rows `start..end` are read; it may change those rows only.
fn symmetric_upper_times_vector_with<const NEG: bool>(
    m: &mut [f64],
    dim: usize,
    v: &[f64],
    out: &mut [f64],
    should_cancel: &mut impl FnMut() -> bool,
    mut before_block: impl FnMut(&mut [f64], usize, usize),
) -> bool {
    let (v, out) = (&v[..dim], &mut out[..dim]);
    out.fill(0.0);
    let mut j0 = 0;
    while j0 < dim {
        if j0 % 16 == 0 && should_cancel() {
            return false;
        }
        let b = MATVEC_BLOCK.min(dim - j0);
        let end = j0 + b;
        before_block(m, j0, end);
        let m = &*m;
        // Inside the block, in the one-row-at-a-time order: row `j` finishes
        // its in-block terms, then adds its column terms to the block's later
        // rows before those rows start their own sums.
        let mut acc = [0.0f64; MATVEC_BLOCK];
        for (r, row_sum) in acc.iter_mut().enumerate().take(b) {
            let j = j0 + r;
            let row = &m[j * dim..(j + 1) * dim];
            let mut s = out[j];
            for k in j..end {
                s = fma_order::<NEG>(s, row[k], v[k]);
            }
            *row_sum = s;
            let xj = v[j];
            for k in j + 1..end {
                out[k] = fma_order::<NEG>(out[k], row[k], xj);
            }
        }
        if b == MATVEC_BLOCK {
            let rows: [&[f64]; MATVEC_BLOCK] =
                std::array::from_fn(|r| &m[(j0 + r) * dim + end..(j0 + r + 1) * dim]);
            let xs: [f64; MATVEC_BLOCK] = std::array::from_fn(|r| v[j0 + r]);
            let tail_v = &v[end..];
            let tail_out = &mut out[end..];
            for k in 0..tail_v.len() {
                let x = tail_v[k];
                let mut o = tail_out[k];
                for r in 0..MATVEC_BLOCK {
                    let h = rows[r][k];
                    acc[r] = fma_order::<NEG>(acc[r], h, x);
                    o = fma_order::<NEG>(o, h, xs[r]);
                }
                tail_out[k] = o;
            }
        }
        out[j0..end].copy_from_slice(&acc[..b]);
        j0 = end;
    }
    true
}

/// `BFGSOpt::linearSearch`: (resCode, newVal, last trial point when the
/// search gave up and restored `old_pt`).
#[allow(clippy::too_many_arguments)]
fn linear_search_controlled(
    old_pt: &[f64],
    old_val: f64,
    grad: &[f64],
    dir: &mut [f64],
    new_pt: &mut [f64],
    func: &impl Fn(&[f64]) -> f64,
    max_step: f64,
    should_cancel: &mut impl FnMut() -> bool,
) -> Option<(i32, f64, Option<Vec<f64>>)> {
    const FUNCTOL: f64 = 1e-4;
    const MOVETOL: f64 = 1e-7;
    const MAX_ITER_LINEAR_SEARCH: u32 = 1000;
    let dim = old_pt.len();
    let mut new_val = 0.0;
    let mut sum = 0.0;
    for d in dir.iter() {
        sum += d * d;
    }
    sum = sum.sqrt();
    if sum > max_step {
        for d in dir.iter_mut() {
            *d *= max_step / sum;
        }
    }
    let mut slope = 0.0;
    for i in 0..dim {
        slope += dir[i] * grad[i];
    }
    if slope >= 0.0 {
        return Some((-1, new_val, None));
    }
    let mut test = 0.0;
    for i in 0..dim {
        let temp = dir[i].abs() / smax(old_pt[i].abs(), 1.0);
        if temp > test {
            test = temp;
        }
    }
    let lambda_min = MOVETOL / test;
    let mut lambda = 1.0_f64;
    let mut lambda2 = 0.0_f64;
    let mut val2 = 0.0_f64;
    let mut tmp_lambda;
    let mut it = 0;
    while it < MAX_ITER_LINEAR_SEARCH {
        if should_cancel() {
            return None;
        }
        if lambda < lambda_min {
            // RDKit breaks out and restores the old point (keeping the last
            // trial's value as newVal).
            let trial = (it > 0).then(|| new_pt.to_vec());
            new_pt.copy_from_slice(old_pt);
            return Some((1, new_val, trial));
        }
        for i in 0..dim {
            new_pt[i] = lambda.mul_add(dir[i], old_pt[i]);
        }
        new_val = func(new_pt);
        if new_val - old_val <= FUNCTOL * lambda * slope {
            return Some((0, new_val, None));
        }
        if it == 0 {
            tmp_lambda = -slope / (2.0 * (new_val - old_val - slope));
        } else {
            let rhs1 = (-lambda).mul_add(slope, new_val - old_val);
            let rhs2 = (-lambda2).mul_add(slope, val2 - old_val);
            let a = (rhs1 / (lambda * lambda) - rhs2 / (lambda2 * lambda2)) / (lambda - lambda2);
            let b = (-lambda2 * rhs1 / (lambda * lambda) + lambda * rhs2 / (lambda2 * lambda2))
                / (lambda - lambda2);
            if a == 0.0 {
                tmp_lambda = -slope / (2.0 * b);
            } else {
                let disc = b.mul_add(b, -(3.0 * a * slope));
                if disc < 0.0 {
                    tmp_lambda = 0.5 * lambda;
                } else if b <= 0.0 {
                    tmp_lambda = (-b + disc.sqrt()) / (3.0 * a);
                } else {
                    tmp_lambda = -slope / (b + disc.sqrt());
                }
            }
            if tmp_lambda > 0.5 * lambda {
                tmp_lambda = 0.5 * lambda;
            }
        }
        lambda2 = lambda;
        val2 = new_val;
        lambda = smax(tmp_lambda, 0.1 * lambda);
        it += 1;
    }
    new_pt.copy_from_slice(old_pt);
    Some((-1, new_val, None))
}

#[cfg(test)]
mod tests {
    // RDKit's `BFGSOpt` update on a dense symmetric matrix, as this module
    // computed it before the upper-triangle form: the reference the
    // optimized update must reproduce bit for bit.
    fn dense_reference_update(
        inv_hessian: &mut [f64],
        dgrad: &mut [f64],
        hess_dgrad: &mut [f64],
        xi: &mut [f64],
        grad: &[f64],
    ) {
        const EPS: f64 = 3e-8;
        let dim = grad.len();
        let (mut fac, mut fae, mut sum_dgrad, mut sum_xi) = (0.0, 0.0, 0.0, 0.0);
        for i in 0..dim {
            let mut h = 0.0;
            for j in 0..dim {
                h += inv_hessian[i * dim + j] * dgrad[j];
            }
            hess_dgrad[i] = h;
            fac += dgrad[i] * xi[i];
            fae += dgrad[i] * hess_dgrad[i];
            sum_dgrad += dgrad[i] * dgrad[i];
            sum_xi += xi[i] * xi[i];
        }
        if fac > (EPS * sum_dgrad * sum_xi).sqrt() {
            fac = 1.0 / fac;
            let fad = 1.0 / fae;
            for i in 0..dim {
                dgrad[i] = fac * xi[i] - fad * hess_dgrad[i];
            }
            for i in 0..dim {
                let pxi = fac * xi[i];
                let hdgi = fad * hess_dgrad[i];
                let dgi = fae * dgrad[i];
                for j in i..dim {
                    inv_hessian[i * dim + j] += pxi * xi[j] - hdgi * hess_dgrad[j] + dgi * dgrad[j];
                    inv_hessian[j * dim + i] = inv_hessian[i * dim + j];
                }
            }
        }
        for i in 0..dim {
            let mut p = 0.0;
            for j in 0..dim {
                p -= inv_hessian[i * dim + j] * grad[j];
            }
            xi[i] = p;
        }
    }

    #[test]
    fn upper_triangle_update_is_bit_identical_to_dense_update() {
        let mut state: u64 = 0x2545_f491_4f6c_dd1d;
        let mut next = || {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            (state >> 11) as f64 / (1u64 << 53) as f64 * 2.0 - 1.0
        };
        for dim in [1usize, 2, 3, 4, 5, 8, 9, 17, 40, 67] {
            let mut dense = vec![0.0; dim * dim];
            for i in 0..dim {
                dense[i * dim + i] = 1.0;
            }
            let mut upper = dense.clone();
            let (mut xi_a, mut xi_b) = (vec![0.0; dim], vec![0.0; dim]);
            for v in &mut xi_a {
                *v = next();
            }
            xi_b.copy_from_slice(&xi_a);
            for _step in 0..6 {
                let grad: Vec<f64> = (0..dim).map(|_| next()).collect();
                let dgrad: Vec<f64> = (0..dim).map(|_| next()).collect();
                let (mut dg_a, mut dg_b) = (dgrad.clone(), dgrad);
                let (mut hd_a, mut hd_b) = (vec![0.0; dim], vec![0.0; dim]);
                dense_reference_update(&mut dense, &mut dg_a, &mut hd_a, &mut xi_a, &grad);
                assert!(update_inverse_hessian_and_direction(
                    &mut upper,
                    &mut dg_b,
                    &mut hd_b,
                    &mut xi_b,
                    &grad,
                    &mut || false,
                ));
                let bits = |v: &[f64]| v.iter().map(|x| x.to_bits()).collect::<Vec<_>>();
                assert_eq!(bits(&xi_a), bits(&xi_b), "dim {dim}");
                assert_eq!(bits(&hd_a), bits(&hd_b), "dim {dim}");
                assert_eq!(bits(&dg_a), bits(&dg_b), "dim {dim}");
                for i in 0..dim {
                    for j in i..dim {
                        assert_eq!(dense[i * dim + j].to_bits(), upper[i * dim + j].to_bits());
                    }
                }
            }
        }
    }

    use super::*;
    use std::cell::Cell;

    #[test]
    fn interrupted_before_initial_energy_preserves_input() {
        let mut pos = vec![3.0, -2.0];
        let result = bfgs_minimize_interruptible(
            &mut pos,
            1e-4,
            200,
            |_| panic!("energy must not run"),
            |_, _| panic!("gradient must not run"),
            || true,
        );
        assert_eq!(pos, vec![3.0, -2.0]);
        assert_eq!(
            result,
            BfgsInterruptibleOutcome::Interrupted {
                completed_iterations: 0,
                energy_at_position: None,
            }
        );
    }

    #[test]
    fn interrupted_during_line_search_keeps_last_accepted_point_and_energy() {
        let mut pos = vec![3.0];
        let energy_calls = Cell::new(0);
        let result = bfgs_minimize_interruptible(
            &mut pos,
            1e-4,
            200,
            |p| {
                energy_calls.set(energy_calls.get() + 1);
                (p[0] - 1.0).powi(2)
            },
            |p, g| {
                g[0] = 2.0 * (p[0] - 1.0);
                1.0
            },
            || energy_calls.get() >= 2,
        );
        assert_eq!(pos, vec![3.0]);
        assert_eq!(
            result,
            BfgsInterruptibleOutcome::Interrupted {
                completed_iterations: 0,
                energy_at_position: Some(4.0),
            }
        );
    }

    #[test]
    fn cancellation_during_initial_gradient_is_observed_even_with_zero_iterations() {
        let mut pos = vec![3.0];
        let cancelled = Cell::new(false);
        let result = bfgs_minimize_interruptible(
            &mut pos,
            1e-4,
            0,
            |p| (p[0] - 1.0).powi(2),
            |_, gradient| {
                gradient[0] = 4.0;
                cancelled.set(true);
                1.0
            },
            || cancelled.get(),
        );
        assert_eq!(pos, vec![3.0]);
        assert_eq!(
            result,
            BfgsInterruptibleOutcome::Interrupted {
                completed_iterations: 0,
                energy_at_position: Some(4.0),
            }
        );
    }

    #[test]
    fn interrupted_after_accepted_step_reports_its_energy() {
        let mut pos = vec![3.0];
        let polls = Cell::new(0);
        let result = bfgs_minimize_interruptible(
            &mut pos,
            1e-4,
            200,
            |p| (p[0] - 1.0).powi(2),
            |p, g| {
                g[0] = p[0] - 1.0;
                1.0
            },
            || {
                polls.set(polls.get() + 1);
                polls.get() == 7
            },
        );
        assert_ne!(pos, vec![3.0]);
        assert_eq!(
            result,
            BfgsInterruptibleOutcome::Interrupted {
                completed_iterations: 1,
                energy_at_position: Some((pos[0] - 1.0).powi(2)),
            }
        );
    }

    #[test]
    fn never_cancelled_path_is_identical_to_existing_optimizer() {
        for limit in [0, 1, 200] {
            let energy = |p: &[f64]| (p[0] - 1.0).powi(2) + 2.0 * (p[1] + 0.5).powi(2);
            let gradient = |p: &[f64], g: &mut [f64]| {
                g[0] = 2.0 * (p[0] - 1.0);
                g[1] = 4.0 * (p[1] + 0.5);
                1.0
            };
            let mut original = vec![3.0, -2.0];
            let mut controlled = original.clone();
            let expected = bfgs_minimize_detailed(&mut original, 1e-4, limit, energy, gradient);
            let actual =
                bfgs_minimize_interruptible(&mut controlled, 1e-4, limit, energy, gradient, || {
                    false
                });
            assert_eq!(actual, BfgsInterruptibleOutcome::Finished(expected));
            assert_eq!(original, controlled);
        }
    }

    #[test]
    fn negative_energy_uses_absolute_value_for_gradient_convergence() {
        let energy = |p: &[f64]| (p[0] - 1.0).powi(2) - 100.0;
        let gradient = |p: &[f64], g: &mut [f64]| {
            g[0] = 0.4 * (p[0] - 1.0);
            0.2
        };
        let mut initial = [3.0];
        let before =
            bfgs_minimize_detailed_with_cached_energy(&mut initial, 0.1, 0, energy, gradient);
        assert!((before.final_gradient_test.unwrap() - 0.125).abs() < 1e-12);
        let mut pos = [3.0];
        let result = bfgs_minimize_detailed_with_cached_energy(&mut pos, 0.1, 1, energy, gradient);
        assert_eq!(result.outcome.status, 0);
        assert_eq!(result.iterations, 1);
        assert!((pos[0] - 2.2).abs() < 1e-12);
        let expected = 0.48 * 2.2 / (98.56 * 0.2);
        assert!((result.final_gradient_test.unwrap() - expected).abs() < 1e-12);
    }

    #[test]
    fn quadratic_converges() {
        let mut pos = vec![3.0, -2.0];
        let status = bfgs_minimize(
            &mut pos,
            1e-4,
            200,
            |p| (p[0] - 1.0).powi(2) + 2.0 * (p[1] + 0.5).powi(2),
            |p, g| {
                g[0] = 2.0 * (p[0] - 1.0);
                g[1] = 4.0 * (p[1] + 0.5);
                1.0
            },
        );
        assert_eq!(status, 0);
        assert!((pos[0] - 1.0).abs() < 1e-3 && (pos[1] + 0.5).abs() < 1e-3);
    }

    #[test]
    fn cached_energy_matches_the_returned_position() {
        let mut pos = vec![3.0, -2.0];
        let cached = bfgs_minimize_detailed_with_cached_energy(
            &mut pos,
            1e-4,
            200,
            |p| (p[0] - 1.0).powi(2) + 2.0 * (p[1] + 0.5).powi(2),
            |p, g| {
                g[0] = 2.0 * (p[0] - 1.0);
                g[1] = 4.0 * (p[1] + 0.5);
                1.0
            },
        );
        let direct = (pos[0] - 1.0).powi(2) + 2.0 * (pos[1] + 0.5).powi(2);
        assert_eq!(cached.outcome.status, 0);
        assert_eq!(cached.energy_at_returned_position, Some(direct));
        assert!(cached.iterations > 0);
        assert!(cached.final_gradient_test.is_some_and(|test| test < 1e-4));
    }

    /// RDKit's line search gives up below `MOVETOL`, restores the start
    /// point and reports convergence; the last trial point is reported as
    /// the stale distance-cache point.
    #[test]
    fn line_search_give_up_restores_point() {
        let start = vec![0.5];
        let mut pos = start.clone();
        let cached = bfgs_minimize_detailed_with_cached_energy(
            &mut pos,
            1e-4,
            200,
            |p| if p[0] == 0.5 { 1.0 } else { 2.0 },
            |_, g| {
                g[0] = 1.0;
                1.0
            },
        );
        let out = cached.outcome;
        assert_eq!(out.status, 0);
        assert_eq!(pos, start);
        assert_eq!(cached.energy_at_returned_position, None);
        assert_eq!(cached.final_gradient_test, None);
        let stale = out.stale_distance_point.expect("trial point");
        assert!(stale[0] < 0.5 && stale[0] > 0.5 - 1e-6);
    }
}

}

#[no_mangle]
pub unsafe extern "C" fn optimize(pos: *mut f64, npos: usize, inds: *const usize, fc: *const f64, signs: *const i32, nterms: usize, iterations: u32) -> i32 {
 let p=std::slice::from_raw_parts_mut(pos,npos);
 let ii=std::slice::from_raw_parts(inds,4*nterms);let ff=std::slice::from_raw_parts(fc,6*nterms);let ss=std::slice::from_raw_parts(signs,6*nterms);
 let terms:Vec<Torsion>=(0..nterms).map(|n|Torsion{idx:ii[4*n..4*n+4].try_into().unwrap(),fc:ff[6*n..6*n+6].try_into().unwrap(),signs:ss[6*n..6*n+6].try_into().unwrap()}).collect();
 bfgs::bfgs_minimize(p,1.0e-3,iterations, |p| {let mut e=0.0;for t in &terms{let [a,b,c,d]=t.idx.map(|i|pt(p,i));e+=torsion_energy_m6(&t.fc,&t.signs,torsion_cos_phi(a,b,c,d));}e}, |p,g|{g.fill(0.0);torsion_gradients_with_mode(&terms,p,g,TorsionGradientMode::Rdkit2026_09);bfgs::scale_gradient(g)})
}
