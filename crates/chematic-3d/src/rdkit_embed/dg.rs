//! RDKit `DistGeom`: bounds matrix, triangle smoothing, random distance
//! matrices, metric-matrix initial coordinates and the distance-geometry
//! error function (`DistViolation`, `ChiralViolation`, `FourthDim`).

use super::rng::MinstdRand;
pub(crate) use crate::vector3::{cross_rdkit as cross, dot_rdkit as dot};
use chematic_ff::rdkit_bfgs::{MATVEC_BLOCK, block_tail};
use chematic_ff::rdkit_fp::{RDKIT_FMA, fmadd};

/// `DistGeom::BoundsMatrix`: upper bounds in the upper triangle, lower
/// bounds in the lower triangle of a row-major `n x n` matrix.
#[derive(Clone, Debug)]
pub struct BoundsMatrix {
    n: usize,
    data: Vec<f64>,
}

impl BoundsMatrix {
    /// All zeros (`BoundsMatrix(N)`).
    pub fn new(n: usize) -> Self {
        BoundsMatrix {
            n,
            data: vec![0.0; n * n],
        }
    }

    pub fn num_rows(&self) -> usize {
        self.n
    }

    #[inline]
    pub(crate) fn val(&self, i: usize, j: usize) -> f64 {
        self.data[i * self.n + j]
    }

    #[inline]
    pub(crate) fn set_val(&mut self, i: usize, j: usize, v: f64) {
        self.data[i * self.n + j] = v;
    }

    pub fn upper(&self, i: usize, j: usize) -> f64 {
        if i < j {
            self.val(i, j)
        } else {
            self.val(j, i)
        }
    }

    pub fn lower(&self, i: usize, j: usize) -> f64 {
        if i < j {
            self.val(j, i)
        } else {
            self.val(i, j)
        }
    }

    pub fn set_upper(&mut self, i: usize, j: usize, v: f64) {
        if i < j {
            self.set_val(i, j, v)
        } else {
            self.set_val(j, i, v)
        }
    }

    pub fn set_lower(&mut self, i: usize, j: usize, v: f64) {
        if i < j {
            self.set_val(j, i, v)
        } else {
            self.set_val(i, j, v)
        }
    }

    /// Build from a full `n x n` row-major matrix in RDKit's layout.
    pub fn from_raw(n: usize, data: Vec<f64>) -> Self {
        assert_eq!(data.len(), n * n);
        BoundsMatrix { n, data }
    }

    pub fn raw(&self) -> &[f64] {
        &self.data
    }
}

/// `DistGeom::triangleSmoothBounds(boundsMat, tol)`.
pub fn triangle_smooth_bounds(m: &mut BoundsMatrix, tol: f64) -> bool {
    let npt = m.n;
    for k in 0..npt {
        for i in 0..npt.saturating_sub(1) {
            if i == k {
                continue;
            }
            let (ii, ik) = if i > k { (k, i) } else { (i, k) };
            let uik = m.val(ii, ik);
            let lik = m.val(ik, ii);
            for j in i + 1..npt {
                if j == k {
                    continue;
                }
                let (jj, jk) = if j > k { (k, j) } else { (j, k) };
                let ukj = m.val(jj, jk);
                let sum_uik_ukj = uik + ukj;
                if m.val(i, j) > sum_uik_ukj {
                    m.set_val(i, j, sum_uik_ukj);
                }
                let diff_lik_ujk = lik - ukj;
                let diff_ljk_uik = m.val(jk, jj) - uik;
                if m.val(j, i) < diff_lik_ujk {
                    m.set_val(j, i, diff_lik_ujk);
                } else if m.val(j, i) < diff_ljk_uik {
                    m.set_val(j, i, diff_ljk_uik);
                }
                let l_bound = m.val(j, i);
                let u_bound = m.val(i, j);
                if tol > 0.0
                    && (l_bound - u_bound) / l_bound > 0.0
                    && (l_bound - u_bound) / l_bound < tol
                {
                    m.set_val(i, j, l_bound);
                } else if l_bound - u_bound > 0.0 {
                    return false;
                }
            }
        }
    }
    true
}

/// Packed lower-triangle symmetric matrix (`RDNumeric::SymmMatrix`).
#[derive(Clone, Debug)]
pub(crate) struct SymmMatrix {
    pub n: usize,
    pub data: Vec<f64>,
}

impl SymmMatrix {
    pub(crate) fn new(n: usize) -> Self {
        SymmMatrix {
            n,
            data: vec![0.0; n * (n + 1) / 2],
        }
    }

    #[inline]
    pub(crate) fn get(&self, i: usize, j: usize) -> f64 {
        if i >= j {
            self.data[i * (i + 1) / 2 + j]
        } else {
            self.data[j * (j + 1) / 2 + i]
        }
    }

    #[inline]
    pub(crate) fn set(&mut self, i: usize, j: usize, v: f64) {
        if i >= j {
            self.data[i * (i + 1) / 2 + j] = v;
        } else {
            self.data[j * (j + 1) / 2 + i] = v;
        }
    }
}

/// `DistGeom::pickRandomDistMat`.
pub(crate) fn pick_random_dist_mat(
    m: &BoundsMatrix,
    dist: &mut SymmMatrix,
    rng: &mut MinstdRand,
) -> f64 {
    pick_random_dist_mat_with_rounding(m, dist, rng, false)
}

/// Explicit fused interpolation. The pinned macOS arm64 RDKit wheel uses
/// this rounding; other wheels and targets have not been validated here.
pub(super) fn pick_random_dist_mat_fused(
    m: &BoundsMatrix,
    dist: &mut SymmMatrix,
    rng: &mut MinstdRand,
) -> f64 {
    pick_random_dist_mat_with_rounding(m, dist, rng, true)
}

fn pick_random_dist_mat_with_rounding(
    m: &BoundsMatrix,
    dist: &mut SymmMatrix,
    rng: &mut MinstdRand,
    fused: bool,
) -> f64 {
    let npt = m.n;
    let mut largest = -1.0;
    for i in 1..npt {
        let id = i * (i + 1) / 2;
        for j in 0..i {
            let ub = m.upper(i, j);
            let lb = m.lower(i, j);
            let rval = rng.next_f64();
            let d = if fused {
                rval.mul_add(ub - lb, lb)
            } else {
                fmadd(rval, ub - lb, lb)
            };
            dist.data[id + j] = d;
            if d > largest {
                largest = d;
            }
        }
    }
    largest
}

/// `RDNumeric::multiply(SymmMatrix, Vector, Vector)`.
///
/// RDKit sums `y[i]` over `j` ascending: the stored row `i` (`j <= i`),
/// then column `i` (`j > i`, one element per later row). Here
/// [`MATVEC_BLOCK`] rows go at a time: the columns before the block extend the
/// block's row sums and add its column terms to the earlier outputs, whose
/// own rows are complete. Each `y[i]`'s additions keep their order, so the
/// result is bit-identical, while reading the packed matrix contiguously.
fn symm_mul(a: &SymmMatrix, x: &[f64], y: &mut [f64]) {
    let n = a.n;
    let (x, y) = (&x[..n], &mut y[..n]);
    let mut start = 0;
    while start < n {
        let len = MATVEC_BLOCK.min(n - start);
        let row = |r: usize| {
            let i = start + r;
            &a.data[i * (i + 1) / 2..][..=i]
        };
        let (done, block) = y.split_at_mut(start);
        let (done_x, block_x) = x.split_at(start);
        let mut sums = [0.0; MATVEC_BLOCK];
        if len == MATVEC_BLOCK {
            let rows = std::array::from_fn(|r| &row(r)[..start]);
            let xs = std::array::from_fn(|r| block_x[r]);
            block_tail::<false>(rows, &xs, done_x, done, &mut sums);
        } else {
            for r in 0..len {
                for (k, h) in row(r)[..start].iter().enumerate() {
                    sums[r] = fmadd(*h, done_x[k], sums[r]);
                    done[k] = fmadd(*h, block_x[r], done[k]);
                }
            }
        }
        for r in 0..len {
            let own = &row(r)[start..];
            let mut sum = sums[r];
            for (h, xk) in own.iter().zip(block_x) {
                sum = fmadd(*h, *xk, sum);
            }
            block[r] = sum;
            for (out, h) in block[..r].iter_mut().zip(own) {
                *out = fmadd(*h, block_x[r], *out);
            }
        }
        start += len;
    }
}

fn norm_l2(v: &[f64]) -> f64 {
    let mut r = 0.0;
    for x in v {
        r = fmadd(*x, *x, r);
    }
    r.sqrt()
}

/// `Vector::normalize`; `false` for a (near) zero vector (RDKit throws).
fn normalize(v: &mut [f64]) -> bool {
    let l = norm_l2(v);
    if l < 1e-16 {
        return false;
    }
    for x in v.iter_mut() {
        *x /= l;
    }
    true
}

/// `Vector::normalize` as inlined into `Vector::setToRandom` on RDKit's
/// arm64 wheels: clang vectorizes the first `n & !3` squares (multiplied,
/// then added in order, so not fused) and fuses only the remainder.
fn normalize_random(v: &mut [f64]) -> bool {
    let blocked = if v.len() >= 4 && RDKIT_FMA {
        v.len() & !3
    } else {
        0
    };
    let mut r = 0.0;
    for x in &v[..blocked] {
        r += x * x;
    }
    for x in &v[blocked..] {
        r = fmadd(*x, *x, r);
    }
    let l = r.sqrt();
    if l < 1e-16 {
        return false;
    }
    for x in v.iter_mut() {
        *x /= l;
    }
    true
}

/// `RDNumeric::EigenSolvers::powerEigenSolver`. Writes eigenvalues and
/// eigenvectors (rows) for the components it converged on.
pub(crate) fn power_eigen_solver(
    num_eig: usize,
    mat: &mut SymmMatrix,
    eig_vals: &mut [f64],
    eig_vecs: &mut [Vec<f64>],
    seed: i32,
) -> Result<bool, ()> {
    const MAX_ITERATIONS: u32 = 1000;
    const TOLERANCE: f64 = 0.001;
    const HUGE_EIGVAL: f64 = 1.0e10;
    const TINY_EIGVAL: f64 = 1.0e-10;
    let n = mat.n;
    let mut v = vec![0.0; n];
    let mut z = vec![0.0; n];
    // seed <= 0 would use clock(): never the case for a seeded embedding of
    // a real molecule; treat as seed 1 deterministically.
    let mut seed: i32 = if seed <= 0 { 1 } else { seed };
    let mut converged = false;
    for ei in 0..num_eig {
        let mut eig_val = -HUGE_EIGVAL;
        seed = seed.wrapping_add(ei as i32);
        // Vector::setToRandom(seed): its own generator, seeded with
        // (unsigned) seed, or clock()+1 for seed 0.
        let mut vrng = MinstdRand::new(if seed as u32 > 0 { seed as u32 } else { 1 });
        for x in v.iter_mut() {
            *x = vrng.next_f64();
        }
        if !normalize_random(&mut v) {
            return Err(());
        }
        converged = false;
        for _iter in 0..MAX_ITERATIONS {
            symm_mul(mat, &v, &mut z);
            let prev_val = eig_val;
            // largestAbsValId
            let mut res = -1.0;
            let mut eval_id = n;
            for (i, x) in z.iter().enumerate() {
                if x.abs() > res {
                    res = x.abs();
                    eval_id = i;
                }
            }
            eig_val = z[eval_id];
            if eig_val.abs() < TINY_EIGVAL {
                break;
            }
            v.copy_from_slice(&z);
            for x in v.iter_mut() {
                *x /= eig_val;
            }
            if (eig_val - prev_val).abs() < TOLERANCE {
                converged = true;
                break;
            }
        }
        if !converged {
            break;
        }
        if !normalize(&mut v) {
            return Err(());
        }
        eig_vecs[ei].copy_from_slice(&v);
        eig_vals[ei] = eig_val;
        for i in 0..n {
            let id = i * (i + 1) / 2;
            for j in 0..=i {
                mat.data[id + j] = fmadd(-(eig_val * v[i]), v[j], mat.data[id + j]);
            }
        }
    }
    Ok(converged)
}

const EIGVAL_TOL: f64 = 0.001;

/// `DistGeom::computeInitialCoords` into `pos` (`n * dim`, row-major).
pub(crate) fn compute_initial_coords(
    dist: &SymmMatrix,
    pos: &mut [f64],
    dim: usize,
    rng: &mut MinstdRand,
    rand_neg_eig: bool,
    num_zero_fail: u32,
) -> Result<bool, ()> {
    let n = dist.n;
    let mut sq = SymmMatrix::new(n);
    let mut t = SymmMatrix::new(n);
    let mut eig_vecs = vec![vec![0.0; n]; dim];
    let mut eig_vals = vec![0.0; dim];
    let mut sum_sq_d2 = 0.0;
    for i in 0..dist.data.len() {
        sq.data[i] = dist.data[i] * dist.data[i];
        sum_sq_d2 += sq.data[i];
    }
    sum_sq_d2 /= (n as u32).wrapping_mul(n as u32) as f64;
    let mut sq_d0i = vec![0.0; n];
    for i in 0..n {
        for j in 0..n {
            sq_d0i[i] += sq.get(i, j);
        }
        sq_d0i[i] /= n as f64;
        sq_d0i[i] -= sum_sq_d2;
        if sq_d0i[i] < EIGVAL_TOL && n > 3 {
            return Ok(false);
        }
    }
    for i in 0..n {
        for j in 0..=i {
            let val = 0.5 * (sq_d0i[i] + sq_d0i[j] - sq.get(i, j));
            t.set(i, j, val);
        }
    }
    let n_eigs = dim.min(n);
    power_eigen_solver(
        n_eigs,
        &mut t,
        &mut eig_vals,
        &mut eig_vecs,
        (sum_sq_d2 * n as f64) as i32,
    )?;
    let mut found_neg = false;
    let mut zero_eigs = 0;
    for e in eig_vals.iter_mut() {
        if *e > EIGVAL_TOL {
            *e = e.sqrt();
        } else if e.abs() < EIGVAL_TOL {
            *e = 0.0;
            zero_eigs += 1;
        } else {
            found_neg = true;
        }
    }
    if found_neg && !rand_neg_eig {
        return Ok(false);
    }
    if zero_eigs >= num_zero_fail && n > 3 {
        return Ok(false);
    }
    for i in 0..n {
        for j in 0..dim {
            pos[i * dim + j] = if eig_vals[j] >= 0.0 {
                eig_vals[j] * eig_vecs[j][i]
            } else {
                fmadd(-2.0, rng.next_f64(), 1.0)
            };
        }
    }
    Ok(true)
}

/// `DistGeom::ChiralSet`.
#[derive(Clone, Debug)]
pub struct ChiralSet {
    pub idx: [usize; 5],
    pub vol_lower: f64,
    pub vol_upper: f64,
    pub in_fused_small_rings: bool,
}

/// `DistGeom::calcChiralVolume` on flat positions of dimension `dim`.
pub(crate) fn chiral_volume(
    i1: usize,
    i2: usize,
    i3: usize,
    i4: usize,
    pos: &[f64],
    dim: usize,
) -> f64 {
    let p = |a: usize, k: usize| pos[a * dim + k];
    let v1 = [
        p(i1, 0) - p(i4, 0),
        p(i1, 1) - p(i4, 1),
        p(i1, 2) - p(i4, 2),
    ];
    let v2 = [
        p(i2, 0) - p(i4, 0),
        p(i2, 1) - p(i4, 1),
        p(i2, 2) - p(i4, 2),
    ];
    let v3 = [
        p(i3, 0) - p(i4, 0),
        p(i3, 1) - p(i4, 1),
        p(i3, 2) - p(i4, 2),
    ];
    let c = cross(v2, v3);
    dot(v1, c)
}

struct DistContrib {
    i: usize,
    j: usize,
    ub2: f64,
    lb2: f64,
    weight: f64,
}

struct ChiralContrib {
    idx: [usize; 4],
    vol_upper: f64,
    vol_lower: f64,
    weight: f64,
}

/// The force field of `DistGeom::constructForceField`.
pub(crate) struct DgField {
    dim: usize,
    dist: Vec<DistContrib>,
    chiral: Vec<ChiralContrib>,
    fourth: Vec<(usize, f64)>,
    /// Contrib order: dist (if any), chiral (if any), fourth (if any).
    has_dist: bool,
    has_chiral: bool,
    has_fourth: bool,
}

impl DgField {
    /// Distance, chiral and fourth-coordinate terms in the all-in-one v4
    /// base field. Caller validates bounds and supplies sorted 1–2/1–3 pairs.
    pub(super) fn new_all_in_one(
        m: &BoundsMatrix,
        dim: usize,
        csets: &[ChiralSet],
        short_pairs: &[(usize, usize)],
        distance_scale: f64,
    ) -> Self {
        let (chiral_weight, fourth_weight) = if dim == 4 { (1.0, 2.15) } else { (0.0, 0.0) };
        let mut field = Self::new(m, dim, csets, chiral_weight, fourth_weight, f64::INFINITY);
        field
            .dist
            .retain(|c| short_pairs.binary_search(&(c.j, c.i)).is_err());
        for term in &mut field.dist {
            term.weight = 2.15 * distance_scale;
        }
        field.has_dist = !field.dist.is_empty();
        field
    }

    pub(crate) fn new(
        m: &BoundsMatrix,
        dim: usize,
        csets: &[ChiralSet],
        weight_chiral: f64,
        weight_fourth: f64,
        basin_size_tol: f64,
    ) -> Self {
        let n = m.n;
        let mut dist = Vec::new();
        for i in 1..n {
            for j in 0..i {
                let l = m.lower(i, j);
                let u = m.upper(i, j);
                if u - l <= basin_size_tol {
                    dist.push(DistContrib {
                        i,
                        j,
                        ub2: u * u,
                        lb2: l * l,
                        weight: 1.0,
                    });
                }
            }
        }
        let mut chiral = Vec::new();
        if weight_chiral > 1.0e-8 {
            for c in csets {
                chiral.push(ChiralContrib {
                    idx: [c.idx[1], c.idx[2], c.idx[3], c.idx[4]],
                    vol_upper: c.vol_upper,
                    vol_lower: c.vol_lower,
                    weight: weight_chiral,
                });
            }
        }
        let mut fourth = Vec::new();
        if dim == 4 && weight_fourth > 1.0e-8 {
            for i in 0..n {
                fourth.push((i, weight_fourth));
            }
        }
        DgField {
            dim,
            has_dist: !dist.is_empty(),
            has_chiral: !chiral.is_empty(),
            has_fourth: !fourth.is_empty(),
            dist,
            chiral,
            fourth,
        }
    }

    pub(crate) fn is_empty(&self) -> bool {
        !(self.has_dist || self.has_chiral || self.has_fourth)
    }

    fn dist_energy<const DIM: usize>(&self, pos: &[f64]) -> f64 {
        let points = pos.as_chunks::<DIM>().0;
        let mut accum = 0.0;
        for c in &self.dist {
            let d2 = dist2(&points[c.i], &points[c.j]);
            let mut val = 0.0;
            if d2 > c.ub2 {
                val = (d2 / c.ub2) - 1.0;
            } else if d2 < c.lb2 {
                val = ((2.0 * c.lb2) / (c.lb2 + d2)) - 1.0;
            }
            if val > 0.0 {
                accum = fmadd(c.weight * val, val, accum);
            }
        }
        accum
    }

    fn add_dist_grad<const DIM: usize>(&self, pos: &[f64], grad: &mut [f64]) {
        let points = pos.as_chunks::<DIM>().0;
        let grad = grad.as_chunks_mut::<DIM>().0;
        for c in &self.dist {
            let (a, b) = (&points[c.i], &points[c.j]);
            let d2 = dist2(a, b);
            let (d, pre) = if d2 > c.ub2 {
                let d = d2.sqrt();
                (d, 4.0 * (((d * d) / c.ub2) - 1.0) * (d / c.ub2))
            } else if d2 < c.lb2 {
                let d = d2.sqrt();
                let l2d2 = d2 + c.lb2;
                (
                    d,
                    8.0 * c.lb2 * d * (1.0 - 2.0 * c.lb2 / l2d2) / (l2d2 * l2d2),
                )
            } else {
                continue;
            };
            let factor = c.weight * pre;
            let step: [f64; DIM] = std::array::from_fn(|k| {
                let g = factor * (a[k] - b[k]);
                if d > 0.0 { g / d } else { g }
            });
            for (g, s) in grad[c.i].iter_mut().zip(step) {
                *g += s;
            }
            for (g, s) in grad[c.j].iter_mut().zip(step) {
                *g -= s;
            }
        }
    }

    fn chiral_energy(&self, pos: &[f64]) -> f64 {
        let mut res = 0.0;
        for c in &self.chiral {
            let vol = chiral_volume(c.idx[0], c.idx[1], c.idx[2], c.idx[3], pos, self.dim);
            if vol < c.vol_lower {
                res = fmadd(c.weight * (vol - c.vol_lower), vol - c.vol_lower, res);
            } else if vol > c.vol_upper {
                res = fmadd(c.weight * (vol - c.vol_upper), vol - c.vol_upper, res);
            }
        }
        res
    }

    fn fourth_energy(&self, pos: &[f64]) -> f64 {
        // RDKit's arm64 wheel unrolls this loop by four without contracting
        // the unrolled part (multiply, then add in order); only the remainder
        // is fused.
        let n = self.fourth.len();
        let blocked = if n >= 4 && RDKIT_FMA { n & !3 } else { 0 };
        let mut res = 0.0;
        for (k, &(i, w)) in self.fourth.iter().enumerate() {
            let pid = i * 4 + 3;
            res = if k < blocked {
                res + w * pos[pid] * pos[pid]
            } else {
                fmadd(w * pos[pid], pos[pid], res)
            };
        }
        res
    }

    /// `ForceField::calcEnergy(pos)`.
    pub(crate) fn energy(&self, pos: &[f64]) -> f64 {
        let mut res = 0.0;
        if self.has_dist {
            res += if self.dim == 4 {
                self.dist_energy::<4>(pos)
            } else {
                self.dist_energy::<3>(pos)
            };
        }
        if self.has_chiral {
            res += self.chiral_energy(pos);
        }
        if self.has_fourth {
            res += self.fourth_energy(pos);
        }
        res
    }

    /// `ForceField::calcGrad(pos, grad)` (accumulating; caller zeroes).
    pub(crate) fn grad(&self, pos: &[f64], grad: &mut [f64]) {
        self.grad_with_correction(pos, grad, false);
    }

    /// Differentiate the chiral and fourth energies in addition to the
    /// distance term. The default compatibility path remains unchanged.
    pub(super) fn grad_corrected(&self, pos: &[f64], grad: &mut [f64]) {
        self.grad_with_correction(pos, grad, true);
    }

    fn grad_with_correction(&self, pos: &[f64], grad: &mut [f64], corrected: bool) {
        let dim = self.dim;
        if self.has_dist {
            if dim == 4 {
                self.add_dist_grad::<4>(pos, grad);
            } else {
                self.add_dist_grad::<3>(pos, grad);
            }
        }
        if self.has_chiral {
            for c in &self.chiral {
                let [i1, i2, i3, i4] = c.idx;
                let p = |a: usize, k: usize| pos[a * dim + k];
                let v1 = [
                    p(i1, 0) - p(i4, 0),
                    p(i1, 1) - p(i4, 1),
                    p(i1, 2) - p(i4, 2),
                ];
                let v2 = [
                    p(i2, 0) - p(i4, 0),
                    p(i2, 1) - p(i4, 1),
                    p(i2, 2) - p(i4, 2),
                ];
                let v3 = [
                    p(i3, 0) - p(i4, 0),
                    p(i3, 1) - p(i4, 1),
                    p(i3, 2) - p(i4, 2),
                ];
                let vol = dot(v1, cross(v2, v3));
                let mut pre = if vol < c.vol_lower {
                    c.weight * (vol - c.vol_lower)
                } else if vol > c.vol_upper {
                    c.weight * (vol - c.vol_upper)
                } else {
                    continue;
                };
                if corrected {
                    pre *= 2.0;
                }
                let (x, y, zz) = (0, 1, 2);
                // `grad += pre * (a * b - c * d)`, contracted as RDKit's wheel does.
                let mut acc = |k: usize, a: f64, b: f64, c: f64, d: f64| {
                    grad[k] = fmadd(pre, fmadd(a, b, -(c * d)), grad[k]);
                };
                acc(dim * i1, v2[y], v3[zz], v3[y], v2[zz]);
                acc(dim * i1 + 1, v3[x], v2[zz], v2[x], v3[zz]);
                acc(dim * i1 + 2, v2[x], v3[y], v3[x], v2[y]);
                acc(dim * i2, v3[y], v1[zz], v3[zz], v1[y]);
                acc(dim * i2 + 1, v3[zz], v1[x], v3[x], v1[zz]);
                acc(dim * i2 + 2, v3[x], v1[y], v3[y], v1[x]);
                acc(dim * i3, v2[zz], v1[y], v2[y], v1[zz]);
                acc(dim * i3 + 1, v2[x], v1[zz], v2[zz], v1[x]);
                acc(dim * i3 + 2, v2[y], v1[x], v2[x], v1[y]);
                // `grad += pre * (a * (b - c) + d * (e - f) + g * (h - i))`.
                let tri = |u: usize, w: usize| {
                    fmadd(
                        p(i3, u),
                        p(i1, w) - p(i2, w),
                        fmadd(
                            p(i1, u),
                            p(i2, w) - p(i3, w),
                            p(i2, u) * (p(i3, w) - p(i1, w)),
                        ),
                    )
                };
                grad[dim * i4] = fmadd(pre, tri(2, 1), grad[dim * i4]);
                grad[dim * i4 + 1] = fmadd(pre, tri(0, 2), grad[dim * i4 + 1]);
                grad[dim * i4 + 2] = fmadd(pre, tri(1, 0), grad[dim * i4 + 2]);
            }
        }
        if self.has_fourth {
            for &(i, w) in &self.fourth {
                let pid = i * 4 + 3;
                grad[pid] = if corrected {
                    grad[pid] + 2.0 * (w * pos[pid])
                } else {
                    fmadd(w, pos[pid], grad[pid])
                };
            }
        }
    }

    /// `ForceField::minimize(maxIts, forceTol)`: 0 converged, 1 more
    /// iterations needed, -1 line-search failure (RDKit throws).
    pub(crate) fn minimize(&self, pos: &mut [f64], max_its: u32, force_tol: f64) -> i32 {
        if self.is_empty() {
            return 0;
        }
        chematic_ff::rdkit_bfgs::bfgs_minimize(
            pos,
            force_tol,
            max_its,
            |p| self.energy(p),
            |p, g| {
                g.fill(0.0);
                self.grad(p, g);
                chematic_ff::rdkit_bfgs::scale_gradient(g)
            },
        )
    }
}

#[inline]
fn dist2<const DIM: usize>(a: &[f64; DIM], b: &[f64; DIM]) -> f64 {
    let mut d2 = 0.0;
    for k in 0..DIM {
        let d = a[k] - b[k];
        d2 = fmadd(d, d, d2);
    }
    d2
}

#[cfg(test)]
mod symm_mul_tests {
    use super::{SymmMatrix, fmadd, symm_mul};

    // RDKit's `multiply(SymmMatrix, Vector, Vector)` loop, as ported before
    // the row-wise column pass.
    fn reference(a: &SymmMatrix, x: &[f64], y: &mut [f64]) {
        let n = a.n;
        for i in 0..n {
            y[i] = 0.0;
            let mut id = i * (i + 1) / 2;
            for j in 0..=i {
                y[i] = fmadd(a.data[id], x[j], y[i]);
                id += 1;
            }
            id -= 1;
            for j in i + 1..n {
                id += j;
                y[i] = fmadd(a.data[id], x[j], y[i]);
            }
        }
    }

    #[test]
    fn row_wise_product_is_bit_identical_to_rdkit_loop() {
        let mut state: u64 = 0x9e37_79b9_7f4a_7c15;
        let mut next = || {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            (state >> 11) as f64 / (1u64 << 53) as f64 * 10.0 - 5.0
        };
        for n in [1usize, 2, 3, 8, 33, 90] {
            let mut a = SymmMatrix::new(n);
            for v in &mut a.data {
                *v = next();
            }
            let x: Vec<f64> = (0..n).map(|_| next()).collect();
            let (mut want, mut got) = (vec![1.0; n], vec![2.0; n]);
            reference(&a, &x, &mut want);
            symm_mul(&a, &x, &mut got);
            let bits = |v: &[f64]| v.iter().map(|x| x.to_bits()).collect::<Vec<_>>();
            assert_eq!(bits(&want), bits(&got), "n {n}");
        }
    }
}
