//! RDKit-compatible grid shape comparison (`rdShapeHelpers`).
//!
//! Ports RDKit 2026.09.3 `ShapeTanimotoDist`, `ShapeProtrudeDist` and
//! `ShapeTverskyIndex` (`Code/GraphMol/ShapeHelpers/ShapeUtils.cpp`,
//! `ShapeEncoder.cpp`, `Code/Geometry/UniformGrid3D.cpp`, `GridUtils.cpp`).
//!
//! Both conformers are placed in the principal-axis frame of the first one
//! (`MolTransforms::computeCanonicalTransform`, heavy atoms only; the axis
//! signs follow Eigen's iterative `SelfAdjointEigenSolver` with the Eigen 3.3
//! deflation test, as in RDKit's PyPI wheels), then
//! each heavy atom (all atoms with `ignore_hs = false`) is written into a
//! shared grid as a sphere of `vdw_scale × RDKit vdW radius` with fading
//! outer layers. The scores compare the summed grid values.
//!
//! Like RDKit, the shapes are compared where they are: align the conformers
//! first if that is wanted. RDKit's molecule-level `ShapeProtrudeDist`
//! always uses a 0.5 Å grid whatever `gridSpacing` says; the protrude
//! function here does the same so results stay identical.

use chematic_core::{AtomIdx, Molecule};

/// Grid settings shared by the three scores (RDKit defaults via `Default`).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct RdkitShapeGridOptions {
    /// Grid spacing in Å (RDKit `gridSpacing`, default 0.5).
    pub grid_spacing: f64,
    /// Bits per grid point: 1, 2, 4, 8 or 16 (RDKit `bitsPerPoint`,
    /// default 2 = `TWOBITVALUE`).
    pub bits_per_point: u32,
    /// Scale applied to the vdW radii (RDKit `vdwScale`, default 0.8).
    pub vdw_scale: f64,
    /// Thickness of each outer layer in Å (RDKit `stepSize`, default 0.25).
    pub step_size: f64,
    /// Number of outer layers; `-1` = one per grid value (RDKit `maxLayers`).
    pub max_layers: i32,
    /// Leave hydrogens out of the shapes (RDKit `ignoreHs`, default true).
    pub ignore_hs: bool,
}

impl Default for RdkitShapeGridOptions {
    fn default() -> Self {
        Self {
            grid_spacing: 0.5,
            bits_per_point: 2,
            vdw_scale: 0.8,
            step_size: 0.25,
            max_layers: -1,
            ignore_hs: true,
        }
    }
}

/// Why a shape score could not be computed.
#[derive(Debug, Clone, PartialEq, Eq)]
#[non_exhaustive]
pub enum RdkitShapeError {
    /// A molecule has no atoms.
    ZeroAtoms,
    /// `coords` does not have one row per atom.
    LengthMismatch { atoms: usize, rows: usize },
    /// A coordinate is NaN or infinite.
    NonFiniteCoordinate { atom_index: usize },
    /// The first molecule has no heavy atom to define the shared frame.
    NoHeavyAtoms,
    /// Grid spacing, step size or bits per point are out of range.
    InvalidOptions(&'static str),
    /// The grid would need more than 2^27 points.
    GridTooLarge { points: u64 },
}

impl std::fmt::Display for RdkitShapeError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::ZeroAtoms => write!(f, "molecule has no atoms"),
            Self::LengthMismatch { atoms, rows } => {
                write!(f, "expected {atoms} coordinate rows, got {rows}")
            }
            Self::NonFiniteCoordinate { atom_index } => {
                write!(f, "coordinate of atom {atom_index} is not finite")
            }
            Self::NoHeavyAtoms => write!(f, "the first molecule has no heavy atom"),
            Self::InvalidOptions(why) => write!(f, "invalid shape grid options: {why}"),
            Self::GridTooLarge { points } => {
                write!(f, "shape grid would need {points} points (limit 2^27)")
            }
        }
    }
}

impl std::error::Error for RdkitShapeError {}

/// `PeriodicTable::getRvdw` (RDKit 2026.09, index = atomic number).
#[rustfmt::skip]
const RVDW: [f64; 119] = [
    0.0, 1.2, 1.4, 2.2, 1.9, 1.8, 1.7, 1.6, 1.55, 1.5, 1.54, 2.4, 2.2, 2.1, 2.1, 1.95, 1.8, 1.8,
    1.88, 2.8, 2.4, 2.3, 2.15, 2.05, 2.05, 2.05, 2.05, 2.0, 2.0, 2.0, 2.1, 2.1, 2.1, 2.05, 1.9,
    1.9, 2.02, 2.9, 2.55, 2.4, 2.3, 2.15, 2.1, 2.05, 2.05, 2.0, 2.05, 2.1, 2.2, 2.2, 2.25, 2.2,
    2.1, 2.1, 2.16, 3.0, 2.7, 2.5, 2.48, 2.47, 2.45, 2.43, 2.42, 2.4, 2.38, 2.37, 2.35, 2.33, 2.32,
    2.3, 2.28, 2.27, 2.25, 2.2, 2.1, 2.05, 2.0, 2.0, 2.05, 2.1, 2.05, 2.2, 2.3, 2.3, 2.0, 2.0, 2.0,
    2.0, 2.0, 2.0, 2.4, 2.0, 2.3, 2.0, 2.0, 2.0, 2.0, 2.0, 2.0, 2.0, 2.0, 2.0, 2.0, 2.0, 2.0, 2.0,
    2.0, 2.0, 2.0, 2.0, 2.0, 2.0, 2.0, 2.0, 2.0, 2.0, 2.0, 2.0, 2.0,
];

const MAX_GRID_POINTS: u64 = 1 << 27;
const BOX_PADDING: f64 = 2.5;

pub(crate) struct Shape<'a> {
    /// Atomic numbers (0 for dummy atoms).
    pub(crate) z: Vec<usize>,
    pub(crate) coords: &'a [[f64; 3]],
}

impl<'a> Shape<'a> {
    pub(crate) fn new(mol: &Molecule, coords: &'a [[f64; 3]]) -> Result<Self, RdkitShapeError> {
        let n = mol.atom_count();
        if n == 0 {
            return Err(RdkitShapeError::ZeroAtoms);
        }
        if coords.len() != n {
            return Err(RdkitShapeError::LengthMismatch {
                atoms: n,
                rows: coords.len(),
            });
        }
        if let Some(i) = coords.iter().position(|p| !p.iter().all(|v| v.is_finite())) {
            return Err(RdkitShapeError::NonFiniteCoordinate { atom_index: i });
        }
        let z = (0..n)
            .map(|i| {
                let atom = mol.atom(AtomIdx(i as u32));
                if atom.wildcard {
                    0
                } else {
                    usize::from(atom.element.atomic_number()).min(118)
                }
            })
            .collect();
        Ok(Self { z, coords })
    }
}

// ---------------------------------------------------------------------------
// Eigen SelfAdjointEigenSolver<Matrix3d> (iterative path), so the axis
// signs of the canonical transform match RDKit.
// ---------------------------------------------------------------------------

/// Column-major 3×3, `q[col * 3 + row]` like Eigen's default storage.
fn eigen_self_adjoint_3(m: [[f64; 3]; 3]) -> ([f64; 3], [f64; 9]) {
    // mat = lower triangle, scaled to [-1, 1].
    let mut lower = [[0.0f64; 3]; 3];
    for (r, row) in lower.iter_mut().enumerate() {
        row[..=r].copy_from_slice(&m[r][..=r]);
    }
    let mut scale = lower.iter().flatten().fold(0.0f64, |a, v| a.max(v.abs()));
    if scale == 0.0 {
        scale = 1.0;
    }
    for row in &mut lower {
        for v in row.iter_mut() {
            *v /= scale;
        }
    }
    // tridiagonalization_inplace_selector<MatrixType, 3, false>
    let mut diag = [0.0f64; 3];
    let mut sub = [0.0f64; 2];
    let mut q = [0.0f64; 9];
    diag[0] = lower[0][0];
    let v1norm2 = lower[2][0] * lower[2][0];
    if v1norm2 <= f64::MIN_POSITIVE {
        diag[1] = lower[1][1];
        diag[2] = lower[2][2];
        sub[0] = lower[1][0];
        sub[1] = lower[2][1];
        q = [1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0];
    } else {
        let beta = (lower[1][0] * lower[1][0] + v1norm2).sqrt();
        let inv_beta = 1.0 / beta;
        let m01 = lower[1][0] * inv_beta;
        let m02 = lower[2][0] * inv_beta;
        let qq = 2.0 * m01 * lower[2][1] + m02 * (lower[2][2] - lower[1][1]);
        diag[1] = lower[1][1] + m02 * qq;
        diag[2] = lower[2][2] - m02 * qq;
        sub[0] = beta;
        sub[1] = lower[2][1] - m01 * qq;
        // mat << 1, 0, 0, 0, m01, m02, 0, m02, -m01 (row-major literal)
        let rows = [[1.0, 0.0, 0.0], [0.0, m01, m02], [0.0, m02, -m01]];
        for (r, row) in rows.iter().enumerate() {
            for (c, v) in row.iter().enumerate() {
                q[c * 3 + r] = *v;
            }
        }
    }
    // computeFromTridiagonal_impl
    let n = 3usize;
    let mut end = n - 1;
    let mut iter = 0usize;
    while end > 0 {
        for i in 0..end {
            // Eigen 3.3 deflation test (`isMuchSmallerThan` with 2 eps), which
            // RDKit's PyPI wheels use; Eigen 3.4's scaled test flips axis signs
            // on a few molecules.
            if sub[i].abs() <= (diag[i].abs() + diag[i + 1].abs()) * 2.0 * f64::EPSILON
                || sub[i].abs() <= f64::MIN_POSITIVE
            {
                sub[i] = 0.0;
            }
        }
        while end > 0 && sub[end - 1] == 0.0 {
            end -= 1;
        }
        if end == 0 {
            break;
        }
        iter += 1;
        if iter > 30 * n {
            break;
        }
        let mut start = end - 1;
        while start > 0 && sub[start - 1] != 0.0 {
            start -= 1;
        }
        tridiagonal_qr_step(&mut diag, &mut sub, start, end, &mut q);
    }
    // Sort ascending with column swaps (Eigen's selection sort).
    for i in 0..n - 1 {
        let mut k = 0usize;
        let mut best = diag[i];
        for (off, &v) in diag[i..].iter().enumerate() {
            if v < best {
                best = v;
                k = off;
            }
        }
        if k > 0 {
            diag.swap(i, i + k);
            for r in 0..3 {
                q.swap(i * 3 + r, (i + k) * 3 + r);
            }
        }
    }
    for d in &mut diag {
        *d *= scale;
    }
    (diag, q)
}

/// Eigen's `numext::hypot` (`positive_real_hypot`).
fn eigen_hypot(x: f64, y: f64) -> f64 {
    let (x, y) = (x.abs(), y.abs());
    let p = if x < y { y } else { x };
    if p == 0.0 {
        return 0.0;
    }
    let qp = (if y < x { y } else { x }) / p;
    p * (1.0 + qp * qp).sqrt()
}

fn make_givens(p: f64, q: f64) -> (f64, f64) {
    if q == 0.0 {
        (if p < 0.0 { -1.0 } else { 1.0 }, 0.0)
    } else if p == 0.0 {
        (0.0, if q < 0.0 { 1.0 } else { -1.0 })
    } else if p.abs() > q.abs() {
        let t = q / p;
        let mut u = (1.0 + t * t).sqrt();
        if p < 0.0 {
            u = -u;
        }
        let c = 1.0 / u;
        (c, -t * c)
    } else {
        let t = p / q;
        let mut u = (1.0 + t * t).sqrt();
        if q < 0.0 {
            u = -u;
        }
        let s = -1.0 / u;
        (-t * s, s)
    }
}

fn tridiagonal_qr_step(
    diag: &mut [f64; 3],
    sub: &mut [f64; 2],
    start: usize,
    end: usize,
    q: &mut [f64; 9],
) {
    // Eigen 3.3's shift (RDKit's PyPI wheels): no `e != 0` guard, and
    // Eigen's own `hypot`, not libm's.
    let td = (diag[end - 1] - diag[end]) * 0.5;
    let e = sub[end - 1];
    let mut mu = diag[end];
    if td == 0.0 {
        mu -= e.abs();
    } else {
        let e2 = e * e;
        let h = eigen_hypot(td, e);
        if e2 == 0.0 {
            mu -= (e / (td + if td > 0.0 { 1.0 } else { -1.0 })) * (e / h);
        } else {
            mu -= e2 / (td + if td > 0.0 { h } else { -h });
        }
    }
    let mut x = diag[start] - mu;
    let mut z = sub[start];
    let mut k = start;
    // Eigen 3.3 keeps going when z is 0 (3.4 stops there).
    while k < end {
        let (c, s) = make_givens(x, z);
        let sdk = s * diag[k] + c * sub[k];
        let dkp1 = s * sub[k] + c * diag[k + 1];
        diag[k] = c * (c * diag[k] - s * sub[k]) - s * (c * sub[k] - s * diag[k + 1]);
        diag[k + 1] = s * sdk + c * dkp1;
        sub[k] = c * sdk - s * dkp1;
        if k > start {
            sub[k - 1] = c * sub[k - 1] - s * z;
        }
        x = sub[k];
        if k < end - 1 {
            z = -s * sub[k + 1];
            sub[k + 1] *= c;
        }
        // Q = Q * G  (applyOnTheRight with the transposed rotation)
        if !(c == 1.0 && s == 0.0) {
            for r in 0..3 {
                let xi = q[k * 3 + r];
                let yi = q[(k + 1) * 3 + r];
                q[k * 3 + r] = c * xi - s * yi;
                q[(k + 1) * 3 + r] = s * xi + c * yi;
            }
        }
        k += 1;
    }
}

/// `MolTransforms::computeCanonicalTransform(conf)` with RDKit's defaults
/// (centroid, no covariance normalisation, hydrogens ignored). Row-major 3×4.
pub(crate) fn canonical_transform(shape: &Shape<'_>) -> Result<[[f64; 4]; 3], RdkitShapeError> {
    let heavy: Vec<usize> = (0..shape.z.len()).filter(|&i| shape.z[i] != 1).collect();
    if heavy.is_empty() {
        return Err(RdkitShapeError::NoHeavyAtoms);
    }
    let mut c = [0.0f64; 3];
    for &i in &heavy {
        for (a, cc) in c.iter_mut().enumerate() {
            *cc += shape.coords[i][a];
        }
    }
    for cc in &mut c {
        *cc /= heavy.len() as f64;
    }
    let mut t = [
        [1.0, 0.0, 0.0, 0.0],
        [0.0, 1.0, 0.0, 0.0],
        [0.0, 0.0, 1.0, 0.0],
    ];
    if shape.z.len() > 1 {
        let (mut xx, mut xy, mut xz, mut yy, mut yz, mut zz) = (0.0, 0.0, 0.0, 0.0, 0.0, 0.0);
        for &i in &heavy {
            let l = [
                shape.coords[i][0] - c[0],
                shape.coords[i][1] - c[1],
                shape.coords[i][2] - c[2],
            ];
            xx += 1.0 * l[0] * l[0];
            xy += 1.0 * l[0] * l[1];
            xz += 1.0 * l[0] * l[2];
            yy += 1.0 * l[1] * l[1];
            yz += 1.0 * l[1] * l[2];
            zz += 1.0 * l[2] * l[2];
        }
        let (vals, vecs) = eigen_self_adjoint_3([[xx, xy, xz], [xy, yy, yz], [xz, yz, zz]]);
        let mut order = [0usize, 1, 2];
        // std::sort descending; ties keep the solver's order.
        order.sort_by(|&a, &b| vals[b].total_cmp(&vals[a]));
        for (row, &col) in order.iter().enumerate() {
            for k in 0..3 {
                t[row][k] = vecs[col * 3 + k];
            }
        }
    }
    let test = t[0][2] * (t[1][0] * t[2][1] - t[2][0] * t[1][1])
        + t[1][2] * (t[2][0] * t[0][1] - t[2][1] * t[0][0])
        + t[2][2] * (t[0][0] * t[1][1] - t[1][0] * t[0][1]);
    if test < 0.0 {
        for v in &mut t[2][..3] {
            *v = -*v;
        }
    }
    let o = [-c[0], -c[1], -c[2]];
    for row in &mut t {
        row[3] = row[0] * o[0] + row[1] * o[1] + row[2] * o[2];
    }
    Ok(t)
}

pub(crate) fn apply(t: &[[f64; 4]; 3], p: &[f64; 3]) -> [f64; 3] {
    [
        t[0][0] * p[0] + t[0][1] * p[1] + t[0][2] * p[2] + t[0][3],
        t[1][0] * p[0] + t[1][1] * p[1] + t[1][2] * p[2] + t[1][3],
        t[2][0] * p[0] + t[2][1] * p[1] + t[2][2] * p[2] + t[2][3],
    ]
}

fn conf_box(coords: &[[f64; 3]], t: &[[f64; 4]; 3]) -> ([f64; 3], [f64; 3]) {
    let mut lo = [1.0e8f64; 3];
    let mut hi = [-1.0e8f64; 3];
    for p in coords {
        let q = apply(t, p);
        for a in 0..3 {
            hi[a] = hi[a].max(q[a]);
            lo[a] = lo[a].min(q[a]);
        }
    }
    for a in 0..3 {
        lo[a] -= BOX_PADDING;
        hi[a] += BOX_PADDING;
    }
    (lo, hi)
}

struct Grid {
    num: [usize; 3],
    spacing: f64,
    offset: [f64; 3],
    vals: Vec<u16>,
    max_val: u16,
}

impl Grid {
    fn point_index(&self, p: &[f64; 3]) -> Option<usize> {
        let mut idx = [0usize; 3];
        for a in 0..3 {
            let v = ((p[a] - self.offset[a]) / self.spacing + 0.5).floor();
            if v < 0.0 || v >= self.num[a] as f64 {
                return None;
            }
            idx[a] = v as usize;
        }
        Some(idx[2] * self.num[0] * self.num[1] + idx[1] * self.num[0] + idx[0])
    }

    /// `UniformGrid3D::setSphereOccupancy` (out-of-bound centres ignored).
    fn set_sphere(&mut self, center: &[f64; 3], radius: f64, step: f64, max_layers: i32) {
        if self.point_index(center).is_none() {
            return;
        }
        let g: Vec<f64> = (0..3)
            .map(|a| (center[a] - self.offset[a]) / self.spacing)
            .collect();
        let max_val = u32::from(self.max_val);
        let mut n_layers = max_val;
        let mut val_step = 1u32;
        if max_layers > 0 && max_layers <= n_layers as i32 {
            n_layers = max_layers as u32;
            val_step = (max_val + 1) / n_layers;
        }
        let bg_rad = radius / self.spacing;
        let g_step = step / self.spacing;
        let g_radius = bg_rad + f64::from(n_layers) * g_step;
        let g_rad2 = g_radius * g_radius;
        let bg_rad2 = bg_rad * bg_rad;
        let lo: Vec<i64> = g.iter().map(|v| (v - g_radius).ceil() as i64).collect();
        let hi: Vec<i64> = g.iter().map(|v| (v + g_radius).floor() as i64).collect();
        let [nx, ny, nz] = self.num.map(|v| v as i64);
        for k in lo[2]..=hi[2] {
            if k < 0 || k >= nz {
                continue;
            }
            let dz = k as f64 - g[2];
            let dz2 = dz * dz;
            let id1 = k * nx * ny;
            for j in lo[1]..=hi[1] {
                if j < 0 || j >= ny {
                    continue;
                }
                let dy = j as f64 - g[1];
                let dy2z2 = dy * dy + dz2;
                if dy2z2 >= g_rad2 {
                    continue;
                }
                let id2 = id1 + j * nx;
                for i in lo[0]..=hi[0] {
                    if i < 0 || i >= nx {
                        continue;
                    }
                    let slot = (id2 + i) as usize;
                    let oval = u32::from(self.vals[slot]);
                    if oval >= max_val {
                        continue;
                    }
                    let dx = i as f64 - g[0];
                    let d2 = dx * dx + dy2z2;
                    if d2 >= g_rad2 {
                        continue;
                    }
                    let val = if d2 < bg_rad2 {
                        max_val
                    } else {
                        let d = d2.sqrt();
                        let change = (((d - bg_rad) / g_step + 1.0) as u32).wrapping_mul(val_step);
                        max_val.saturating_sub(change)
                    };
                    if val > oval {
                        self.vals[slot] = val as u16;
                    }
                }
            }
        }
    }

    fn total(&self) -> u64 {
        self.vals.iter().map(|&v| u64::from(v)).sum()
    }
}

/// Encode both shapes on a shared grid; returns (total1, total2, L1 distance).
fn shape_grids(
    mol1: &Molecule,
    coords1: &[[f64; 3]],
    mol2: &Molecule,
    coords2: &[[f64; 3]],
    opts: &RdkitShapeGridOptions,
) -> Result<(u64, u64, u64), RdkitShapeError> {
    if !(opts.grid_spacing > 0.0 && opts.grid_spacing.is_finite()) {
        return Err(RdkitShapeError::InvalidOptions("grid_spacing must be > 0"));
    }
    if !(opts.step_size > 0.0 && opts.step_size.is_finite()) {
        return Err(RdkitShapeError::InvalidOptions("step_size must be > 0"));
    }
    if !matches!(opts.bits_per_point, 1 | 2 | 4 | 8 | 16) {
        return Err(RdkitShapeError::InvalidOptions(
            "bits_per_point must be 1, 2, 4, 8 or 16",
        ));
    }
    if !opts.vdw_scale.is_finite() {
        return Err(RdkitShapeError::InvalidOptions("vdw_scale must be finite"));
    }
    let s1 = Shape::new(mol1, coords1)?;
    let s2 = Shape::new(mol2, coords2)?;
    let t = canonical_transform(&s1)?;
    let (lo1, hi1) = conf_box(coords1, &t);
    let (lo2, hi2) = conf_box(coords2, &t);
    let mut lo = [0.0; 3];
    let mut dims = [0.0; 3];
    for a in 0..3 {
        lo[a] = lo1[a].min(lo2[a]);
        dims[a] = hi1[a].max(hi2[a]) - lo[a];
    }
    let num = dims.map(|d| (d / opts.grid_spacing + 0.5).floor() as usize);
    let points = num.iter().map(|&v| v as u64).product::<u64>();
    if points > MAX_GRID_POINTS {
        return Err(RdkitShapeError::GridTooLarge { points });
    }
    let max_val = ((1u32 << opts.bits_per_point) - 1) as u16;
    let mut grids = Vec::with_capacity(2);
    for s in [&s1, &s2] {
        let mut g = Grid {
            num,
            spacing: opts.grid_spacing,
            offset: lo,
            vals: vec![0; points as usize],
            max_val,
        };
        for (i, &z) in s.z.iter().enumerate() {
            if z == 1 && opts.ignore_hs {
                continue;
            }
            let p = apply(&t, &s.coords[i]);
            g.set_sphere(
                &p,
                opts.vdw_scale * RVDW[z],
                opts.step_size,
                opts.max_layers,
            );
        }
        grids.push(g);
    }
    let dist = grids[0]
        .vals
        .iter()
        .zip(&grids[1].vals)
        .map(|(a, b)| u64::from(a.abs_diff(*b)))
        .sum();
    Ok((grids[0].total(), grids[1].total(), dist))
}

/// RDKit `rdShapeHelpers.ShapeTanimotoDist`.
pub fn rdkit_shape_tanimoto_distance(
    mol1: &Molecule,
    coords1: &[[f64; 3]],
    mol2: &Molecule,
    coords2: &[[f64; 3]],
    opts: &RdkitShapeGridOptions,
) -> Result<f64, RdkitShapeError> {
    let (t1, t2, dist) = shape_grids(mol1, coords1, mol2, coords2, opts)?;
    let inter = 0.5 * (t1 + t2 - dist) as f64;
    Ok(dist as f64 / (dist as f64 + inter))
}

/// RDKit `rdShapeHelpers.ShapeProtrudeDist`. With `allow_reordering`
/// (RDKit default true) the smaller shape is measured against the larger.
/// The grid spacing is always 0.5 Å, as in RDKit's molecule-level function.
pub fn rdkit_shape_protrude_distance(
    mol1: &Molecule,
    coords1: &[[f64; 3]],
    mol2: &Molecule,
    coords2: &[[f64; 3]],
    opts: &RdkitShapeGridOptions,
    allow_reordering: bool,
) -> Result<f64, RdkitShapeError> {
    let opts = RdkitShapeGridOptions {
        grid_spacing: 0.5,
        ..*opts
    };
    let (mut t1, mut t2, dist) = shape_grids(mol1, coords1, mol2, coords2, &opts)?;
    if allow_reordering && t2 < t1 {
        std::mem::swap(&mut t1, &mut t2);
    }
    let intersect = (t1 + t2 - dist) / 2;
    Ok((t1 as f64 - intersect as f64) / t1 as f64)
}

/// RDKit `rdShapeHelpers.ShapeTverskyIndex(mol1, mol2, alpha, beta)`.
pub fn rdkit_shape_tversky_index(
    mol1: &Molecule,
    coords1: &[[f64; 3]],
    mol2: &Molecule,
    coords2: &[[f64; 3]],
    alpha: f64,
    beta: f64,
    opts: &RdkitShapeGridOptions,
) -> Result<f64, RdkitShapeError> {
    let (t1, t2, dist) = shape_grids(mol1, coords1, mol2, coords2, opts)?;
    let inter = 0.5 * (t1 + t2 - dist) as f64;
    Ok(inter / (alpha * (t1 as f64 - inter) + beta * (t2 as f64 - inter) + inter))
}

/// RDKit `MolTransforms::computeCanonicalTransform(conf)` (centroid and
/// principal axes of the non-hydrogen atoms): rows of the 3x4 transform.
#[doc(hidden)]
pub fn rdkit_canonical_transform(
    mol: &Molecule,
    coords: &[[f64; 3]],
) -> Result<[[f64; 4]; 3], RdkitShapeError> {
    canonical_transform(&Shape::new(mol, coords)?)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn eigen_port_orders_ascending_and_reconstructs() {
        let m = [[4.0, 1.0, 0.5], [1.0, 3.0, 0.2], [0.5, 0.2, 1.0]];
        let (vals, q) = eigen_self_adjoint_3(m);
        assert!(vals[0] <= vals[1] && vals[1] <= vals[2]);
        for (c, &l) in vals.iter().enumerate() {
            for r in 0..3 {
                let mv: f64 = (0..3).map(|k| m[r][k] * q[c * 3 + k]).sum();
                assert!((mv - l * q[c * 3 + r]).abs() < 1e-12);
            }
        }
        let (vals, _) = eigen_self_adjoint_3([[2.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 0.0]]);
        assert_eq!(vals, [0.0, 1.0, 2.0]);
        let (vals, _) = eigen_self_adjoint_3([[0.0; 3]; 3]);
        assert_eq!(vals, [0.0, 0.0, 0.0]);
    }

    #[test]
    fn givens_cases() {
        assert_eq!(make_givens(-2.0, 0.0), (-1.0, 0.0));
        assert_eq!(make_givens(0.0, -2.0), (0.0, 1.0));
        assert_eq!(make_givens(0.0, 2.0), (0.0, -1.0));
        let (c, s) = make_givens(-3.0, 1.0);
        assert!((c * c + s * s - 1.0).abs() < 1e-15);
        let (c, s) = make_givens(1.0, -3.0);
        assert!((c * c + s * s - 1.0).abs() < 1e-15);
    }

    #[test]
    fn canonical_transform_is_rigid() {
        let mol = chematic_smiles::parse("CCO").unwrap();
        let coords = [[0.0, 0.0, 0.0], [1.5, 0.2, 0.0], [2.1, 1.4, 0.3]];
        let t = rdkit_canonical_transform(&mol, &coords).unwrap();
        for r in 0..3 {
            let norm: f64 = (0..3).map(|c| t[r][c] * t[r][c]).sum();
            assert!((norm - 1.0).abs() < 1e-9, "{t:?}");
        }
        assert!(rdkit_canonical_transform(&mol, &coords[..2]).is_err());
    }
}

#[cfg(test)]
mod grid_boundary_tests {
    use super::*;

    #[test]
    fn clipping_keeps_only_the_overlap_with_the_allocated_grid() {
        let grid = |edge: usize, offset| Grid {
            num: [edge; 3],
            spacing: 1.0,
            offset: [offset; 3],
            vals: vec![0; edge.pow(3)],
            max_val: 3,
        };
        let mut clipped = grid(3, 0.0);
        let mut full = grid(7, -2.0);
        for g in [&mut clipped, &mut full] {
            g.set_sphere(&[1.0; 3], 2.0, 0.5, -1);
        }
        assert!(full.total() > clipped.total());
        assert!(clipped.total() > 0);
        for x in 0..3 {
            for y in 0..3 {
                for z in 0..3 {
                    let point = [x as f64, y as f64, z as f64];
                    let small = clipped.vals[clipped.point_index(&point).unwrap()];
                    let large = full.vals[full.point_index(&point).unwrap()];
                    assert_eq!(small, large, "at {point:?}");
                }
            }
        }

        let before = clipped.vals.clone();
        clipped.set_sphere(&[-1.0, 1.0, 1.0], 2.0, 0.5, -1);
        assert_eq!(clipped.vals, before);
    }

    #[test]
    fn protrusion_can_reorder_a_contained_shape() {
        let mol = chematic_smiles::parse("C").unwrap();
        let larger = chematic_smiles::parse("CC").unwrap();
        let one = [[0., 0., 0.]];
        let both = [[0., 0., 0.], [1.5, 0., 0.]];
        let opts = RdkitShapeGridOptions::default();
        let ordered =
            rdkit_shape_protrude_distance(&larger, &both, &mol, &one, &opts, false).unwrap();
        let reordered =
            rdkit_shape_protrude_distance(&larger, &both, &mol, &one, &opts, true).unwrap();
        assert!(ordered > 0.0);
        assert_eq!(reordered, 0.0);
    }
}
