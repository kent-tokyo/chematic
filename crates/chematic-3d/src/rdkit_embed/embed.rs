//! `DGeomHelpers::EmbeddingOps::embedPoints` and its checks.

use super::dg::{
    BoundsMatrix, ChiralSet, DgField, SymmMatrix, chiral_volume, compute_initial_coords, cross,
    dot, pick_random_dist_mat,
};
use super::rng::MinstdRand;

const ERROR_TOL: f64 = 0.00001;
const MAX_MINIMIZED_E_PER_ATOM: f64 = 0.05;
const MIN_TETRAHEDRAL_CHIRAL_VOL: f64 = 0.50;
const TETRAHEDRAL_CENTERINVOLUME_TOL: f64 = 0.30;

/// The subset of `EmbedParameters` the numeric pipeline reads.
#[derive(Clone, Debug)]
pub struct EmbedParams {
    pub max_iterations: u32,
    pub random_seed: i32,
    pub rand_neg_eig: bool,
    pub num_zero_fail: u32,
    pub optimizer_force_tol: f64,
    pub enforce_chirality: bool,
    pub basin_thresh: f64,
}

impl Default for EmbedParams {
    fn default() -> Self {
        EmbedParams {
            max_iterations: 0,
            random_seed: 42,
            rand_neg_eig: true,
            num_zero_fail: 1,
            optimizer_force_tol: 1e-3,
            enforce_chirality: true,
            basin_thresh: 5.0,
        }
    }
}

/// Attempt-level `EmbedParameters` beyond [`EmbedParams`].
#[derive(Clone, Debug, Default)]
pub(crate) struct AttemptControl {
    /// `useRandomCoords`: start each attempt from uniform random coordinates
    /// in a box of this edge length instead of metric-matrix embedding.
    pub random_box: Option<f64>,
    /// `timeout`: no new attempt starts, and the fourth-dimension
    /// minimization stops, once this instant has passed.
    pub deadline: Option<Deadline>,
}

/// Wall-clock deadline of an embedding call (`timeout`). WASM has no clock,
/// so a deadline cannot be set there.
#[cfg(not(all(target_arch = "wasm32", target_os = "unknown")))]
pub(crate) type Deadline = std::time::Instant;
#[cfg(all(target_arch = "wasm32", target_os = "unknown"))]
pub(crate) type Deadline = std::convert::Infallible;

pub(crate) fn past_deadline(deadline: Option<&Deadline>) -> bool {
    #[cfg(not(all(target_arch = "wasm32", target_os = "unknown")))]
    {
        deadline.is_some_and(|d| std::time::Instant::now() > *d)
    }
    #[cfg(all(target_arch = "wasm32", target_os = "unknown"))]
    {
        let _ = deadline;
        false
    }
}

/// RDKit 2026.09.3 `EmbedFailureCauses`, in enum order.
pub const RDKIT_EMBED_FAILURE_CAUSES: [&str; 15] = [
    "INITIAL_COORDS",
    "FIRST_MINIMIZATION",
    "CHECK_TETRAHEDRAL_CENTERS",
    "CHECK_CHIRAL_CENTERS",
    "MINIMIZE_FOURTH_DIMENSION",
    "ETK_MINIMIZATION",
    "FINAL_CHIRAL_BOUNDS",
    "FINAL_CENTER_IN_VOLUME",
    "LINEAR_DOUBLE_BOND",
    "BAD_DOUBLE_BOND_STEREO",
    "CHECK_CHIRAL_CENTERS2",
    "EXCEEDED_TIMEOUT",
    "MINIMIZATION",
    "KTERM_VIOLATION",
    "CLASH",
];

/// Per-cause failure counts (`EmbedParameters::failures`).
pub(crate) type FailureCounts = [u32; 15];
pub(crate) const INITIAL_COORDS: usize = 0;
pub(crate) const FIRST_MINIMIZATION: usize = 1;
pub(crate) const CHECK_TETRAHEDRAL_CENTERS: usize = 2;
pub(crate) const CHECK_CHIRAL_CENTERS: usize = 3;
pub(crate) const MINIMIZE_FOURTH_DIMENSION: usize = 4;
pub(crate) const ETK_MINIMIZATION: usize = 5;
pub(crate) const FINAL_CHIRAL_BOUNDS: usize = 6;
pub(crate) const FINAL_CENTER_IN_VOLUME: usize = 7;
pub(crate) const LINEAR_DOUBLE_BOND: usize = 8;
pub(crate) const BAD_DOUBLE_BOND_STEREO: usize = 9;
pub(crate) const CHECK_CHIRAL_CENTERS2: usize = 10;
pub(crate) const EXCEEDED_TIMEOUT: usize = 11;

/// Everything `embedPoints` needs about one fragment.
pub struct EmbedArgs<'a> {
    pub mmat: &'a BoundsMatrix,
    pub chiral_centers: &'a [ChiralSet],
    pub tetrahedral_centers: &'a [ChiralSet],
    /// (neighbor, atom, double-bond partner).
    pub double_bond_ends: &'a [(usize, usize, usize)],
    /// ([controlling atoms], +1 trans / -1 cis).
    pub stereo_double_bonds: &'a [([usize; 4], i32)],
    /// The (ET)(K)DG stage: minimizes the 3D positions in place and
    /// returns the planarity verdict; `None` for plain DG.
    #[allow(clippy::type_complexity)]
    pub exp_torsions: Option<&'a dyn Fn(&mut [[f64; 3]]) -> Result<bool, EmbedError>>,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub enum EmbedError {
    /// RDKit throws an invariant violation ("bad direction in linearSearch").
    BadDirection,
    /// RDKit throws ("Cannot normalize a zero length vector").
    ZeroLengthVector,
}

/// Map RDKit's minimizer status, turning its thrown invariant into an error.
pub(crate) fn check_status(status: i32) -> Result<i32, EmbedError> {
    if status < 0 {
        Err(EmbedError::BadDirection)
    } else {
        Ok(status)
    }
}

fn p3(pos: &[f64], dim: usize, i: usize) -> [f64; 3] {
    [pos[i * dim], pos[i * dim + 1], pos[i * dim + 2]]
}

fn sub(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

fn length(a: [f64; 3]) -> f64 {
    (a[0] * a[0] + a[1] * a[1] + a[2] * a[2]).sqrt()
}

fn normalized(a: [f64; 3]) -> Result<[f64; 3], EmbedError> {
    let l = length(a);
    if l < 1e-16 {
        return Err(EmbedError::ZeroLengthVector);
    }
    Ok([a[0] / l, a[1] / l, a[2] / l])
}

fn volume_test(c: &ChiralSet, pos: &[f64], dim: usize) -> Result<bool, EmbedError> {
    let p0 = p3(pos, dim, c.idx[0]);
    let v1 = normalized(sub(p0, p3(pos, dim, c.idx[1])))?;
    let v2 = normalized(sub(p0, p3(pos, dim, c.idx[2])))?;
    let v3 = normalized(sub(p0, p3(pos, dim, c.idx[3])))?;
    let v4 = normalized(sub(p0, p3(pos, dim, c.idx[4])))?;
    let vol_scale = if c.in_fused_small_rings { 0.25 } else { 1.0 };
    let lim = vol_scale * MIN_TETRAHEDRAL_CHIRAL_VOL;
    if dot(cross(v1, v2), v3).abs() < lim {
        return Ok(false);
    }
    if dot(cross(v1, v2), v4).abs() < lim {
        return Ok(false);
    }
    if dot(cross(v1, v3), v4).abs() < lim {
        return Ok(false);
    }
    Ok(dot(cross(v2, v3), v4).abs() >= lim)
}

fn same_side(
    v1: [f64; 3],
    v2: [f64; 3],
    v3: [f64; 3],
    v4: [f64; 3],
    p0: [f64; 3],
    tol: f64,
) -> bool {
    // RDKit 2026.09.2: compare unit vectors, and treat a point within
    // `tol / 2` of the plane as inside the volume.
    let normal = normalize(cross(sub(v2, v1), sub(v3, v1)));
    let d1 = dot(normal, normalize(sub(v4, v1)));
    if d1.abs() < tol {
        return false;
    }
    let d2 = dot(normal, normalize(sub(p0, v1)));
    if d2.abs() < tol / 2.0 {
        return true;
    }
    d1 * d2 > 0.0
}

/// `Point3D::normalize` (component-wise division by the length).
fn normalize(a: [f64; 3]) -> [f64; 3] {
    let l = length(a);
    [a[0] / l, a[1] / l, a[2] / l]
}

fn center_in_volume(c: &ChiralSet, pos: &[f64], dim: usize, tol: f64) -> bool {
    if c.idx[0] == c.idx[4] {
        return true;
    }
    let [p0, p1, p2, p3_, p4] = c.idx.map(|i| p3(pos, dim, i));
    same_side(p1, p2, p3_, p4, p0, tol)
        && same_side(p2, p3_, p4, p1, p0, tol)
        && same_side(p3_, p4, p1, p2, p0, tol)
        && same_side(p4, p1, p2, p3_, p0, tol)
}

fn bounds_fulfilled(atoms: &[usize], mmat: &BoundsMatrix, pos: &[f64], dim: usize) -> bool {
    for i in 0..atoms.len() - 1 {
        for j in i + 1..atoms.len() {
            let (a1, a2) = (atoms[i], atoms[j]);
            let d2 = length(sub(p3(pos, dim, a1), p3(pos, dim, a2)));
            let lb = mmat.lower(a1, a2);
            let ub = mmat.upper(a1, a2);
            if (d2 < lb && (d2 - lb).abs() > 0.1 * ub) || (d2 > ub && (d2 - ub).abs() > 0.1 * ub) {
                return false;
            }
        }
    }
    true
}

fn check_chiral_centers(pos: &[f64], dim: usize, args: &EmbedArgs) -> bool {
    for c in args.chiral_centers {
        let vol = chiral_volume(c.idx[1], c.idx[2], c.idx[3], c.idx[4], pos, dim);
        let lb = c.vol_lower;
        let ub = c.vol_upper;
        // RDKit also accepts `haveOppositeSign(vol, bound)`, but an opposite
        // sign already makes `vol / bound` negative, hence below 0.8.
        if (lb > 0.0 && vol < lb && vol / lb < 0.8) || (ub < 0.0 && vol > ub && vol / ub < 0.8) {
            return false;
        }
    }
    true
}

fn first_minimization(
    pos: &mut [f64],
    dim: usize,
    args: &EmbedArgs,
    p: &EmbedParams,
) -> Result<bool, EmbedError> {
    let field = DgField::new(
        args.mmat,
        dim,
        args.chiral_centers,
        1.0,
        0.1,
        p.basin_thresh,
    );
    if field.energy(pos) > ERROR_TOL {
        let mut need_more = 1;
        while need_more != 0 {
            need_more = check_status(field.minimize(pos, 400, p.optimizer_force_tol))?;
        }
    }
    let local_e = field.energy(pos);
    let n = pos.len() / dim;
    Ok(local_e / (n as f64) < MAX_MINIMIZED_E_PER_ATOM)
}

fn minimize_fourth_dimension(
    pos: &mut [f64],
    dim: usize,
    args: &EmbedArgs,
    p: &EmbedParams,
    deadline: Option<&Deadline>,
) -> Result<bool, EmbedError> {
    let field = DgField::new(
        args.mmat,
        dim,
        args.chiral_centers,
        0.2,
        1.0,
        p.basin_thresh,
    );
    if field.energy(pos) > ERROR_TOL {
        let mut need_more = 1;
        while need_more != 0 {
            if past_deadline(deadline) {
                return Ok(false);
            }
            need_more = check_status(field.minimize(pos, 200, p.optimizer_force_tol))?;
        }
    }
    Ok(true)
}

fn double_bond_geometry_checks(
    pos: &[f64],
    dim: usize,
    args: &EmbedArgs,
) -> Result<bool, EmbedError> {
    double_bond_geometry_checks_with_tolerance(pos, dim, args, 1e-3)
}

pub(super) fn double_bond_geometry_checks_with_tolerance(
    pos: &[f64],
    dim: usize,
    args: &EmbedArgs,
    tolerance: f64,
) -> Result<bool, EmbedError> {
    for &(a0, a1, a2) in args.double_bond_ends {
        let p0 = p3(pos, dim, a0);
        let p1 = p3(pos, dim, a1);
        let p2 = p3(pos, dim, a2);
        let v1 = normalized(sub(p1, p0))?;
        let v2 = normalized(sub(p1, p2))?;
        if dot(v1, v2) + 1.0 < tolerance {
            return Ok(false);
        }
    }
    Ok(true)
}

/// `RDGeom::computeDihedralAngle` (`Point3D::angleTo` of the normals).
fn dihedral_angle(p1: [f64; 3], p2: [f64; 3], p3_: [f64; 3], p4: [f64; 3]) -> f64 {
    let beg_end = sub(p3_, p2);
    let beg_nbr = sub(p1, p2);
    let crs1 = cross(beg_nbr, beg_end);
    let end_nbr = sub(p4, p3_);
    let crs2 = cross(end_nbr, beg_end);
    let lsq = dot(crs1, crs1) * dot(crs2, crs2);
    let mut d = dot(crs1, crs2);
    d /= lsq.sqrt();
    if d <= -1.0 {
        return std::f64::consts::PI;
    }
    if d >= 1.0 {
        return 0.0;
    }
    d.acos()
}

fn double_bond_stereo_checks(pos: &[f64], dim: usize, args: &EmbedArgs) -> bool {
    for (atoms, sign) in args.stereo_double_bonds {
        let [a0, a1, a2, a3] = atoms.map(|i| p3(pos, dim, i));
        let d = dihedral_angle(a0, a1, a2, a3);
        if (d - std::f64::consts::FRAC_PI_2) * (*sign as f64) < 0.0 {
            return false;
        }
    }
    true
}

fn final_chiral_checks(pos: &[f64], dim: usize, args: &EmbedArgs) -> bool {
    final_chiral_failure(pos, dim, args).is_none()
}

/// `finalChiralChecks`, returning the failure cause RDKit records.
fn final_chiral_failure(pos: &[f64], dim: usize, args: &EmbedArgs) -> Option<usize> {
    if !check_chiral_centers(pos, dim, args) {
        return Some(CHECK_CHIRAL_CENTERS2);
    }
    let mut atoms = std::collections::BTreeSet::new();
    for c in args.chiral_centers {
        if c.idx[0] != c.idx[4] {
            atoms.extend(c.idx);
        }
    }
    let atoms: Vec<usize> = atoms.into_iter().collect();
    if !atoms.is_empty() && !bounds_fulfilled(&atoms, args.mmat, pos, dim) {
        return Some(FINAL_CHIRAL_BOUNDS);
    }
    (!args
        .chiral_centers
        .iter()
        .all(|c| center_in_volume(c, pos, dim, 0.1)))
    .then_some(FINAL_CENTER_IN_VOLUME)
}

pub(super) fn validate_tetrahedral_centers(
    pos: &[f64],
    dim: usize,
    centers: &[ChiralSet],
) -> Result<bool, EmbedError> {
    for center in centers {
        if !volume_test(center, pos, dim)?
            || !center_in_volume(center, pos, dim, TETRAHEDRAL_CENTERINVOLUME_TOL)
        {
            return Ok(false);
        }
    }
    Ok(true)
}

fn apply_etk_stage<F>(
    pos: &mut [f64],
    dim: usize,
    atom_count: usize,
    etk: &F,
) -> Result<bool, EmbedError>
where
    F: Fn(&mut [[f64; 3]]) -> Result<bool, EmbedError> + ?Sized,
{
    let mut coords: Vec<[f64; 3]> = (0..atom_count).map(|i| p3(pos, dim, i)).collect();
    let accepted = etk(&mut coords)?;
    for (i, point) in coords.iter().enumerate() {
        pos[i * dim..i * dim + 3].copy_from_slice(point);
    }
    Ok(accepted)
}

fn embed_attempt(
    n: usize,
    dim: usize,
    dist: &mut SymmMatrix,
    pos: &mut [f64],
    rng: &mut MinstdRand,
    args: &EmbedArgs,
    params: &EmbedParams,
    only_initial_embedding: bool,
    control: &AttemptControl,
    failures: &mut FailureCounts,
) -> Result<bool, EmbedError> {
    let mut accepted = initial_coords(dim, dist, pos, rng, args, params, control)?;
    let mut record = |accepted: bool, cause: usize| {
        if !accepted {
            failures[cause] += 1;
        }
        accepted
    };
    if !record(accepted, INITIAL_COORDS) {
        return Ok(false);
    }
    if only_initial_embedding {
        return Ok(true);
    }
    accepted = record(
        first_minimization(pos, dim, args, params)?,
        FIRST_MINIMIZATION,
    );
    if accepted {
        accepted = record(
            validate_tetrahedral_centers(pos, dim, args.tetrahedral_centers)?,
            CHECK_TETRAHEDRAL_CENTERS,
        );
    }
    if accepted && params.enforce_chirality && !args.chiral_centers.is_empty() {
        accepted = record(check_chiral_centers(pos, dim, args), CHECK_CHIRAL_CENTERS);
    }
    if accepted && (!args.chiral_centers.is_empty() || control.random_box.is_some()) {
        let deadline = control.deadline.as_ref();
        accepted = minimize_fourth_dimension(pos, dim, args, params, deadline)?;
        let cause = if past_deadline(deadline) {
            EXCEEDED_TIMEOUT
        } else {
            MINIMIZE_FOURTH_DIMENSION
        };
        accepted = record(accepted, cause);
    }
    if accepted && let Some(etk) = args.exp_torsions {
        accepted = record(apply_etk_stage(pos, dim, n, etk)?, ETK_MINIMIZATION);
    }
    if accepted {
        accepted = record(
            double_bond_geometry_checks(pos, dim, args)?,
            LINEAR_DOUBLE_BOND,
        );
    }
    if accepted
        && params.enforce_chirality
        && let Some(cause) = final_stereo_failure(pos, dim, args)
    {
        record(false, cause);
        return Ok(false);
    }
    Ok(accepted)
}

/// The starting coordinates of one attempt: uniform random coordinates
/// (`DistGeom::computeRandomCoords`, every dimension) or metric-matrix
/// embedding of a random distance matrix.
fn initial_coords(
    dim: usize,
    dist: &mut SymmMatrix,
    pos: &mut [f64],
    rng: &mut MinstdRand,
    args: &EmbedArgs,
    params: &EmbedParams,
    control: &AttemptControl,
) -> Result<bool, EmbedError> {
    if let Some(box_size) = control.random_box {
        for x in pos.iter_mut() {
            *x = box_size * (rng.next_f64() - 0.5);
        }
        return Ok(true);
    }
    pick_random_dist_mat(args.mmat, dist, rng);
    compute_initial_coords(
        dist,
        pos,
        dim,
        rng,
        params.rand_neg_eig,
        params.num_zero_fail,
    )
    .map_err(|_| EmbedError::ZeroLengthVector)
}

/// The failure cause of RDKit's final chirality and double-bond stereo
/// checks, if any.
fn final_stereo_failure(pos: &[f64], dim: usize, args: &EmbedArgs) -> Option<usize> {
    if !args.chiral_centers.is_empty()
        && let Some(cause) = final_chiral_failure(pos, dim, args)
    {
        return Some(cause);
    }
    (!args.stereo_double_bonds.is_empty() && !double_bond_stereo_checks(pos, dim, args))
        .then_some(BAD_DOUBLE_BOND_STEREO)
}

pub(super) fn final_stereo_checks(pos: &[f64], dim: usize, args: &EmbedArgs) -> bool {
    if !args.chiral_centers.is_empty() && !final_chiral_checks(pos, dim, args) {
        return false;
    }
    args.stereo_double_bonds.is_empty() || double_bond_stereo_checks(pos, dim, args)
}

/// `EmbeddingOps::embedPoints`: positions (`n * dim`) on success.
fn embed_points_impl(
    n: usize,
    args: &EmbedArgs,
    params: &EmbedParams,
    seed: i32,
    only_initial_embedding: bool,
    control: &AttemptControl,
    failures: &mut FailureCounts,
) -> Result<Option<Vec<f64>>, EmbedError> {
    // RDKit embeds in four dimensions with chiral centers or random starts.
    let dim = if args.chiral_centers.is_empty() && control.random_box.is_none() {
        3
    } else {
        4
    };
    let max_iterations = if params.max_iterations == 0 {
        10 * n as u32
    } else {
        params.max_iterations
    };
    let mut dist = SymmMatrix::new(n);
    let mut rng = MinstdRand::new(seed as u32);
    let mut pos = vec![0.0; n * dim];
    let mut got = false;
    let mut iter = 0;
    while !got && iter < max_iterations {
        if past_deadline(control.deadline.as_ref()) {
            return Ok(None);
        }
        iter += 1;
        got = embed_attempt(
            n,
            dim,
            &mut dist,
            &mut pos,
            &mut rng,
            args,
            params,
            only_initial_embedding,
            control,
            failures,
        )?;
    }
    if !got {
        return Ok(None);
    }
    Ok(Some((0..n).flat_map(|i| p3(&pos, dim, i)).collect()))
}

/// `EmbeddingOps::embedPoints`: positions (`n * dim`) after the complete
/// distance-geometry and ETKDG pipeline.
pub fn embed_points(
    n: usize,
    args: &EmbedArgs,
    params: &EmbedParams,
    seed: i32,
) -> Result<Option<Vec<f64>>, EmbedError> {
    embed_points_impl(
        n,
        args,
        params,
        seed,
        false,
        &AttemptControl::default(),
        &mut [0; 15],
    )
}

/// [`embed_points`] / [`embed_initial_points`] with the `EmbedParameters`
/// that [`EmbedParams`] does not carry.
pub(crate) fn embed_points_with_control(
    n: usize,
    args: &EmbedArgs,
    params: &EmbedParams,
    seed: i32,
    only_initial_embedding: bool,
    control: &AttemptControl,
    failures: &mut FailureCounts,
) -> Result<Option<Vec<f64>>, EmbedError> {
    embed_points_impl(
        n,
        args,
        params,
        seed,
        only_initial_embedding,
        control,
        failures,
    )
}

/// RDKit 2026.09.1's `onlyInitialEmbedding` boundary: positions immediately
/// after random-distance metric embedding, before the first minimization.
pub fn embed_initial_points(
    n: usize,
    args: &EmbedArgs,
    params: &EmbedParams,
    seed: i32,
) -> Result<Option<Vec<f64>>, EmbedError> {
    embed_points_impl(
        n,
        args,
        params,
        seed,
        true,
        &AttemptControl::default(),
        &mut [0; 15],
    )
}

#[cfg(test)]
mod helper_tests {
    use super::*;

    #[test]
    fn status_vectors_and_dihedral_limits() {
        assert!(check_status(-1).is_err());
        assert_eq!(check_status(0).unwrap(), 0);
        assert!(normalized([0.0, 0.0, 0.0]).is_err());
        // Exactly planar cis / trans arrangements hit the clamped ends.
        let cis = dihedral_angle(
            [0.0, 1.0, 0.0],
            [0.0, 0.0, 0.0],
            [1.0, 0.0, 0.0],
            [1.0, 1.0, 0.0],
        );
        assert!(cis.abs() < 1e-6, "{cis}");
        let trans = dihedral_angle(
            [0.0, 1.0, 0.0],
            [0.0, 0.0, 0.0],
            [1.0, 0.0, 0.0],
            [1.0, -1.0, 0.0],
        );
        assert!((trans - std::f64::consts::PI).abs() < 1e-6, "{trans}");
        // A point on the reference plane is inside; a degenerate fourth
        // point is never on the same side.
        let (a, b, c) = ([0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]);
        assert!(same_side(a, b, c, [0.0, 0.0, 1.0], [0.3, 0.3, 0.0], 0.1));
        assert!(!same_side(a, b, c, [0.5, 0.5, 0.0], [0.0, 0.0, 1.0], 0.1));
        // A flat chiral centre fails the volume test.
        let flat = ChiralSet {
            idx: [0, 1, 2, 3, 4],
            vol_lower: 0.0,
            vol_upper: 0.0,
            in_fused_small_rings: false,
        };
        let pos = [
            0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0, 0.0, -1.0, 0.0, 0.0, 0.0, -1.0, 0.0,
        ];
        assert!(!volume_test(&flat, &pos, 3).unwrap());
        let collapsed = [0.0; 15];
        assert!(volume_test(&flat, &collapsed, 3).is_err());
    }
}
