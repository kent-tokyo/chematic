//! Geometry of aromatic rings and caller-configured parallel stacking criteria.
use chematic_core::Molecule;

#[derive(Debug)]
pub enum RingGeometryError {
    InvalidInput,
    Limit,
    Degenerate,
    NonPlanar,
    NumericOverflow,
}
impl std::fmt::Display for RingGeometryError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "aromatic ring geometry: {self:?}")
    }
}
impl std::error::Error for RingGeometryError {}
#[derive(Debug, Clone)]
pub struct RingGeometry {
    pub atoms: Vec<usize>,
    pub centroid: [f64; 3],
    pub normal: [f64; 3],
    pub max_plane_deviation: f64,
}
#[derive(Debug, Clone, Copy)]
pub struct StackingCriteria {
    pub max_centroid_distance: f64,
    pub max_normal_angle_degrees: f64,
    pub max_lateral_offset: f64,
}
#[derive(Debug)]
pub struct StackingGeometry {
    pub centroid_distance: f64,
    pub normal_angle_degrees: f64,
    pub lateral_offset_a: f64,
    pub lateral_offset_b: f64,
    pub parallel_candidate: bool,
    pub criteria: StackingCriteria,
}
fn sub(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    std::array::from_fn(|i| a[i] - b[i])
}
fn dot(a: [f64; 3], b: [f64; 3]) -> f64 {
    (0..3).map(|i| a[i] * b[i]).sum()
}
fn cross(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}
fn norm(v: [f64; 3]) -> f64 {
    v[0].hypot(v[1]).hypot(v[2])
}

/// Geometry of one indexed set using a normal from the largest cross product
/// of centroid-relative atom vectors. This is not a least-squares plane.
/// All selected points must lie within `planarity_tolerance` of the plane.
/// Normal sign is arbitrary; the operation is non-periodic.
pub fn ring_geometry(
    positions: &[[f64; 3]],
    atoms: &[usize],
    planarity_tolerance: f64,
    max_ring_atoms: usize,
) -> Result<RingGeometry, RingGeometryError> {
    if !planarity_tolerance.is_finite() || planarity_tolerance < 0. || atoms.len() < 3 {
        return Err(RingGeometryError::InvalidInput);
    }
    if atoms.len() > max_ring_atoms {
        return Err(RingGeometryError::Limit);
    }
    let mut ids = atoms.to_vec();
    ids.sort_unstable();
    if ids.windows(2).any(|v| v[0] == v[1])
        || ids
            .iter()
            .any(|&i| i >= positions.len() || positions[i].iter().any(|v| !v.is_finite()))
    {
        return Err(RingGeometryError::InvalidInput);
    }
    let mut centroid = [0.; 3];
    for &i in atoms {
        for axis in 0..3 {
            centroid[axis] += positions[i][axis] / atoms.len() as f64;
        }
    }
    if centroid.iter().any(|v| !v.is_finite()) {
        return Err(RingGeometryError::NumericOverflow);
    }
    let vectors: Vec<_> = atoms.iter().map(|&i| sub(positions[i], centroid)).collect();
    let mut normal = [0.; 3];
    let mut max_cross = 0f64;
    let mut max_radius = 0f64;
    for v in &vectors {
        max_radius = max_radius.max(norm(*v));
    }
    for (i, &a) in vectors.iter().enumerate() {
        for &b in &vectors[i + 1..] {
            let c = cross(a, b);
            let length = norm(c);
            if !length.is_finite() {
                return Err(RingGeometryError::NumericOverflow);
            }
            if length > max_cross {
                max_cross = length;
                normal = c;
            }
        }
    }
    if !max_radius.is_finite() || !(max_radius * max_radius).is_finite() {
        return Err(RingGeometryError::NumericOverflow);
    }
    if max_cross <= 1e-12 * max_radius * max_radius {
        return Err(RingGeometryError::Degenerate);
    }
    normal = normal.map(|v| v / max_cross);
    let deviation = vectors
        .iter()
        .map(|v| dot(*v, normal).abs())
        .fold(0., f64::max);
    if !deviation.is_finite() {
        return Err(RingGeometryError::NumericOverflow);
    }
    if deviation > planarity_tolerance {
        return Err(RingGeometryError::NonPlanar);
    }
    Ok(RingGeometry {
        atoms: atoms.to_vec(),
        centroid,
        normal,
        max_plane_deviation: deviation,
    })
}

/// Identify aromatic rings with chematic's current aromatic-ring model and
/// compute each geometry. Ring membership is model-dependent, especially for
/// fused systems; result order and normal sign have no chemical significance.
pub fn aromatic_rings(
    molecule: &Molecule,
    positions: &[[f64; 3]],
    planarity_tolerance: f64,
    max_atoms: usize,
    max_rings: usize,
    max_ring_atoms: usize,
) -> Result<Vec<RingGeometry>, RingGeometryError> {
    if molecule.atom_count() != positions.len()
        || !planarity_tolerance.is_finite()
        || planarity_tolerance < 0.
        || positions.iter().flatten().any(|v| !v.is_finite())
    {
        return Err(RingGeometryError::InvalidInput);
    }
    if positions.len() > max_atoms {
        return Err(RingGeometryError::Limit);
    }
    let rings = chematic_perception::aromatic_ring_list(molecule);
    if rings.len() > max_rings {
        return Err(RingGeometryError::Limit);
    }
    rings
        .into_iter()
        .map(|r| {
            ring_geometry(
                positions,
                &r.iter().map(|i| i.0 as usize).collect::<Vec<_>>(),
                planarity_tolerance,
                max_ring_atoms,
            )
        })
        .collect()
}

/// Compare planes using an unoriented normal angle (0–90°). A positive result
/// means only that caller-specified geometric thresholds pass; it is not an
/// energetic or chemical proof of π–π interaction.
pub fn stacking_geometry(
    a: &RingGeometry,
    b: &RingGeometry,
    criteria: StackingCriteria,
) -> Result<StackingGeometry, RingGeometryError> {
    if !criteria.max_centroid_distance.is_finite()
        || criteria.max_centroid_distance < 0.
        || !criteria.max_lateral_offset.is_finite()
        || criteria.max_lateral_offset < 0.
        || !criteria.max_normal_angle_degrees.is_finite()
        || !(0. ..=90.).contains(&criteria.max_normal_angle_degrees)
    {
        return Err(RingGeometryError::InvalidInput);
    }
    let an = norm(a.normal);
    let bn = norm(b.normal);
    if !an.is_finite()
        || !bn.is_finite()
        || an == 0.
        || bn == 0.
        || a.centroid.iter().chain(&b.centroid).any(|v| !v.is_finite())
    {
        return Err(RingGeometryError::InvalidInput);
    }
    let na = a.normal.map(|v| v / an);
    let nb = b.normal.map(|v| v / bn);
    let delta = sub(b.centroid, a.centroid);
    let distance = norm(delta);
    if !distance.is_finite() {
        return Err(RingGeometryError::NumericOverflow);
    }
    let angle = dot(na, nb).abs().clamp(0., 1.).acos().to_degrees();
    let lateral = |n: [f64; 3]| norm(std::array::from_fn(|i| delta[i] - dot(delta, n) * n[i]));
    let la = lateral(na);
    let lb = lateral(nb);
    if !la.is_finite() || !lb.is_finite() {
        return Err(RingGeometryError::NumericOverflow);
    }
    let parallel_candidate = distance <= criteria.max_centroid_distance
        && angle <= criteria.max_normal_angle_degrees
        && la.max(lb) <= criteria.max_lateral_offset;
    Ok(StackingGeometry {
        centroid_distance: distance,
        normal_angle_degrees: angle,
        lateral_offset_a: la,
        lateral_offset_b: lb,
        parallel_candidate,
        criteria,
    })
}
