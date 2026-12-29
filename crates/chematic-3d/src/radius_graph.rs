//! Bounded non-periodic radius graph for Cartesian points.
//!
//! Coordinates and cutoff use the same caller-chosen unit. Periodic images are
//! not considered; use `chematic-crystal` for periodic neighbor enumeration.
use std::collections::HashMap;

/// Limits are explicit because dense inputs can yield quadratically many edges.
#[derive(Debug, Clone, Copy)]
pub struct RadiusGraphLimits {
    pub max_points: usize,
    pub max_candidate_pairs: usize,
    pub max_edges: usize,
}

#[derive(Debug, Clone, Copy, PartialEq)]
pub struct RadiusEdge {
    pub source: usize,
    pub target: usize,
    /// Target minus source.
    pub displacement: [f64; 3],
    pub distance: f64,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum RadiusGraphError {
    InvalidCutoff,
    InvalidCoordinate,
    CoordinateRange,
    PointLimit,
    CandidateLimit,
    EdgeLimit,
}
impl std::fmt::Display for RadiusGraphError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "radius graph: {self:?}")
    }
}
impl std::error::Error for RadiusGraphError {}

/// Return both directions of each distinct-index pair whose distance is at
/// most `cutoff`, sorted by `(source, target)`. Coincident distinct points
/// are included; self loops are excluded. Returns an error rather than a
/// partial graph if any limit is exceeded.
pub fn radius_graph(
    points: &[[f64; 3]],
    cutoff: f64,
    limits: RadiusGraphLimits,
) -> Result<Vec<RadiusEdge>, RadiusGraphError> {
    if !cutoff.is_finite() || cutoff <= 0.0 {
        return Err(RadiusGraphError::InvalidCutoff);
    }
    if points.len() > limits.max_points {
        return Err(RadiusGraphError::PointLimit);
    }
    let mut bins: HashMap<[i64; 3], Vec<usize>> = HashMap::new();
    let mut keys = Vec::with_capacity(points.len());
    for (i, p) in points.iter().enumerate() {
        let mut key = [0; 3];
        for d in 0..3 {
            if !p[d].is_finite() {
                return Err(RadiusGraphError::InvalidCoordinate);
            }
            let v = (p[d] / cutoff).floor();
            // Stay well below integer precision loss, retaining a conservative
            // two-bin search margin around floating-point boundaries.
            if !v.is_finite() || v.abs() > (1_u64 << 45) as f64 {
                return Err(RadiusGraphError::CoordinateRange);
            }
            key[d] = v as i64;
        }
        keys.push(key);
        bins.entry(key).or_default().push(i);
    }
    let mut edges = Vec::new();
    let mut candidates = 0usize;
    for (i, key) in keys.iter().enumerate() {
        for dx in -2..=2 {
            for dy in -2..=2 {
                for dz in -2..=2 {
                    if let Some(indices) = bins.get(&[key[0] + dx, key[1] + dy, key[2] + dz]) {
                        for &j in indices {
                            if j <= i {
                                continue;
                            }
                            candidates = candidates
                                .checked_add(1)
                                .ok_or(RadiusGraphError::CandidateLimit)?;
                            if candidates > limits.max_candidate_pairs {
                                return Err(RadiusGraphError::CandidateLimit);
                            }
                            let delta = std::array::from_fn(|d| points[j][d] - points[i][d]);
                            let distance = delta[0].hypot(delta[1]).hypot(delta[2]);
                            if distance <= cutoff {
                                if limits.max_edges.saturating_sub(edges.len()) < 2 {
                                    return Err(RadiusGraphError::EdgeLimit);
                                }
                                edges.push(RadiusEdge {
                                    source: i,
                                    target: j,
                                    displacement: delta,
                                    distance,
                                });
                                edges.push(RadiusEdge {
                                    source: j,
                                    target: i,
                                    displacement: delta.map(|v| -v),
                                    distance,
                                });
                            }
                        }
                    }
                }
            }
        }
    }
    edges.sort_unstable_by_key(|edge| (edge.source, edge.target));
    Ok(edges)
}
