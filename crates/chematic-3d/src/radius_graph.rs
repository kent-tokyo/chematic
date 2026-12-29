//! Bounded non-periodic radius graph for Cartesian points.
//!
//! Coordinates and cutoff use the same caller-chosen unit. Periodic images are
//! not considered; use `chematic-crystal` for periodic neighbor enumeration.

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

/// Squared separation above which a pair is certainly farther than `cutoff`,
/// so the exact distance need not be computed. Infinite (never skip) where
/// the square would underflow or overflow.
pub(crate) fn skip_square(cutoff: f64) -> f64 {
    if cutoff > 1e-100 && cutoff < 1e100 {
        cutoff * cutoff * (1.0 + 1e-9)
    } else {
        f64::INFINITY
    }
}

/// Visit each distinct-index pair `i < j` within `cutoff` once, applying the
/// limits of [`radius_graph`], which counts two edges per pair.
pub(crate) fn visit_pairs(
    points: &[[f64; 3]],
    cutoff: f64,
    limits: RadiusGraphLimits,
    mut visit: impl FnMut(usize, usize, [f64; 3], f64),
) -> Result<(), RadiusGraphError> {
    if !cutoff.is_finite() || cutoff <= 0.0 {
        return Err(RadiusGraphError::InvalidCutoff);
    }
    if points.len() > limits.max_points {
        return Err(RadiusGraphError::PointLimit);
    }
    let mut keys = Vec::with_capacity(points.len());
    for p in points {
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
    }
    // Points ordered by bin, then index, so that the five bins sharing x and y
    // form one contiguous range.
    let mut bins: Vec<([i64; 3], usize)> = keys.iter().copied().zip(0..).collect();
    bins.sort_unstable();
    let skip_square = skip_square(cutoff);
    let mut edge_count = 0usize;
    let mut candidates = 0usize;
    for (i, key) in keys.iter().enumerate() {
        for dx in -2..=2 {
            for dy in -2..=2 {
                let first = [key[0] + dx, key[1] + dy, key[2] - 2];
                let last = [key[0] + dx, key[1] + dy, key[2] + 2];
                let start = bins.partition_point(|entry| entry.0 < first);
                for &(_, j) in bins[start..].iter().take_while(|entry| entry.0 <= last) {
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
                    if delta.iter().map(|v| v * v).sum::<f64>() > skip_square {
                        continue;
                    }
                    let distance = delta[0].hypot(delta[1]).hypot(delta[2]);
                    if distance <= cutoff {
                        if limits.max_edges.saturating_sub(edge_count) < 2 {
                            return Err(RadiusGraphError::EdgeLimit);
                        }
                        edge_count += 2;
                        visit(i, j, delta, distance);
                    }
                }
            }
        }
    }
    Ok(())
}

/// Return both directions of each distinct-index pair whose distance is at
/// most `cutoff`, sorted by `(source, target)`. Coincident distinct points
/// are included; self loops are excluded. Returns an error rather than a
/// partial graph if any limit is exceeded.
pub fn radius_graph(
    points: &[[f64; 3]],
    cutoff: f64,
    limits: RadiusGraphLimits,
) -> Result<Vec<RadiusEdge>, RadiusGraphError> {
    let mut edges = Vec::new();
    visit_pairs(points, cutoff, limits, |i, j, delta, distance| {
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
    })?;
    edges.sort_unstable_by_key(|edge| (edge.source, edge.target));
    Ok(edges)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn visit_pairs_matches_all_pairs() {
        let mut state = 11_u64;
        let mut next = move || {
            state = state
                .wrapping_mul(6_364_136_223_846_793_005)
                .wrapping_add(1);
            (state >> 11) as f64 / (1_u64 << 53) as f64
        };
        let limits = RadiusGraphLimits {
            max_points: 1_000,
            max_candidate_pairs: 1_000_000,
            max_edges: 1_000_000,
        };
        for scale in [1e-120, 1e-3, 1.0, 1e5] {
            let mut points: Vec<[f64; 3]> = (0..200)
                .map(|_| std::array::from_fn(|_| (next() - 0.5) * 12.0 * scale))
                .collect();
            // Pairs exactly at, and just beyond, an axis-aligned cutoff.
            points.push([0.0; 3]);
            points.push([1.5 * scale, 0.0, 0.0]);
            points.push([0.0, 1.5 * scale * (1.0 + 1e-12), 0.0]);
            for cutoff in [0.7 * scale, 1.5 * scale, 4.0 * scale] {
                let mut found = Vec::new();
                visit_pairs(&points, cutoff, limits, |i, j, _, distance| {
                    found.push((i, j, distance.to_bits()));
                })
                .unwrap();
                found.sort_unstable();
                let mut expected = Vec::new();
                for i in 0..points.len() {
                    for j in i + 1..points.len() {
                        let d: [f64; 3] = std::array::from_fn(|a| points[j][a] - points[i][a]);
                        let distance = d[0].hypot(d[1]).hypot(d[2]);
                        if distance <= cutoff {
                            expected.push((i, j, distance.to_bits()));
                        }
                    }
                }
                assert_eq!(found, expected, "scale {scale} cutoff {cutoff}");
            }
        }
    }
}
