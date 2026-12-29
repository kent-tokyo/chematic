//! Non-periodic atom-set contacts, radius selection, and nearest neighbors.
use crate::radius_graph::{
    RadiusEdge, RadiusGraphError, RadiusGraphLimits, radius_graph, skip_square, visit_pairs,
};

#[derive(Debug)]
#[non_exhaustive]
pub enum SpatialError {
    InvalidSelection,
    InvalidCoordinate,
    NumericOverflow,
    Limit,
    Graph(RadiusGraphError),
}
impl std::fmt::Display for SpatialError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "spatial selection: {self:?}")
    }
}
impl std::error::Error for SpatialError {}
fn membership(n: usize, selection: &[usize]) -> Result<Vec<bool>, SpatialError> {
    let mut flags = vec![false; n];
    for &i in selection {
        let v = flags.get_mut(i).ok_or(SpatialError::InvalidSelection)?;
        if *v {
            return Err(SpatialError::InvalidSelection);
        }
        *v = true;
    }
    Ok(flags)
}

/// All ordered `references → candidates` contacts within inclusive cutoff,
/// sorted by atom indices. Optional same-index contacts are at distance zero.
/// The radius-graph resource limits apply to the union of both selections,
/// including intermediate edges that are not returned. Empty sets are valid.
pub fn contacts_within(
    points: &[[f64; 3]],
    references: &[usize],
    candidates: &[usize],
    cutoff: f64,
    include_self: bool,
    limits: RadiusGraphLimits,
) -> Result<Vec<RadiusEdge>, SpatialError> {
    if points.len() > limits.max_points {
        return Err(SpatialError::Limit);
    }
    let refs = membership(points.len(), references)?;
    let targets = membership(points.len(), candidates)?;
    if references.is_empty() || candidates.is_empty() {
        radius_graph(&[], cutoff, limits).map_err(SpatialError::Graph)?;
        if references
            .iter()
            .chain(candidates)
            .any(|&i| points[i].iter().any(|v| !v.is_finite()))
        {
            return Err(SpatialError::InvalidCoordinate);
        }
        return Ok(Vec::new());
    }
    let ids: Vec<_> = (0..points.len())
        .filter(|&i| refs[i] || targets[i])
        .collect();
    let selected: Vec<_> = ids.iter().map(|&i| points[i]).collect();
    let mut output = Vec::new();
    visit_pairs(&selected, cutoff, limits, |i, j, delta, distance| {
        let (a, b) = (ids[i], ids[j]);
        if refs[a] && targets[b] {
            output.push(RadiusEdge {
                source: a,
                target: b,
                displacement: delta,
                distance,
            });
        }
        if refs[b] && targets[a] {
            output.push(RadiusEdge {
                source: b,
                target: a,
                displacement: delta.map(|v| -v),
                distance,
            });
        }
    })
    .map_err(SpatialError::Graph)?;
    if include_self {
        for &i in &ids {
            if refs[i] && targets[i] {
                if output.len() >= limits.max_edges {
                    return Err(SpatialError::Limit);
                }
                output.push(RadiusEdge {
                    source: i,
                    target: i,
                    displacement: [0.; 3],
                    distance: 0.,
                });
            }
        }
    }
    output.sort_unstable_by_key(|v| (v.source, v.target));
    Ok(output)
}

/// Nearest target for each reference, in input reference order. Ties use the
/// lowest target index. Returns `None` where there is no eligible target.
/// Exhaustive work is explicitly bounded by `max_pair_checks`.
pub fn nearest_neighbors(
    points: &[[f64; 3]],
    references: &[usize],
    candidates: &[usize],
    include_self: bool,
    max_points: usize,
    max_pair_checks: usize,
) -> Result<Vec<Option<RadiusEdge>>, SpatialError> {
    if points.len() > max_points {
        return Err(SpatialError::Limit);
    }
    membership(points.len(), references)?;
    membership(points.len(), candidates)?;
    if references
        .len()
        .checked_mul(candidates.len())
        .is_none_or(|v| v > max_pair_checks)
    {
        return Err(SpatialError::Limit);
    }
    if references
        .iter()
        .chain(candidates)
        .any(|&i| points[i].iter().any(|v| !v.is_finite()))
    {
        return Err(SpatialError::InvalidCoordinate);
    }
    let mut output = Vec::with_capacity(references.len());
    for &i in references {
        let mut best: Option<RadiusEdge> = None;
        let mut skip = f64::INFINITY;
        for &j in candidates {
            if i == j && !include_self {
                continue;
            }
            let delta: [f64; 3] = std::array::from_fn(|axis| points[j][axis] - points[i][axis]);
            let square = delta.iter().map(|v| v * v).sum::<f64>();
            // A finite square also rules out the overflow reported below.
            if square > skip && square.is_finite() {
                continue;
            }
            let distance = delta[0].hypot(delta[1]).hypot(delta[2]);
            if !distance.is_finite() {
                return Err(SpatialError::NumericOverflow);
            }
            if best.is_none_or(|old| {
                distance < old.distance || (distance == old.distance && j < old.target)
            }) {
                skip = skip_square(distance);
                best = Some(RadiusEdge {
                    source: i,
                    target: j,
                    displacement: delta,
                    distance,
                });
            }
        }
        output.push(best);
    }
    Ok(output)
}
