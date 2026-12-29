//! Bounded atom-set contacts using the nearest fully periodic image.
use crate::periodic::{PeriodicError, minimum_image};
use chematic_crystal::Lattice;
use std::collections::HashSet;

#[derive(Debug)]
#[non_exhaustive]
pub enum PeriodicContactsError {
    InvalidSelection,
    InvalidCutoff,
    Limit,
    InvalidCoordinate,
    Periodic(PeriodicError),
}
impl From<PeriodicError> for PeriodicContactsError {
    fn from(value: PeriodicError) -> Self {
        Self::Periodic(value)
    }
}
#[derive(Debug, Clone)]
pub struct PeriodicContact {
    pub source: usize,
    pub target: usize,
    /// Shortest displacement from source to an image of target, in Å.
    pub displacement: [f64; 3],
    pub distance: f64,
}

/// Search parameters and resource limits.
#[derive(Debug, Clone, Copy)]
pub struct ContactOptions {
    pub cutoff: f64,
    pub include_self: bool,
    pub max_pair_checks: usize,
    pub max_contacts: usize,
}

fn validate_inputs(
    cell: [[f64; 3]; 3],
    positions: &[[f64; 3]],
    references: &[usize],
    targets: &[usize],
    max_pair_checks: usize,
) -> Result<(), PeriodicContactsError> {
    Lattice::from_matrix(cell)
        .map_err(|_| PeriodicContactsError::Periodic(PeriodicError::InvalidCell))?;
    if positions.iter().flatten().any(|v| !v.is_finite()) {
        return Err(PeriodicContactsError::InvalidCoordinate);
    }
    for selection in [references, targets] {
        let unique: HashSet<_> = selection.iter().copied().collect();
        if unique.len() != selection.len() || selection.iter().any(|&i| i >= positions.len()) {
            return Err(PeriodicContactsError::InvalidSelection);
        }
    }
    if references
        .len()
        .checked_mul(targets.len())
        .is_none_or(|n| n > max_pair_checks)
    {
        return Err(PeriodicContactsError::Limit);
    }
    Ok(())
}

fn contact(
    cell: [[f64; 3]; 3],
    positions: &[[f64; 3]],
    source: usize,
    target: usize,
) -> Result<PeriodicContact, PeriodicContactsError> {
    let displacement = minimum_image(cell, positions[source], positions[target])?;
    let distance = displacement[0]
        .hypot(displacement[1])
        .hypot(displacement[2]);
    if !distance.is_finite() {
        return Err(PeriodicContactsError::InvalidCoordinate);
    }
    Ok(PeriodicContact {
        source,
        target,
        displacement,
        distance,
    })
}

/// Return directed contacts within an inclusive cutoff, sorted by indices.
/// Each distinct atom pair appears at most once, at its closest image; unlike
/// crystal neighbor enumeration this does not return multiple periodic images.
/// The three lattice directions are all periodic. Duplicate or out-of-range
/// selection indices are rejected. Empty selections are allowed. Atom IDs and
/// coordinates refer to the same ordering supplied by the caller.
///
/// The search is exhaustive in the selection sizes and bounded by both the
/// caller's pair and output limits; each minimum-image search has its own
/// candidate limit. Ties between equally close periodic images are resolved by
/// the underlying minimum-image function, not by an image-identity contract.
pub fn contacts_within(
    cell: [[f64; 3]; 3],
    positions: &[[f64; 3]],
    references: &[usize],
    targets: &[usize],
    options: ContactOptions,
) -> Result<Vec<PeriodicContact>, PeriodicContactsError> {
    if !options.cutoff.is_finite() || options.cutoff < 0.0 {
        return Err(PeriodicContactsError::InvalidCutoff);
    }
    validate_inputs(
        cell,
        positions,
        references,
        targets,
        options.max_pair_checks,
    )?;
    let mut out = Vec::new();
    for &source in references {
        for &target in targets {
            if source == target && !options.include_self {
                continue;
            }
            let edge = contact(cell, positions, source, target)?;
            if edge.distance <= options.cutoff {
                if out.len() >= options.max_contacts {
                    return Err(PeriodicContactsError::Limit);
                }
                out.push(edge);
            }
        }
    }
    out.sort_unstable_by_key(|c| (c.source, c.target));
    Ok(out)
}

/// Nearest target for each reference in input order; ties choose the lowest
/// target index. The same nearest-image and resource bounds as contacts apply.
/// Returns None for references with no eligible target.
pub fn nearest_neighbors(
    cell: [[f64; 3]; 3],
    positions: &[[f64; 3]],
    references: &[usize],
    targets: &[usize],
    include_self: bool,
    max_pair_checks: usize,
) -> Result<Vec<Option<PeriodicContact>>, PeriodicContactsError> {
    validate_inputs(cell, positions, references, targets, max_pair_checks)?;
    let mut out = Vec::with_capacity(references.len());
    for &source in references {
        let mut best: Option<PeriodicContact> = None;
        for &target in targets {
            if source == target && !include_self {
                continue;
            }
            let edge = contact(cell, positions, source, target)?;
            if best.as_ref().is_none_or(|old| {
                edge.distance < old.distance
                    || (edge.distance == old.distance && target < old.target)
            }) {
                best = Some(edge);
            }
        }
        out.push(best);
    }
    Ok(out)
}
