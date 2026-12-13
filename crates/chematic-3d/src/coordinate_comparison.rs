//! Checked, fixed-correspondence comparison of 3D coordinate sets.
//!
//! Inputs must use the same atom order. Alignment uses proper rotations only;
//! it does not infer atom mappings, chemical equivalence or symmetry. An
//! optional selection can exclude hydrogens when their indices are known.

use crate::align::{AlignResult, WeightedAlignError, align_coords_weighted, apply_alignment};
use std::collections::HashSet;

/// Bound temporary memory used by the comparison.
pub const MAX_COMPARISON_ATOMS: usize = 100_000;
/// Bound the size of a returned threshold table.
pub const MAX_COMPARISON_THRESHOLDS: usize = 1024;

/// Why a fixed-correspondence comparison could not be completed.
#[derive(Debug, Clone, PartialEq, Eq)]
#[non_exhaustive]
pub enum CoordinateComparisonError {
    Empty,
    LengthMismatch { reference: usize, candidate: usize },
    AtomLimit,
    EmptySelection,
    SelectionTooLarge,
    IndexOutOfBounds { index: usize },
    DuplicateIndex { index: usize },
    WeightCount { expected: usize, actual: usize },
    InvalidWeight { index: usize },
    NonFiniteCoordinate { index: usize },
    TooManyThresholds,
    InvalidThreshold { index: usize },
    NumericOverflow,
}

impl std::fmt::Display for CoordinateComparisonError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::Empty => write!(f, "coordinate sets must not be empty"),
            Self::LengthMismatch {
                reference,
                candidate,
            } => write!(f, "coordinate counts differ: {reference} and {candidate}"),
            Self::AtomLimit => write!(f, "coordinate count exceeds {MAX_COMPARISON_ATOMS}"),
            Self::EmptySelection => write!(f, "atom selection must not be empty"),
            Self::SelectionTooLarge => {
                write!(f, "atom selection is longer than the coordinate set")
            }
            Self::IndexOutOfBounds { index } => write!(f, "atom index {index} is out of bounds"),
            Self::DuplicateIndex { index } => write!(f, "atom index {index} is repeated"),
            Self::WeightCount { expected, actual } => {
                write!(f, "expected {expected} weights, got {actual}")
            }
            Self::InvalidWeight { index } => {
                write!(f, "weight for atom {index} must be finite and positive")
            }
            Self::NonFiniteCoordinate { index } => {
                write!(f, "atom {index} has a non-finite coordinate")
            }
            Self::TooManyThresholds => {
                write!(f, "threshold count exceeds {MAX_COMPARISON_THRESHOLDS}")
            }
            Self::InvalidThreshold { index } => {
                write!(f, "threshold {index} must be finite and nonnegative")
            }
            Self::NumericOverflow => write!(f, "coordinate arithmetic overflowed"),
        }
    }
}
impl std::error::Error for CoordinateComparisonError {}

/// Count and fraction of selected atom displacements at or below a cutoff.
#[derive(Debug, Clone, PartialEq)]
pub struct DisplacementCutoff {
    pub cutoff: f64,
    pub count: usize,
    pub fraction: f64,
}

/// Atom-level deviations after alignment, in the order requested by the caller.
#[derive(Debug, Clone, PartialEq)]
pub struct AtomDisplacement {
    pub index: usize,
    pub raw: f64,
    pub aligned: f64,
}

/// Fixed-mapping coordinate comparison. Values use the input coordinate units.
#[derive(Debug, Clone)]
pub struct CoordinateComparison {
    pub selected_count: usize,
    /// Proper rotation and translation that align the selected candidate atoms.
    pub alignment: AlignResult,
    pub raw_rmsd: f64,
    pub aligned_rmsd: f64,
    /// Weighted RMSD before alignment; equal-weight comparison matches raw_rmsd.
    pub weighted_raw_rmsd: f64,
    /// Weighted RMSD evaluated around the centroids by the alignment algorithm.
    pub weighted_aligned_rmsd: f64,
    pub mean_aligned_displacement: f64,
    pub median_aligned_displacement: f64,
    /// Nearest-rank 95th percentile of per-atom distances, not a confidence interval.
    pub p95_aligned_displacement: f64,
    pub max_aligned_displacement: f64,
    /// Smallest original index among atoms tied for maximum displacement.
    pub max_displacement_index: usize,
    pub displacements: Vec<AtomDisplacement>,
    /// Cutoffs are returned in the same order (including duplicates) as supplied.
    pub cutoffs: Vec<DisplacementCutoff>,
}

fn distance(a: &[f64; 3], b: &[f64; 3]) -> Result<f64, CoordinateComparisonError> {
    let d = (a[0] - b[0]).hypot(a[1] - b[1]).hypot(a[2] - b[2]);
    if d.is_finite() {
        Ok(d)
    } else {
        Err(CoordinateComparisonError::NumericOverflow)
    }
}

// Scale before summing squares to avoid overflow for representable RMSDs.
fn rms(values: &[f64]) -> Result<f64, CoordinateComparisonError> {
    let scale = values.iter().copied().fold(0.0, f64::max);
    if scale == 0.0 {
        return Ok(0.0);
    }
    let mean = values.iter().map(|v| (v / scale).powi(2)).sum::<f64>() / values.len() as f64;
    let result = scale * mean.sqrt();
    if result.is_finite() {
        Ok(result)
    } else {
        Err(CoordinateComparisonError::NumericOverflow)
    }
}

/// Compare coordinates using a proper rigid alignment and caller-provided atom
/// correspondence. `selection=None` includes every atom; a supplied selection
/// must be nonempty, unique and in bounds. Only selected coordinates are read.
/// Cutoffs are inclusive, finite and nonnegative. This is not symmetry-aware.
///
/// ```
/// use chematic_3d::compare_coordinates;
/// let reference = [[0.0, 0.0, 0.0], [2.0, 0.0, 0.0]];
/// let candidate = [[0.0, 0.0, 0.0], [4.0, 0.0, 0.0]];
/// let report = compare_coordinates(&reference, &candidate, None, &[1.1]).unwrap();
/// assert!((report.aligned_rmsd - 1.0).abs() < 1e-8);
/// assert_eq!(report.cutoffs[0].count, 2);
/// ```
pub fn compare_coordinates(
    reference: &[[f64; 3]],
    candidate: &[[f64; 3]],
    selection: Option<&[usize]>,
    cutoffs: &[f64],
) -> Result<CoordinateComparison, CoordinateComparisonError> {
    compare_impl(reference, candidate, selection, None, cutoffs)
}

/// Like [`compare_coordinates`], but use finite, positive atom weights for
/// the fit. Weights are in selection order (or atom order when selection is
/// `None`). Per-atom, percentile and cutoff statistics remain unweighted.
pub fn compare_coordinates_weighted(
    reference: &[[f64; 3]],
    candidate: &[[f64; 3]],
    selection: Option<&[usize]>,
    weights: &[f64],
    cutoffs: &[f64],
) -> Result<CoordinateComparison, CoordinateComparisonError> {
    compare_impl(reference, candidate, selection, Some(weights), cutoffs)
}

fn compare_impl(
    reference: &[[f64; 3]],
    candidate: &[[f64; 3]],
    selection: Option<&[usize]>,
    weights: Option<&[f64]>,
    cutoffs: &[f64],
) -> Result<CoordinateComparison, CoordinateComparisonError> {
    if reference.len() != candidate.len() {
        return Err(CoordinateComparisonError::LengthMismatch {
            reference: reference.len(),
            candidate: candidate.len(),
        });
    }
    if reference.is_empty() {
        return Err(CoordinateComparisonError::Empty);
    }
    if reference.len() > MAX_COMPARISON_ATOMS {
        return Err(CoordinateComparisonError::AtomLimit);
    }
    if cutoffs.len() > MAX_COMPARISON_THRESHOLDS {
        return Err(CoordinateComparisonError::TooManyThresholds);
    }
    for (index, &value) in cutoffs.iter().enumerate() {
        if !value.is_finite() || value < 0.0 {
            return Err(CoordinateComparisonError::InvalidThreshold { index });
        }
    }
    if selection.is_some_and(|indices| indices.len() > reference.len()) {
        return Err(CoordinateComparisonError::SelectionTooLarge);
    }
    let indices: Vec<usize> = match selection {
        Some([]) => return Err(CoordinateComparisonError::EmptySelection),
        Some(indices) => indices.to_vec(),
        None => (0..reference.len()).collect(),
    };
    let mut seen = HashSet::with_capacity(indices.len());
    let mut ref_selected = Vec::with_capacity(indices.len());
    let mut cand_selected = Vec::with_capacity(indices.len());
    for &index in &indices {
        if index >= reference.len() {
            return Err(CoordinateComparisonError::IndexOutOfBounds { index });
        }
        if !seen.insert(index) {
            return Err(CoordinateComparisonError::DuplicateIndex { index });
        }
        let a = reference[index];
        let b = candidate[index];
        if a.iter().chain(&b).any(|v| !v.is_finite()) {
            return Err(CoordinateComparisonError::NonFiniteCoordinate { index });
        }
        ref_selected.push(a);
        cand_selected.push(b);
    }
    let default_weights;
    let weights = match weights {
        Some(weights) => weights,
        None => {
            default_weights = vec![1.0; indices.len()];
            &default_weights
        }
    };
    if weights.len() != indices.len() {
        return Err(CoordinateComparisonError::WeightCount {
            expected: indices.len(),
            actual: weights.len(),
        });
    }
    for (&index, &weight) in indices.iter().zip(weights) {
        if !weight.is_finite() || weight <= 0.0 {
            return Err(CoordinateComparisonError::InvalidWeight { index });
        }
    }
    let alignment = align_coords_weighted(&ref_selected, &cand_selected, weights).map_err(
        |error| match error {
            WeightedAlignError::NonFiniteCoordinate => {
                CoordinateComparisonError::NonFiniteCoordinate { index: indices[0] }
            }
            _ => CoordinateComparisonError::NumericOverflow,
        },
    )?;
    let aligned = apply_alignment(&cand_selected, &alignment);
    let mut displacements = Vec::with_capacity(indices.len());
    for (((&index, a), b), c) in indices
        .iter()
        .zip(&ref_selected)
        .zip(&cand_selected)
        .zip(&aligned)
    {
        displacements.push(AtomDisplacement {
            index,
            raw: distance(a, b)?,
            aligned: distance(a, c)?,
        });
    }
    summarize_displacements(displacements, weights, cutoffs, alignment)
}

fn summarize_displacements(
    displacements: Vec<AtomDisplacement>,
    weights: &[f64],
    cutoffs: &[f64],
    alignment: AlignResult,
) -> Result<CoordinateComparison, CoordinateComparisonError> {
    let raw: Vec<_> = displacements.iter().map(|d| d.raw).collect();
    let max_weight = weights.iter().copied().fold(0.0, f64::max);
    let weight_sum: f64 = weights.iter().map(|w| w / max_weight).sum();
    let scale = raw.iter().copied().fold(0.0, f64::max);
    let weighted_raw_rmsd = if scale == 0.0 {
        0.0
    } else {
        scale
            * raw
                .iter()
                .zip(weights)
                .map(|(v, w)| (w / max_weight) / weight_sum * (v / scale).powi(2))
                .sum::<f64>()
                .sqrt()
    };
    if !weighted_raw_rmsd.is_finite() {
        return Err(CoordinateComparisonError::NumericOverflow);
    }
    let mut sorted: Vec<_> = displacements.iter().map(|d| d.aligned).collect();
    sorted.sort_by(f64::total_cmp);
    let n = sorted.len();
    let mean = sorted.iter().map(|value| value / n as f64).sum::<f64>();
    if !mean.is_finite() {
        return Err(CoordinateComparisonError::NumericOverflow);
    }
    let median = if n % 2 == 0 {
        sorted[n / 2 - 1] + (sorted[n / 2] - sorted[n / 2 - 1]) / 2.0
    } else {
        sorted[n / 2]
    };
    let p95 = sorted[(95 * n).div_ceil(100) - 1];
    let max = *sorted.last().expect("nonempty selection");
    let max_index = displacements
        .iter()
        .filter(|d| d.aligned == max)
        .map(|d| d.index)
        .min()
        .expect("maximum exists");
    let cutoff_results = cutoffs
        .iter()
        .map(|&cutoff| {
            let count = sorted.partition_point(|&v| v <= cutoff);
            DisplacementCutoff {
                cutoff,
                count,
                fraction: count as f64 / n as f64,
            }
        })
        .collect();
    let weighted_aligned_rmsd = alignment.rmsd;
    Ok(CoordinateComparison {
        selected_count: n,
        alignment,
        raw_rmsd: rms(&raw)?,
        aligned_rmsd: rms(&sorted)?,
        weighted_raw_rmsd,
        weighted_aligned_rmsd,
        mean_aligned_displacement: mean,
        median_aligned_displacement: median,
        p95_aligned_displacement: p95,
        max_aligned_displacement: max,
        max_displacement_index: max_index,
        displacements,
        cutoffs: cutoff_results,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn translation_is_removed_and_original_mapping_is_retained() {
        let a = [[0., 0., 0.], [1., 0., 0.], [0., 1., 0.]];
        let b = [[3., 2., 1.], [4., 2., 1.], [3., 3., 1.]];
        let result = compare_coordinates(&a, &b, Some(&[2, 0, 1]), &[1e-8, 0., 1e-8]).unwrap();
        assert_eq!(result.selected_count, 3);
        assert!((result.raw_rmsd - 14f64.sqrt()).abs() < 1e-9);
        assert!(result.aligned_rmsd < 1e-8);
        assert_eq!(
            result
                .displacements
                .iter()
                .map(|d| d.index)
                .collect::<Vec<_>>(),
            vec![2, 0, 1]
        );
        assert_eq!(result.cutoffs[0].count, 3);
        assert_eq!(result.cutoffs[2].fraction, 1.0);
    }

    #[test]
    fn two_point_scale_difference_has_known_statistics() {
        let a = [[0., 0., 0.], [2., 0., 0.]];
        let b = [[0., 0., 0.], [4., 0., 0.]];
        let result = compare_coordinates(&a, &b, None, &[0.5, 1.0, 2.0]).unwrap();
        assert!((result.raw_rmsd - 2f64.sqrt()).abs() < 1e-9);
        for value in [
            result.aligned_rmsd,
            result.mean_aligned_displacement,
            result.median_aligned_displacement,
            result.p95_aligned_displacement,
            result.max_aligned_displacement,
        ] {
            assert!((value - 1.0).abs() < 1e-9, "{value}");
        }
        assert_eq!(result.max_displacement_index, 0);
        assert_eq!(
            result.cutoffs.iter().map(|x| x.count).collect::<Vec<_>>(),
            vec![0, 2, 2]
        );
    }

    #[test]
    fn fixed_mapping_does_not_mirror_chirality() {
        let a = [[0., 0., 0.], [1., 0., 0.], [0., 2., 0.], [0., 0., 3.]];
        let b = [[0., 0., 0.], [-1., 0., 0.], [0., 2., 0.], [0., 0., 3.]];
        let result = compare_coordinates(&a, &b, None, &[]).unwrap();
        assert!(result.aligned_rmsd > 0.1);
    }

    #[test]
    fn fixed_mapping_matches_rdkit_alignment_for_nonrigid_geometry() {
        // RDKit 2025.09.3 GetAlignmentTransform with explicit identity atomMap.
        let a = [[0., 0., 0.], [1., 0., 0.], [1., 2., 0.], [1., 2., 3.]];
        let b = [
            [0.1, -0.2, 0.3],
            [1.2, 0.1, 0.],
            [1.1, 2.3, 0.1],
            [0.8, 2.1, 2.6],
        ];
        let result = compare_coordinates(&a, &b, None, &[]).unwrap();
        assert!((result.aligned_rmsd - 0.29296092990320605).abs() < 1e-8);
    }

    #[test]
    fn selection_allows_unselected_nonfinite_atoms() {
        let a = [[0., 0., 0.], [f64::NAN, 0., 0.]];
        let b = [[1., 0., 0.], [f64::INFINITY, 0., 0.]];
        let result = compare_coordinates(&a, &b, Some(&[0]), &[0.0]).unwrap();
        assert_eq!(result.selected_count, 1);
        assert_eq!(result.aligned_rmsd, 0.0);
        assert_eq!(result.cutoffs[0].count, 1);
        assert_eq!(
            compare_coordinates(&a, &b, None, &[]).unwrap_err(),
            CoordinateComparisonError::NonFiniteCoordinate { index: 1 }
        );
    }

    #[test]
    fn invalid_shapes_and_indices_are_errors() {
        let a = [[0., 0., 0.], [1., 0., 0.]];
        assert_eq!(
            compare_coordinates(&[], &[], None, &[]).unwrap_err(),
            CoordinateComparisonError::Empty
        );
        assert_eq!(
            compare_coordinates(&a, &a[..1], None, &[]).unwrap_err(),
            CoordinateComparisonError::LengthMismatch {
                reference: 2,
                candidate: 1
            }
        );
        assert_eq!(
            compare_coordinates(&a, &a, Some(&[]), &[]).unwrap_err(),
            CoordinateComparisonError::EmptySelection
        );
        assert_eq!(
            compare_coordinates(&a, &a, Some(&[0, 1, 2]), &[]).unwrap_err(),
            CoordinateComparisonError::SelectionTooLarge
        );
        assert_eq!(
            compare_coordinates(&a, &a, Some(&[2]), &[]).unwrap_err(),
            CoordinateComparisonError::IndexOutOfBounds { index: 2 }
        );
        assert_eq!(
            compare_coordinates(&a, &a, Some(&[1, 1]), &[]).unwrap_err(),
            CoordinateComparisonError::DuplicateIndex { index: 1 }
        );
    }

    #[test]
    fn invalid_cutoffs_and_resource_limits_are_errors() {
        let a = [[0., 0., 0.]];
        for x in [f64::NAN, f64::INFINITY, -1.0] {
            assert_eq!(
                compare_coordinates(&a, &a, None, &[0.0, x]).unwrap_err(),
                CoordinateComparisonError::InvalidThreshold { index: 1 }
            );
        }
        assert_eq!(
            compare_coordinates(&a, &a, None, &vec![0.; MAX_COMPARISON_THRESHOLDS + 1])
                .unwrap_err(),
            CoordinateComparisonError::TooManyThresholds
        );
        let many = vec![[0.; 3]; MAX_COMPARISON_ATOMS + 1];
        assert_eq!(
            compare_coordinates(&many, &many, None, &[]).unwrap_err(),
            CoordinateComparisonError::AtomLimit
        );
    }

    #[test]
    fn unrepresentable_subtractions_do_not_become_nan_results() {
        let a = [[f64::MAX, 0., 0.]];
        let b = [[-f64::MAX, 0., 0.]];
        assert_eq!(
            compare_coordinates(&a, &b, None, &[]).unwrap_err(),
            CoordinateComparisonError::NumericOverflow
        );
    }

    #[test]
    fn identical_coincident_atoms_tie_by_original_index() {
        let points = [[0., 0., 0.]; 3];
        let result = compare_coordinates(&points, &points, Some(&[2, 0, 1]), &[0.0]).unwrap();
        assert_eq!(result.max_displacement_index, 0);
        assert_eq!(result.cutoffs[0].count, 3);
        assert_eq!(result.p95_aligned_displacement, 0.0);
    }

    #[test]
    fn weighted_fit_reports_weighted_and_unweighted_statistics() {
        let a = [[0., 0., 0.], [2., 0., 0.]];
        let b = [[0., 0., 0.], [4., 0., 0.]];
        let result = compare_coordinates_weighted(&a, &b, None, &[1., 3.], &[]).unwrap();
        assert!((result.weighted_raw_rmsd - 3f64.sqrt()).abs() < 1e-9);
        assert!((result.weighted_aligned_rmsd - 0.75f64.sqrt()).abs() < 1e-9);
        assert!((result.mean_aligned_displacement - 1.0).abs() < 1e-9);
        let scaled = compare_coordinates_weighted(&a, &b, None, &[2., 6.], &[]).unwrap();
        assert!((result.weighted_aligned_rmsd - scaled.weighted_aligned_rmsd).abs() < 1e-12);
    }

    #[test]
    fn weights_follow_selection_order_and_reject_invalid_values() {
        let points = [[0., 0., 0.], [1., 0., 0.], [2., 0., 0.]];
        assert_eq!(
            compare_coordinates_weighted(&points, &points, Some(&[2, 0]), &[1.], &[]).unwrap_err(),
            CoordinateComparisonError::WeightCount {
                expected: 2,
                actual: 1
            }
        );
        for weight in [0., -1., f64::NAN, f64::INFINITY] {
            assert_eq!(
                compare_coordinates_weighted(&points, &points, Some(&[2, 0]), &[1., weight], &[])
                    .unwrap_err(),
                CoordinateComparisonError::InvalidWeight { index: 0 }
            );
        }
    }

    #[test]
    fn equal_weight_entry_points_agree() {
        let a = [[0., 0., 0.], [2., 0., 0.], [0., 3., 0.]];
        let b = [[1., 1., 0.], [3., 1., 0.], [1., 4.5, 0.]];
        let plain = compare_coordinates(&a, &b, Some(&[2, 0, 1]), &[0.2, 0.5]).unwrap();
        let weighted =
            compare_coordinates_weighted(&a, &b, Some(&[2, 0, 1]), &[1., 1., 1.], &[0.2, 0.5])
                .unwrap();
        assert_eq!(plain.displacements, weighted.displacements);
        assert_eq!(plain.cutoffs, weighted.cutoffs);
        assert!((plain.raw_rmsd - weighted.weighted_raw_rmsd).abs() < 1e-12);
        assert!((plain.aligned_rmsd - weighted.weighted_aligned_rmsd).abs() < 1e-12);
    }

    #[test]
    fn unrepresentable_weight_ratios_are_reported() {
        let a = [[0., 0., 0.], [1., 0., 0.]];
        assert_eq!(
            compare_coordinates_weighted(&a, &a, None, &[f64::MIN_POSITIVE, f64::MAX], &[])
                .unwrap_err(),
            CoordinateComparisonError::NumericOverflow
        );
    }
}
