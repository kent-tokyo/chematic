//! Bounded per-frame summaries built on the existing geometry screen.
//!
//! A passing frame passes only these checks. It is not proof of a physically
//! valid conformer, correct energy, complete stereochemistry, or experimental
//! agreement. Unsupported bond types and unevaluated stereo remain visible.
use chematic_core::{Coords3D, Molecule};

use super::{GeometryCheckConfig, GeometryCheckError, MAX_GEOMETRY_CHECK_ATOMS, check_geometry};

/// Caller-selected upper bounds; pair budgets use worst-case unordered pairs.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct EnsembleScreenLimits {
    pub max_frames: usize,
    /// Sum of the actual input coordinate counts, including malformed frames.
    pub max_coordinate_points: usize,
    /// Maximum unordered atom pairs that one valid frame could inspect.
    pub max_pairs_per_frame: usize,
    /// Worst-case unordered pairs across all input frames, including invalid ones.
    pub max_total_pairs: usize,
}

#[derive(Debug, Clone, PartialEq, Eq)]
#[non_exhaustive]
pub enum EnsembleScreenError {
    EmptyFrames,
    Geometry(GeometryCheckError),
    Limit {
        resource: &'static str,
        actual: usize,
        limit: usize,
    },
    ArithmeticOverflow,
    Allocation,
}

impl std::fmt::Display for EnsembleScreenError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::EmptyFrames => write!(f, "ensemble requires at least one frame"),
            Self::Geometry(e) => write!(f, "ensemble geometry: {e}"),
            Self::Limit {
                resource,
                actual,
                limit,
            } => write!(f, "ensemble {resource} {actual} exceeds {limit}"),
            Self::ArithmeticOverflow => write!(f, "ensemble work estimate overflows"),
            Self::Allocation => write!(f, "cannot allocate ensemble summaries"),
        }
    }
}
impl std::error::Error for EnsembleScreenError {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        match self {
            Self::Geometry(error) => Some(error),
            _ => None,
        }
    }
}

/// The status of the checks performed, not a statement of chemical validity.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum FrameScreenStatus {
    /// No violations or explicitly unevaluated items were reported.
    Passed,
    /// A bond, nonbonded-pair or declared-stereo violation was reported.
    Rejected,
    /// No violation was reported, but a bond or declared stereo was unevaluated.
    Inconclusive,
}

/// Compact counts for one valid frame; detailed pair IDs are not retained.
#[derive(Debug, Clone, PartialEq)]
pub struct FrameScreenSummary {
    pub status: FrameScreenStatus,
    pub bonds_checked: usize,
    pub skipped_bonds: usize,
    pub bond_violations: usize,
    pub nonbonded_clashes: usize,
    pub max_relative_bond_deviation: Option<f64>,
    pub stereo_declared: usize,
    pub stereo_satisfied: usize,
    pub stereo_violations: usize,
    pub stereo_unevaluable: usize,
    pub stereo_groups_not_evaluated: usize,
}

/// Input order is preserved and a malformed frame is never silently omitted.
#[derive(Debug, Clone, PartialEq)]
pub enum FrameScreenOutcome {
    Checked {
        index: usize,
        summary: FrameScreenSummary,
    },
    Invalid {
        index: usize,
        error: GeometryCheckError,
    },
    /// Underlying geometry arithmetic produced a non-finite summary.
    NonFiniteReport { index: usize },
}

#[derive(Debug, Clone, PartialEq)]
pub struct EnsembleScreenReport {
    pub config: GeometryCheckConfig,
    pub frame_count: usize,
    pub passed: usize,
    pub rejected: usize,
    pub inconclusive: usize,
    pub invalid: usize,
    /// Worst-case pair checks, not a measurement of actual work.
    pub estimated_pair_checks: usize,
    pub frames: Vec<FrameScreenOutcome>,
}

fn bound(resource: &'static str, actual: usize, limit: usize) -> Result<(), EnsembleScreenError> {
    if actual > limit {
        Err(EnsembleScreenError::Limit {
            resource,
            actual,
            limit,
        })
    } else {
        Ok(())
    }
}

fn validate_screen_work(
    mol: &Molecule,
    frames: &[Coords3D],
    config: &GeometryCheckConfig,
    limits: EnsembleScreenLimits,
) -> Result<usize, EnsembleScreenError> {
    if frames.is_empty() {
        return Err(EnsembleScreenError::EmptyFrames);
    }
    let n = mol.atom_count();
    if n == 0 {
        return Err(EnsembleScreenError::Geometry(
            GeometryCheckError::EmptyMolecule,
        ));
    }
    if n > MAX_GEOMETRY_CHECK_ATOMS {
        return Err(EnsembleScreenError::Geometry(GeometryCheckError::AtomLimit));
    }
    if !config.bond_relative_tolerance.is_finite()
        || !(0.0..1.0).contains(&config.bond_relative_tolerance)
    {
        return Err(EnsembleScreenError::Geometry(
            GeometryCheckError::BondTolerance,
        ));
    }
    if !config.nonbonded_min_distance.is_finite() || config.nonbonded_min_distance <= 0.0 {
        return Err(EnsembleScreenError::Geometry(
            GeometryCheckError::ClashCutoff,
        ));
    }
    bound("frames", frames.len(), limits.max_frames)?;
    let actual_points = frames
        .iter()
        .try_fold(0usize, |sum, frame| sum.checked_add(frame.atom_count()))
        .ok_or(EnsembleScreenError::ArithmeticOverflow)?;
    bound(
        "coordinate points",
        actual_points,
        limits.max_coordinate_points,
    )?;
    let per_frame = n
        .checked_mul(n - 1)
        .ok_or(EnsembleScreenError::ArithmeticOverflow)?
        / 2;
    bound("pairs per frame", per_frame, limits.max_pairs_per_frame)?;
    let total_pairs = per_frame
        .checked_mul(frames.len())
        .ok_or(EnsembleScreenError::ArithmeticOverflow)?;
    bound("total pairs", total_pairs, limits.max_total_pairs)?;
    Ok(total_pairs)
}

/// Screen frames in input order with explicit worst-case work and output bounds.
///
/// Structural/configuration or budget errors abort before any frame is
/// processed. A bad individual frame remains as `Invalid`, and later frames are
/// still checked. Temporary memory for each frame can scale with its pair
/// count; only compact summaries survive between frames. A rejected frame may
/// also contain unevaluated items; its individual counts are retained. Checks
/// and limitations otherwise match [`check_geometry`].
pub fn screen_ensemble(
    mol: &Molecule,
    frames: &[Coords3D],
    config: &GeometryCheckConfig,
    limits: EnsembleScreenLimits,
) -> Result<EnsembleScreenReport, EnsembleScreenError> {
    let total_pairs = validate_screen_work(mol, frames, config, limits)?;
    let mut outcomes = Vec::new();
    outcomes
        .try_reserve_exact(frames.len())
        .map_err(|_| EnsembleScreenError::Allocation)?;
    let mut result = EnsembleScreenReport {
        config: *config,
        frame_count: frames.len(),
        passed: 0,
        rejected: 0,
        inconclusive: 0,
        invalid: 0,
        estimated_pair_checks: total_pairs,
        frames: outcomes,
    };
    for (index, coordinates) in frames.iter().enumerate() {
        let geometry = match check_geometry(mol, coordinates, config) {
            Ok(report) => report,
            Err(error) => {
                result.invalid += 1;
                result
                    .frames
                    .push(FrameScreenOutcome::Invalid { index, error });
                continue;
            }
        };
        if geometry
            .max_relative_bond_deviation
            .is_some_and(|value| !value.is_finite())
        {
            result.invalid += 1;
            result
                .frames
                .push(FrameScreenOutcome::NonFiniteReport { index });
            continue;
        }
        let stereo_declared = geometry.stereo.n_declared();
        let stereo_satisfied = geometry.stereo.n_satisfied();
        let stereo_violations = geometry.stereo.n_violations();
        let stereo_unevaluable = geometry.stereo.n_unevaluable();
        let status = if !geometry.bond_violations.is_empty()
            || !geometry.nonbonded_clashes.is_empty()
            || stereo_violations > 0
        {
            result.rejected += 1;
            FrameScreenStatus::Rejected
        } else if !geometry.skipped_bonds.is_empty()
            || stereo_unevaluable > 0
            || geometry.stereo_groups_not_evaluated > 0
        {
            result.inconclusive += 1;
            FrameScreenStatus::Inconclusive
        } else {
            result.passed += 1;
            FrameScreenStatus::Passed
        };
        let summary = FrameScreenSummary {
            status,
            bonds_checked: geometry.bonds_checked,
            skipped_bonds: geometry.skipped_bonds.len(),
            bond_violations: geometry.bond_violations.len(),
            nonbonded_clashes: geometry.nonbonded_clashes.len(),
            max_relative_bond_deviation: geometry.max_relative_bond_deviation,
            stereo_declared,
            stereo_satisfied,
            stereo_violations,
            stereo_unevaluable,
            stereo_groups_not_evaluated: geometry.stereo_groups_not_evaluated,
        };
        result
            .frames
            .push(FrameScreenOutcome::Checked { index, summary });
    }
    Ok(result)
}
