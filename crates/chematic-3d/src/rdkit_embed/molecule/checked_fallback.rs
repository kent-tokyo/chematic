//! Mixed checked conformers with an explicit MMFF-unavailable fallback.

use super::*;

/// An embedded conformer, including coordinates when MMFF setup failed.
#[derive(Clone, Debug)]
pub struct CheckedConformer {
    pub coords: Vec<[f64; 3]>,
    /// Zero means converged and one means unfinished. Minus one can mean a
    /// minimizer line-search failure, or unavailable MMFF when accompanied by
    /// a force-field error and no energy. The `_report` functions return a
    /// [`CheckedConformerOutcome`] that separates every case.
    pub status: i32,
    /// MMFF94 energy evaluated at `coords` with the prepared field, or
    /// `None` when MMFF94 parameters are unavailable.
    pub energy: Option<f64>,
    pub force_field_error: Option<String>,
}

/// Why a checked conformer has the status it has.
///
/// The integer `status` follows RDKit and overloads `1` and `-1`; this keeps
/// the cases apart. Only [`Converged`](Self::Converged) is a confirmed MMFF94
/// minimum. [`EmbeddedRetained`](Self::EmbeddedRetained) and
/// [`MmffUnavailable`](Self::MmffUnavailable) are embedded coordinates that
/// were not minimized; only the latter has no MMFF94 energy.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
#[non_exhaustive]
pub enum CheckedConformerOutcome {
    /// Status 0: minimized, finite energy, and no final gradient component
    /// above 0.01 kcal/mol/angstrom.
    Converged,
    /// Status 1: minimized, but convergence was not confirmed (iteration
    /// limit or final-gradient check).
    NotConverged,
    /// Status -1 with an energy: the minimizer's line search failed.
    LineSearchFailed,
    /// Status 1: the minimized geometry violated declared stereo, so the
    /// stereo-checked embedded coordinates are returned unminimized. The
    /// energy is MMFF94 evaluated at those coordinates.
    EmbeddedRetained,
    /// Status -1 without an energy: MMFF94 setup failed (for example an atom
    /// MMFF94 cannot type), so the energy cannot be evaluated and the
    /// stereo-checked embedded coordinates are returned unminimized.
    MmffUnavailable,
}

impl CheckedConformerOutcome {
    /// Stable snake_case name, also used by the Python binding.
    pub const fn as_str(self) -> &'static str {
        match self {
            Self::Converged => "converged",
            Self::NotConverged => "not_converged",
            Self::LineSearchFailed => "line_search_failed",
            Self::EmbeddedRetained => "embedded_retained",
            Self::MmffUnavailable => "mmff_unavailable",
        }
    }

    /// Whether the returned coordinates are the output of MMFF94 minimization.
    pub const fn is_minimized(self) -> bool {
        matches!(
            self,
            Self::Converged | Self::NotConverged | Self::LineSearchFailed
        )
    }

    /// Whether an MMFF94 energy was evaluated for the returned coordinates.
    pub const fn has_energy(self) -> bool {
        !matches!(self, Self::MmffUnavailable)
    }
}

/// A checked ensemble with one [`CheckedConformerOutcome`] per conformer,
/// in the same order as `diagnostics.conformers`.
#[derive(Clone, Debug)]
#[non_exhaustive]
pub struct CheckedEnsembleReport {
    pub diagnostics: CheckedEnsembleDiagnostics,
    pub outcomes: Vec<CheckedConformerOutcome>,
    /// Original zero-based input index for each returned conformer. Rejected
    /// inputs are omitted, so this preserves identity across filtering.
    pub input_indices: Vec<usize>,
}

/// Counts for a mixed checked ensemble. Rejection counts describe discarded
/// candidates, not optimized geometries that were replaced by a safe fallback.
#[derive(Clone, Debug)]
pub struct CheckedEnsembleDiagnostics {
    pub conformers: Vec<CheckedConformer>,
    pub embedded: usize,
    pub force_field_error: Option<String>,
    pub stereo_violated: Option<usize>,
    pub stereo_unevaluable: Option<usize>,
    pub invalid_coordinates: Option<usize>,
}

pub(super) fn embed_mixed(
    mh: &Molecule,
    num_confs: usize,
    o: &RdkitEmbedOptions,
) -> Result<Vec<Vec<[f64; 3]>>, RdkitEmbedMmffError> {
    validate_options(mh, o)?;
    if num_confs == 0 {
        return Ok(Vec::new());
    }
    let prepared = match prepare_fragments(mh, o) {
        Ok(prepared) => prepared,
        Err(RdkitEmbedError::Failed) => return Ok(Vec::new()),
        Err(error) => return Err(error.into()),
    };
    let first_count = num_confs / 2;
    let mut embedded = embed_prepared_multiple_confs(&prepared, first_count, 0, o, false)?;
    embedded.extend(embed_prepared_multiple_confs(
        &prepared,
        num_confs - first_count,
        first_count,
        o,
        true,
    )?);
    Ok(embedded)
}

/// Enhanced group semantics are not evaluated by the stereo verifier.
pub(super) fn reject_enhanced_stereo(mh: &Molecule) -> Result<(), RdkitEmbedMmffError> {
    if !mh.stereo_groups().is_empty() {
        return Err(RdkitEmbedError::Unsupported(
            "checked MMFF does not verify enhanced stereo groups".into(),
        )
        .into());
    }
    Ok(())
}

/// Generate a checked mixed ensemble while retaining stereo-checked embedded
/// coordinates if MMFF parameterization is unavailable.
/// Enhanced stereo groups are rejected because their semantics are not checked.
pub fn etkdg_embed_multiple_confs_mixed_checked_with_fallback(
    mh: &Molecule,
    num_confs: usize,
    o: &RdkitEmbedOptions,
    max_iters: u32,
    retry_iters: u32,
) -> Result<Vec<CheckedConformer>, RdkitEmbedMmffError> {
    Ok(etkdg_embed_multiple_confs_mixed_checked_diagnostics(
        mh,
        num_confs,
        o,
        max_iters,
        retry_iters,
    )?
    .conformers)
}

/// Also report rejection reasons after MMFF optimization or setup failure.
pub fn etkdg_embed_multiple_confs_mixed_checked_diagnostics(
    mh: &Molecule,
    num_confs: usize,
    o: &RdkitEmbedOptions,
    max_iters: u32,
    retry_iters: u32,
) -> Result<CheckedEnsembleDiagnostics, RdkitEmbedMmffError> {
    Ok(
        etkdg_embed_multiple_confs_mixed_checked_report(mh, num_confs, o, max_iters, retry_iters)?
            .diagnostics,
    )
}

/// [`etkdg_embed_multiple_confs_mixed_checked_diagnostics`] with a
/// [`CheckedConformerOutcome`] for each conformer.
/// Enhanced stereo groups are rejected because their semantics are not checked.
pub fn etkdg_embed_multiple_confs_mixed_checked_report(
    mh: &Molecule,
    num_confs: usize,
    o: &RdkitEmbedOptions,
    max_iters: u32,
    retry_iters: u32,
) -> Result<CheckedEnsembleReport, RdkitEmbedMmffError> {
    reject_enhanced_stereo(mh)?;
    let embedded = embed_mixed(mh, num_confs, o)?;
    optimize_embedded_checked_report_impl(mh, embedded, max_iters, retry_iters)
}

/// Corrected-gradient ensemble with the same embedding, stereo, final-gradient
/// and near-linear center checks as
/// [`etkdg_embed_multiple_confs_mmff_corrected_repair`], except that MMFF94
/// setup failure (for example an atom MMFF94 cannot type, such as Co, B, Hg or
/// Zn) does not raise. Embedded coordinates that pass the declared-stereo gate
/// are then returned with status -1, no energy and the force-field error, and
/// [`CheckedEnsembleDiagnostics::force_field_error`] names the reason. When
/// MMFF94 setup succeeds the conformers equal those of the repair profile.
/// Enhanced stereo groups are rejected because their semantics are not checked.
pub fn etkdg_embed_multiple_confs_mmff_corrected_with_fallback(
    mh: &Molecule,
    num_confs: usize,
    o: &RdkitEmbedOptions,
    max_iters: u32,
    retry_iters: u32,
) -> Result<CheckedEnsembleDiagnostics, RdkitEmbedMmffError> {
    Ok(
        etkdg_embed_multiple_confs_mmff_corrected_report(mh, num_confs, o, max_iters, retry_iters)?
            .diagnostics,
    )
}

/// [`etkdg_embed_multiple_confs_mmff_corrected_with_fallback`] with a
/// [`CheckedConformerOutcome`] for each conformer, so callers can tell a
/// converged minimum from an unconverged one, a line-search failure, an
/// unminimized embedding kept for stereo, and coordinates returned because
/// MMFF94 could not be set up.
pub fn etkdg_embed_multiple_confs_mmff_corrected_report(
    mh: &Molecule,
    num_confs: usize,
    o: &RdkitEmbedOptions,
    max_iters: u32,
    retry_iters: u32,
) -> Result<CheckedEnsembleReport, RdkitEmbedMmffError> {
    reject_enhanced_stereo(mh)?;
    let embedded = etkdg_embed_multiple_confs_corrected(mh, num_confs, o)?;
    optimize_embedded_checked_report_impl(mh, embedded, max_iters, retry_iters)
}

/// Optimize previously embedded coordinates with the checked MMFF fallback.
/// Applies the same stereo support and coordinate validation as
/// [`optimize_embedded_checked_report`].
pub fn optimize_embedded_checked_diagnostics(
    mh: &Molecule,
    embedded: Vec<Vec<[f64; 3]>>,
    max_iters: u32,
    retry_iters: u32,
) -> Result<CheckedEnsembleDiagnostics, RdkitEmbedMmffError> {
    Ok(optimize_embedded_checked_report(mh, embedded, max_iters, retry_iters)?.diagnostics)
}

/// Outcome of a conformer for which MMFF94 setup succeeded.
pub(super) fn classify_minimized(status: i32, kept_original: bool) -> CheckedConformerOutcome {
    match status {
        0 => CheckedConformerOutcome::Converged,
        _ if kept_original => CheckedConformerOutcome::EmbeddedRetained,
        -1 => CheckedConformerOutcome::LineSearchFailed,
        _ => CheckedConformerOutcome::NotConverged,
    }
}

/// Minimize atom-ordered coordinates with MMFF94 while checking declared
/// tetrahedral and double-bond stereo. Enhanced groups, allenes and other
/// non-tetrahedral atom stereo are rejected because they are not verified.
/// Invalid shapes, non-finite coordinates and coordinate components beyond
/// [`crate::geometry_check::MAX_GEOMETRY_CHECK_COORDINATE`] Angstrom are
/// errors. Non-finite MMFF energies also return an error for the batch. A
/// converged minimum is not a guarantee of experimental quality.
pub fn optimize_embedded_checked_report(
    mh: &Molecule,
    embedded: Vec<Vec<[f64; 3]>>,
    max_iters: u32,
    retry_iters: u32,
) -> Result<CheckedEnsembleReport, RdkitEmbedMmffError> {
    use chematic_core::Chirality;
    reject_enhanced_stereo(mh)?;
    for (index, atom) in mh.atoms() {
        if mh.is_allene_stereo(index)
            || !matches!(
                atom.chirality,
                Chirality::None | Chirality::Clockwise | Chirality::CounterClockwise
            )
        {
            return Err(RdkitEmbedError::Unsupported(format!(
                "checked MMFF cannot verify atom stereo at {}",
                index.0
            ))
            .into());
        }
    }
    optimize_embedded_checked_report_impl(mh, embedded, max_iters, retry_iters)
}

fn optimize_embedded_checked_report_impl(
    mh: &Molecule,
    embedded: Vec<Vec<[f64; 3]>>,
    max_iters: u32,
    retry_iters: u32,
) -> Result<CheckedEnsembleReport, RdkitEmbedMmffError> {
    if (!embedded.is_empty() && mh.atom_count() == 0)
        || embedded.iter().any(|coords| {
            coords.len() != mh.atom_count()
                || coords.iter().flatten().any(|v| {
                    !v.is_finite() || v.abs() > crate::geometry_check::MAX_GEOMETRY_CHECK_COORDINATE
                })
        })
    {
        return Err(RdkitEmbedError::Unsupported(
            "invalid embedded coordinate shape or nonfinite or out-of-range coordinate".into(),
        )
        .into());
    }
    let count = embedded.len();
    let Some(first) = embedded.first() else {
        return Ok(CheckedEnsembleReport {
            diagnostics: CheckedEnsembleDiagnostics {
                conformers: Vec::new(),
                embedded: 0,
                force_field_error: None,
                stereo_violated: None,
                stereo_unevaluable: None,
                invalid_coordinates: None,
            },
            outcomes: Vec::new(),
            input_indices: Vec::new(),
        });
    };
    let field = match chematic_ff::rdkit_mmff::RdkitMmffField::new(mh, first, 100.0, true) {
        Ok(field) => field,
        Err(error) => return Ok(mmff_unavailable_report(mh, embedded, error.to_string())),
    };
    let tracked = super::checked_optimization::optimize_checked_ensemble_tracked(
        mh, embedded, max_iters, &field,
    )?;
    let mut conformers = tracked.conformers;
    let rejected = tracked.rejected;
    for conformer in &mut conformers {
        repair_near_linear_centers(mh, conformer, retry_iters);
    }
    // The nitrogen repair only replaces a conformer with a converged minimum,
    // so classify after it.
    let outcomes = conformers
        .iter()
        .zip(tracked.retained)
        .map(|(conformer, kept_original)| classify_minimized(conformer.status, kept_original))
        .collect();
    let conformers = conformers
        .into_iter()
        .map(|conformer| CheckedConformer {
            coords: conformer.coords,
            status: conformer.status,
            energy: Some(conformer.energy),
            force_field_error: None,
        })
        .collect();
    Ok(CheckedEnsembleReport {
        diagnostics: CheckedEnsembleDiagnostics {
            conformers,
            embedded: count,
            force_field_error: None,
            stereo_violated: Some(rejected.stereo_violated),
            stereo_unevaluable: Some(rejected.stereo_unevaluable),
            invalid_coordinates: Some(rejected.invalid_coordinates),
        },
        outcomes,
        input_indices: tracked.input_indices,
    })
}

fn mmff_unavailable_report(
    mh: &Molecule,
    embedded: Vec<Vec<[f64; 3]>>,
    reason: String,
) -> CheckedEnsembleReport {
    use crate::coords::{Coords3D, Point3};
    use crate::stereo_constraints::verify_stereo;
    let count = embedded.len();
    let (mut violated, mut unevaluable, mut invalid) = (0, 0, 0);
    let mut conformers = Vec::new();
    let mut input_indices = Vec::new();
    for (index, coords) in embedded.into_iter().enumerate() {
        if coords.len() != mh.atom_count() || coords.iter().flatten().any(|v| !v.is_finite()) {
            invalid += 1;
            continue;
        }
        let geometry = Coords3D {
            points: coords
                .iter()
                .map(|&[x, y, z]| Point3::new(x, y, z))
                .collect(),
        };
        let stereo = verify_stereo(mh, &geometry);
        if stereo.n_violations() != 0 {
            violated += 1;
        } else if stereo.n_unevaluable() != 0 {
            unevaluable += 1;
        } else {
            conformers.push(CheckedConformer {
                coords,
                status: -1,
                energy: None,
                force_field_error: Some(reason.clone()),
            });
            input_indices.push(index);
        }
    }
    let outcomes = vec![CheckedConformerOutcome::MmffUnavailable; conformers.len()];
    CheckedEnsembleReport {
        diagnostics: CheckedEnsembleDiagnostics {
            conformers,
            embedded: count,
            force_field_error: Some(reason),
            stereo_violated: Some(violated),
            stereo_unevaluable: Some(unevaluable),
            invalid_coordinates: Some(invalid),
        },
        outcomes,
        input_indices,
    }
}
