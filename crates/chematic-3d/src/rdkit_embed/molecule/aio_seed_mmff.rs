//! Stereo-checked MMFF ranking for explicit all-in-one ETKDGv4 seeds.
use super::*;
use crate::rdkit_embed::aio_base_field::AioGradientMode;

/// Why an input seed did or did not produce a checked MMFF result.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub enum AioSeedMmffOutcome {
    /// Embedding used its entire attempt budget without an accepted geometry.
    EmbeddingExhausted,
    /// Both the optimized and original geometries failed or could not be
    /// evaluated by the declared-stereo check.
    StereoRejected,
    /// Outcome of checked MMFF optimization or its explicit fallback.
    Checked(CheckedConformerOutcome),
}
impl AioSeedMmffOutcome {
    pub const fn as_str(self) -> &'static str {
        match self {
            Self::EmbeddingExhausted => "embedding_exhausted",
            Self::StereoRejected => "stereo_rejected",
            Self::Checked(outcome) => outcome.as_str(),
        }
    }
}

/// One result in the same position as its input seed.
#[derive(Clone, Debug)]
#[non_exhaustive]
pub struct AioSeedMmffEntry {
    pub seed: i32,
    pub attempts: Vec<AioEmbedAttempt>,
    pub outcome: AioSeedMmffOutcome,
    /// Present only for checked outcomes; MMFF-unavailable entries retain
    /// checked embedded coordinates but have no energy.
    pub conformer: Option<CheckedConformer>,
}

/// Seed-ordered results and the input index of the best eligible conformer.
#[derive(Clone, Debug)]
#[non_exhaustive]
pub struct AioSeedMmffReport {
    pub entries: Vec<AioSeedMmffEntry>,
    /// Lowest finite MMFF energy among stereo-checked converged candidates.
    /// Ties retain the earliest input index. `None` means no such candidate.
    pub best_index: Option<usize>,
}

/// Embed explicit seeds, then minimize and check them using the existing
/// checked MMFF94 pipeline. Embedding failures and stereo rejections remain
/// in input order. Enhanced groups, allenes and other unsupported stereo are
/// rejected. Only converged, stereo-checked finite-energy results are ranked;
/// unfinished, fallback, or MMFF-unavailable results remain visible but cannot
/// be selected as best. No RMS pruning or experimental-pose guarantee.
pub fn etkdg_v4_aio_embed_seeds_mmff_checked(
    molecule: &Molecule,
    seeds: &[i32],
    options: &RdkitEmbedOptions,
    gradient_mode: AioGradientMode,
    fused_distances: bool,
    max_mmff_iters: u32,
    repair_mmff_iters: u32,
) -> Result<AioSeedMmffReport, RdkitEmbedMmffError> {
    // Validate the stereo contract before doing potentially expensive embeds.
    optimize_embedded_checked_report(molecule, Vec::new(), max_mmff_iters, repair_mmff_iters)?;
    let embeddings =
        etkdg_v4_aio_embed_seeds(molecule, seeds, options, gradient_mode, fused_distances)?;
    let mut entries = Vec::with_capacity(seeds.len());
    let mut embedded = Vec::new();
    let mut source_indices = Vec::new();
    for (&seed, embedding) in seeds.iter().zip(embeddings) {
        let outcome = if let Some(coords) = embedding.coordinates {
            source_indices.push(entries.len());
            embedded.push(coords);
            AioSeedMmffOutcome::StereoRejected
        } else {
            AioSeedMmffOutcome::EmbeddingExhausted
        };
        entries.push(AioSeedMmffEntry {
            seed,
            attempts: embedding.attempts,
            outcome,
            conformer: None,
        });
    }
    let report =
        optimize_embedded_checked_report(molecule, embedded, max_mmff_iters, repair_mmff_iters)?;
    for ((conformer, outcome), input_index) in report
        .diagnostics
        .conformers
        .into_iter()
        .zip(report.outcomes)
        .zip(report.input_indices)
    {
        let entry = &mut entries[source_indices[input_index]];
        entry.outcome = AioSeedMmffOutcome::Checked(outcome);
        entry.conformer = Some(conformer);
    }
    let best_index = best_index(&entries);
    Ok(AioSeedMmffReport {
        entries,
        best_index,
    })
}

fn best_index(entries: &[AioSeedMmffEntry]) -> Option<usize> {
    entries
        .iter()
        .enumerate()
        .filter_map(|(index, entry)| {
            if entry.outcome != AioSeedMmffOutcome::Checked(CheckedConformerOutcome::Converged) {
                return None;
            }
            entry
                .conformer
                .as_ref()?
                .energy
                .filter(|energy| energy.is_finite())
                .map(|energy| (index, energy))
        })
        .min_by(|a, b| {
            if a.1 == b.1 {
                a.0.cmp(&b.0)
            } else {
                a.1.total_cmp(&b.1)
            }
        })
        .map(|(index, _)| index)
}

#[cfg(test)]
#[path = "aio_seed_mmff/tests.rs"]
mod tests;
