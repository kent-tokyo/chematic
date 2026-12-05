//! Checked MMFF ranking for explicit experimental ETKDGv4 seeds.
use crate::rdkit_compat::{
    MAX_ALIGNMENT_ITERATIONS, MAX_MMFF_ITERATIONS, chemistry_error, js_error, parse_json,
    validate_3d_size,
};
use crate::{MolHandle, bounded_json_string};
use chematic_3d::rdkit_embed::aio_base_field::AioGradientMode;
use chematic_3d::rdkit_embed::{
    AioSeedMmffOutcome, AioSeedMmffReport, RdkitEmbedOptions, continue_aio_seed_mmff_report,
    etkdg_v4_aio_embed_seeds_mmff_checked,
};
use serde::Serialize;
use wasm_bindgen::prelude::*;

#[derive(Serialize)]
struct SeedMmffRow {
    seed: i32,
    attempts: usize,
    outcome: &'static str,
    minimized: bool,
    status: Option<i32>,
    energy: Option<f64>,
    coordinates: Option<Vec<[f64; 3]>>,
    force_field_error: Option<String>,
}
#[derive(Serialize)]
struct SeedMmffReport {
    entries: Vec<SeedMmffRow>,
    best_index: Option<usize>,
}

#[derive(Serialize)]
struct SeedMmffContinuation {
    initial: SeedMmffReport,
    #[serde(rename = "final")]
    final_report: SeedMmffReport,
    attempted_indices: Vec<usize>,
    accepted_indices: Vec<usize>,
}

fn seed_mmff_report(report: AioSeedMmffReport) -> SeedMmffReport {
    let entries = report.entries.into_iter().map(|entry| {
        let (status, energy, coordinates, force_field_error) = match entry.conformer {
            Some(c) => (Some(c.status), c.energy, Some(c.coords), c.force_field_error),
            None => (None, None, None, None),
        };
        SeedMmffRow { seed: entry.seed, attempts: entry.attempts.len(), outcome: entry.outcome.as_str(),
            minimized: matches!(entry.outcome, AioSeedMmffOutcome::Checked(outcome) if outcome.is_minimized()),
            status, energy, coordinates, force_field_error }
    }).collect();
    SeedMmffReport {
        entries,
        best_index: report.best_index,
    }
}

#[wasm_bindgen]
impl MolHandle {
    /// Generate and stereo-check MMFF94-optimized explicit-seed conformers.
    /// `best_index` selects a converged finite-energy entry or is null. At
    /// most 64 seeds, 512 atoms, and 10,000 MMFF iterations are supported.
    /// Enhanced, allene and other unsupported stereochemistry is rejected.
    pub fn etkdg_v4_aio_embed_seeds_mmff_checked_json(
        &self,
        seeds_json: &str,
        max_iterations: u32,
        max_mmff_iters: u32,
        repair_mmff_iters: u32,
        corrected_gradient: bool,
        fused_distances: bool,
    ) -> Result<String, JsValue> {
        validate_3d_size(self)?;
        if max_iterations > MAX_ALIGNMENT_ITERATIONS
            || max_mmff_iters > MAX_MMFF_ITERATIONS
            || repair_mmff_iters > MAX_MMFF_ITERATIONS
        {
            return Err(js_error(
                "rdkit_embed_limit",
                "embedding or MMFF iteration limit exceeded",
            ));
        }
        let seeds: Vec<i32> = parse_json(seeds_json, "seeds")?;
        if seeds.len() > 64 {
            return Err(js_error(
                "rdkit_embed_limit",
                "at most 64 seeds are allowed",
            ));
        }
        let options = RdkitEmbedOptions {
            max_iterations,
            et_version: 4,
            use_small_ring_torsions: true,
            ..Default::default()
        };
        let mode = if corrected_gradient {
            AioGradientMode::Corrected
        } else {
            AioGradientMode::RdkitCompatible
        };
        let report = etkdg_v4_aio_embed_seeds_mmff_checked(
            &self.inner,
            &seeds,
            &options,
            mode,
            fused_distances,
            max_mmff_iters,
            repair_mmff_iters,
        )
        .map_err(chemistry_error)?;
        bounded_json_string(&seed_mmff_report(report))
    }

    /// Embed and optimize, then continue only unfinished MMFF minima from their
    /// saved coordinates. Returns initial/final reports and attempted/accepted
    /// seed indices. No embedding is repeated. Each iteration budget is capped
    /// at 10,000; no experimental-pose guarantee is implied.
    #[allow(clippy::too_many_arguments)]
    pub fn etkdg_v4_aio_embed_seeds_mmff_continued_json(
        &self,
        seeds_json: &str,
        max_iterations: u32,
        max_mmff_iters: u32,
        continuation_mmff_iters: u32,
        repair_mmff_iters: u32,
        corrected_gradient: bool,
        fused_distances: bool,
    ) -> Result<String, JsValue> {
        validate_3d_size(self)?;
        if max_iterations > MAX_ALIGNMENT_ITERATIONS
            || max_mmff_iters > MAX_MMFF_ITERATIONS
            || continuation_mmff_iters > MAX_MMFF_ITERATIONS
            || repair_mmff_iters > MAX_MMFF_ITERATIONS
        {
            return Err(js_error(
                "rdkit_embed_limit",
                "embedding or MMFF iteration limit exceeded",
            ));
        }
        let seeds: Vec<i32> = parse_json(seeds_json, "seeds")?;
        if seeds.len() > 64 {
            return Err(js_error(
                "rdkit_embed_limit",
                "at most 64 seeds are allowed",
            ));
        }
        let options = RdkitEmbedOptions {
            max_iterations,
            et_version: 4,
            use_small_ring_torsions: true,
            ..Default::default()
        };
        let mode = if corrected_gradient {
            AioGradientMode::Corrected
        } else {
            AioGradientMode::RdkitCompatible
        };
        let initial = etkdg_v4_aio_embed_seeds_mmff_checked(
            &self.inner,
            &seeds,
            &options,
            mode,
            fused_distances,
            max_mmff_iters,
            repair_mmff_iters,
        )
        .map_err(chemistry_error)?;
        let result = continue_aio_seed_mmff_report(&self.inner, initial, continuation_mmff_iters)
            .map_err(chemistry_error)?;
        bounded_json_string(&SeedMmffContinuation {
            initial: seed_mmff_report(result.initial),
            final_report: seed_mmff_report(result.final_report),
            attempted_indices: result.attempted_indices,
            accepted_indices: result.accepted_indices,
        })
    }
}
