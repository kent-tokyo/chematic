//! Checked MMFF ranking for explicit experimental ETKDGv4 seeds.
use super::*;
use chematic_3d::rdkit_embed::aio_base_field::AioGradientMode;
use chematic_3d::rdkit_embed::{
    AioSeedMmffOutcome, RdkitEmbedOptions, etkdg_v4_aio_embed_seeds_mmff_checked,
};

#[pymethods]
impl Mol {
    /// Embed explicit seeds, then minimize with checked MMFF94. Entries retain
    /// seed order and name embedding, stereo, MMFF availability and convergence
    /// outcomes. `best_index` selects the lowest finite energy among converged,
    /// stereo-checked entries only; it is None when there is no such entry.
    /// Enhanced, allene and other unsupported stereo raise ValueError.
    /// No RMS pruning or experimental-pose guarantee is implied.
    #[pyo3(signature = (seeds, *, max_iterations = 0, max_mmff_iters = 200,
                        repair_mmff_iters = 0, corrected_gradient = false,
                        fused_distances = false))]
    #[allow(clippy::too_many_arguments)]
    fn etkdg_v4_aio_embed_seeds_mmff_checked<'py>(
        &self,
        py: Python<'py>,
        seeds: Vec<i32>,
        max_iterations: u32,
        max_mmff_iters: u32,
        repair_mmff_iters: u32,
        corrected_gradient: bool,
        fused_distances: bool,
    ) -> PyResult<Bound<'py, PyDict>> {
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
        let mol = self.inner.clone();
        let report = py
            .detach(move || {
                etkdg_v4_aio_embed_seeds_mmff_checked(
                    &mol,
                    &seeds,
                    &options,
                    mode,
                    fused_distances,
                    max_mmff_iters,
                    repair_mmff_iters,
                )
            })
            .map_err(|e| PyValueError::new_err(e.to_string()))?;
        let rows = PyList::empty(py);
        for entry in report.entries {
            let row = PyDict::new(py);
            row.set_item("seed", entry.seed)?;
            row.set_item("attempts", entry.attempts.len())?;
            row.set_item("outcome", entry.outcome.as_str())?;
            row.set_item("minimized", matches!(entry.outcome, AioSeedMmffOutcome::Checked(outcome) if outcome.is_minimized()))?;
            if let Some(conformer) = entry.conformer {
                row.set_item("status", Some(conformer.status))?;
                row.set_item("energy", conformer.energy)?;
                row.set_item("coordinates", Some(conformer.coords))?;
                row.set_item("force_field_error", conformer.force_field_error)?;
            } else {
                row.set_item("status", py.None())?;
                row.set_item("energy", py.None())?;
                row.set_item("coordinates", py.None())?;
                row.set_item("force_field_error", py.None())?;
            }
            rows.append(row)?;
        }
        let result = PyDict::new(py);
        result.set_item("entries", rows)?;
        result.set_item("best_index", report.best_index)?;
        Ok(result)
    }
}
