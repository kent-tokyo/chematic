use super::*;

fn ensemble_dict<'py>(
    py: Python<'py>,
    ensemble: chematic_3d::rdkit_embed::CompactEnsemble,
) -> PyResult<Bound<'py, PyDict>> {
    let rows = PyList::empty(py);
    for conformer in ensemble.conformers {
        let row = PyDict::new(py);
        row.set_item("coordinates", conformer.coords)?;
        row.set_item("energy", conformer.energy)?;
        row.set_item("converged", conformer.converged)?;
        row.set_item("candidate_index", conformer.candidate_index)?;
        rows.append(row)?;
    }
    let result = PyDict::new(py);
    result.set_item("conformers", rows)?;
    result.set_item("embedded", ensemble.embedded)?;
    result.set_item("force_field", ensemble.force_field.as_str())?;
    Ok(result)
}

#[pymethods]
impl Mol {
    /// Embed `candidates` RDKit-compatible ETKDGv3 conformers (same seeds and
    /// coordinates as `rdkit_embed_multiple_confs`), minimize each with
    /// MMFF94 (UFF when MMFF94 cannot type the molecule), and return at most
    /// `max_conformers` of them: converged ones by increasing energy, skipping
    /// any within `rms_threshold` Å symmetry-aware heavy-atom RMSD of one
    /// already kept, then unconverged ones the same way. `energy_window`
    /// (kcal/mol above the lowest converged energy) drops high-energy ones.
    /// Call on a molecule with explicit hydrogens (`add_hydrogens()`).
    ///
    /// Returns a dict with `conformers` (dicts with `coordinates`, `energy`,
    /// `converged`, `candidate_index`), `embedded` and `force_field`
    /// (`"MMFF94"`, `"UFF"`, or `"NOT_EVALUATED"` when no candidate embeds).
    /// Raises ValueError if neither force field has parameters for every atom.
    #[pyo3(signature = (max_conformers = 10, *, candidates = 50, rms_threshold = 1.0,
                        random_seed = 42, max_iters = 500, energy_window = None))]
    #[allow(clippy::too_many_arguments)] // PyO3 exposes independent keyword-only controls.
    fn compact_conformer_ensemble<'py>(
        &self,
        py: Python<'py>,
        max_conformers: usize,
        candidates: usize,
        rms_threshold: f64,
        random_seed: i32,
        max_iters: u32,
        energy_window: Option<f64>,
    ) -> PyResult<Bound<'py, PyDict>> {
        use chematic_3d::rdkit_embed::{
            CompactEnsembleOptions, RdkitEmbedOptions, compact_conformer_ensemble,
        };
        let embed = RdkitEmbedOptions {
            random_seed,
            ..Default::default()
        };
        let options = CompactEnsembleOptions {
            candidates,
            max_conformers,
            rms_threshold,
            max_iters,
            energy_window,
        };
        let mol = self.inner.clone();
        let ensemble = py
            .detach(move || compact_conformer_ensemble(&mol, &embed, &options))
            .map_err(|error| PyValueError::new_err(error.to_string()))?;
        ensemble_dict(py, ensemble)
    }

    /// Keep the ordinary compact result first, then fill any remaining slots
    /// at a smaller RMS threshold. `primary_count` marks the ordinary prefix;
    /// supplemental conformers need only meet `fill_rms_threshold`.
    /// This does not certify physical geometry, stereo or pose quality.
    #[pyo3(signature = (max_conformers = 10, *, candidates = 50, rms_threshold = 1.0,
                        fill_rms_threshold = 0.5, random_seed = 42, max_iters = 500,
                        energy_window = None))]
    #[allow(clippy::too_many_arguments)]
    fn compact_conformer_ensemble_with_fill<'py>(
        &self,
        py: Python<'py>,
        max_conformers: usize,
        candidates: usize,
        rms_threshold: f64,
        fill_rms_threshold: f64,
        random_seed: i32,
        max_iters: u32,
        energy_window: Option<f64>,
    ) -> PyResult<Bound<'py, PyDict>> {
        use chematic_3d::rdkit_embed::{
            CompactEnsembleOptions, RdkitEmbedOptions, compact_conformer_ensemble_with_fill,
        };
        let embed = RdkitEmbedOptions {
            random_seed,
            ..Default::default()
        };
        let options = CompactEnsembleOptions {
            candidates,
            max_conformers,
            rms_threshold,
            max_iters,
            energy_window,
        };
        let mol = self.inner.clone();
        let filled = py
            .detach(move || {
                compact_conformer_ensemble_with_fill(&mol, &embed, &options, fill_rms_threshold)
            })
            .map_err(|error| PyValueError::new_err(error.to_string()))?;
        let result = ensemble_dict(py, filled.ensemble)?;
        result.set_item("primary_count", filled.primary_count)?;
        Ok(result)
    }
}
