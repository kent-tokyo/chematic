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

fn dielectric(
    model: &str,
    constant: Option<f64>,
) -> PyResult<chematic_3d::rdkit_embed::CompactDielectric> {
    use chematic_3d::rdkit_embed::CompactDielectric;
    match model {
        "constant" => Ok(CompactDielectric::Constant(constant.unwrap_or(1.0))),
        "distance" => Ok(CompactDielectric::Distance(constant.unwrap_or(4.0))),
        _ => Err(PyValueError::new_err(
            "dielectric must be \"constant\" or \"distance\"",
        )),
    }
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
    ///
    /// `dielectric="distance"` minimizes and ranks with MMFF94's
    /// distance-dependent dielectric (RDKit `SetMMFFDielectricModel(2)`,
    /// `dielectric_constant` defaults to 4.0 there and to 1.0 for
    /// `"constant"`). It damps intramolecular electrostatics and, on recently
    /// released PDB ligands, put the first conformers closer to crystal poses
    /// than RDKit's default constant dielectric. Energies use the chosen model.
    ///
    /// `first="basin"` returns the same conformers as `first="energy"` but
    /// moves to the front the one standing for the largest Boltzmann-weighted
    /// neighbourhood (kT 1 kcal/mol, 1 Å); the rest keep energy order.
    #[pyo3(signature = (max_conformers = 10, *, candidates = 50, rms_threshold = 1.0,
                        random_seed = 42, max_iters = 500, energy_window = None,
                        dielectric = "constant", dielectric_constant = None,
                        first = "energy"))]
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
        dielectric: &str,
        dielectric_constant: Option<f64>,
        first: &str,
    ) -> PyResult<Bound<'py, PyDict>> {
        use chematic_3d::rdkit_embed::{
            CompactEnsembleOptions, CompactFirst, RdkitEmbedOptions,
            compact_conformer_ensemble_with_selection,
        };
        let model = self::dielectric(dielectric, dielectric_constant)?;
        let first = match first {
            "energy" => CompactFirst::LowestEnergy,
            "basin" => CompactFirst::BASIN,
            _ => {
                return Err(PyValueError::new_err(
                    "first must be \"energy\" or \"basin\"",
                ));
            }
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
            .detach(move || {
                compact_conformer_ensemble_with_selection(&mol, &embed, &options, model, first)
            })
            .map_err(|error| PyValueError::new_err(error.to_string()))?;
        ensemble_dict(py, ensemble)
    }

    /// Named preset for poses close to crystal structures: exactly
    /// `compact_conformer_ensemble(10, dielectric="distance",
    /// random_seed=random_seed)` (50 ETKDGv3 candidates, MMFF94 with a
    /// distance-dependent dielectric, at most 10 conformers 1 Å apart).
    /// Returns the same dict. Call on `add_hydrogens()` output. The defaults
    /// of `compact_conformer_ensemble` and the embedding methods stay
    /// RDKit-compatible; this preset is opt-in.
    #[pyo3(signature = (*, random_seed = 42))]
    fn pose_accuracy_conformers<'py>(
        &self,
        py: Python<'py>,
        random_seed: i32,
    ) -> PyResult<Bound<'py, PyDict>> {
        let mol = self.inner.clone();
        let ensemble = py
            .detach(move || {
                chematic_3d::rdkit_embed::pose_accuracy_conformer_ensemble(&mol, random_seed)
            })
            .map_err(|error| PyValueError::new_err(error.to_string()))?;
        ensemble_dict(py, ensemble)
    }

    /// Keep the ordinary compact result first, then fill any remaining slots
    /// at a smaller RMS threshold. `primary_count` marks the ordinary prefix;
    /// supplemental conformers need only meet `fill_rms_threshold`.
    /// This does not certify physical geometry, stereo or pose quality.
    #[pyo3(signature = (max_conformers = 10, *, candidates = 50, rms_threshold = 1.0,
                        fill_rms_threshold = 0.5, random_seed = 42, max_iters = 500,
                        energy_window = None, dielectric = "constant",
                        dielectric_constant = None))]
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
        dielectric: &str,
        dielectric_constant: Option<f64>,
    ) -> PyResult<Bound<'py, PyDict>> {
        use chematic_3d::rdkit_embed::{
            CompactEnsembleOptions, RdkitEmbedOptions,
            compact_conformer_ensemble_with_fill_and_dielectric,
        };
        let model = self::dielectric(dielectric, dielectric_constant)?;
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
                compact_conformer_ensemble_with_fill_and_dielectric(
                    &mol,
                    &embed,
                    &options,
                    fill_rms_threshold,
                    model,
                )
            })
            .map_err(|error| PyValueError::new_err(error.to_string()))?;
        let result = ensemble_dict(py, filled.ensemble)?;
        result.set_item("primary_count", filled.primary_count)?;
        Ok(result)
    }
}
