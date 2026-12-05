use super::identity_helpers::PyRdkitMmffConformer;
use super::*;

type FallbackConformer = (i32, Option<f64>, Vec<[f64; 3]>, Option<String>);
type PreviewGeometry = (usize, Option<f64>, Option<f64>, usize);

#[pyclass(name = "_PreparedCorrectedEmbedding", frozen)]
struct PyPreparedCorrectedEmbedding {
    inner: Arc<chematic_3d::rdkit_embed::PreparedCorrectedEmbedding>,
}

#[pymethods]
impl PyPreparedCorrectedEmbedding {
    fn embed(&self, py: Python<'_>, seed: i32) -> PyResult<Option<Vec<[f64; 3]>>> {
        let inner = Arc::clone(&self.inner);
        py.detach(move || inner.embed(seed))
            .map_err(|error| PyValueError::new_err(error.to_string()))
    }
}
type FallbackDiagnostics = (
    Vec<FallbackConformer>,
    usize,
    Option<String>,
    Option<usize>,
    Option<usize>,
    Option<usize>,
);

#[pymethods]
impl Mol {
    /// Prepare immutable corrected-gradient embedding data for timed attempts.
    #[pyo3(signature = (max_iterations = 0))]
    fn _timed_prepare_corrected(
        &self,
        py: Python<'_>,
        max_iterations: u32,
    ) -> PyResult<Py<PyPreparedCorrectedEmbedding>> {
        use chematic_3d::rdkit_embed::{PreparedCorrectedEmbedding, RdkitEmbedOptions};
        let mol = self.inner.clone();
        let options = RdkitEmbedOptions {
            max_iterations,
            ..Default::default()
        };
        let inner = py
            .detach(move || PreparedCorrectedEmbedding::new(&mol, &options))
            .map_err(|error| PyValueError::new_err(error.to_string()))?;
        Py::new(
            py,
            PyPreparedCorrectedEmbedding {
                inner: Arc::new(inner),
            },
        )
    }
    /// Prepare one corrected-gradient embedding for the timed worker.
    #[pyo3(signature = (random_seed = 42, max_iterations = 0))]
    fn _timed_embed_corrected(
        &self,
        py: Python<'_>,
        random_seed: i32,
        max_iterations: u32,
    ) -> PyResult<Option<Vec<[f64; 3]>>> {
        use chematic_3d::rdkit_embed::{RdkitEmbedOptions, etkdg_embed_multiple_confs_corrected};
        let options = RdkitEmbedOptions {
            random_seed,
            max_iterations,
            ..Default::default()
        };
        let mol = self.inner.clone();
        py.detach(move || etkdg_embed_multiple_confs_corrected(&mol, 1, &options))
            .map(|mut values| values.pop())
            .map_err(|error| PyValueError::new_err(error.to_string()))
    }

    /// Check declared stereochemistry before publishing a timed preview.
    #[pyo3(signature = (coords, *, require_regular_geometry=false))]
    fn _timed_stereo_valid(
        &self,
        coords: Vec<[f64; 3]>,
        require_regular_geometry: bool,
    ) -> PyResult<bool> {
        use chematic_3d::coords::{Coords3D, Point3};
        use chematic_3d::stereo_constraints::{verify_stereo, verify_stereo_with_geometry_screen};
        if coords.len() != self.inner.atom_count()
            || coords.iter().flatten().any(|v| !v.is_finite())
        {
            return Err(PyValueError::new_err("invalid embedded coordinates"));
        }
        let geometry = Coords3D {
            points: coords
                .into_iter()
                .map(|[x, y, z]| Point3::new(x, y, z))
                .collect(),
        };
        let result = if require_regular_geometry {
            verify_stereo_with_geometry_screen(&self.inner, &geometry).report
        } else {
            verify_stereo(&self.inner, &geometry)
        };
        Ok(result.n_violations() == 0 && result.n_unevaluable() == 0)
    }

    /// Report coarse geometry indicators for a provisional embedding.
    fn _timed_preview_geometry(
        &self,
        py: Python<'_>,
        coords: Vec<[f64; 3]>,
    ) -> PyResult<PreviewGeometry> {
        use chematic_3d::coords::{Coords3D, Point3};
        use chematic_3d::pipeline_v2::preview_geometry_diagnostics;
        let mol = self.inner.clone();
        py.detach(move || {
            let geometry = Coords3D {
                points: coords
                    .into_iter()
                    .map(|[x, y, z]| Point3::new(x, y, z))
                    .collect(),
            };
            preview_geometry_diagnostics(&mol, &geometry)
        })
        .map(|report| {
            (
                report.bond_count,
                report.worst_bond_length,
                report.bond_violation_rate_50pct,
                report.gross_clash_count,
            )
        })
        .ok_or_else(|| PyValueError::new_err("invalid preview coordinates"))
    }

    /// Optimize a previously prepared embedding without re-embedding it.
    #[pyo3(signature = (coords, *, max_mmff_iters = 200, repair_mmff_iters = 0))]
    fn _timed_optimize_embedded(
        &self,
        py: Python<'_>,
        coords: Vec<[f64; 3]>,
        max_mmff_iters: u32,
        repair_mmff_iters: u32,
    ) -> PyResult<FallbackDiagnostics> {
        use chematic_3d::rdkit_embed::optimize_embedded_checked_diagnostics;
        let mol = self.inner.clone();
        py.detach(move || {
            optimize_embedded_checked_diagnostics(
                &mol,
                vec![coords],
                max_mmff_iters,
                repair_mmff_iters,
            )
        })
        .map(|result| {
            let rows = result
                .conformers
                .into_iter()
                .map(|c| (c.status, c.energy, c.coords, c.force_field_error))
                .collect();
            (
                rows,
                result.embedded,
                result.force_field_error,
                result.stereo_violated,
                result.stereo_unevaluable,
                result.invalid_coordinates,
            )
        })
        .map_err(|error| PyValueError::new_err(error.to_string()))
    }

    /// Return conformers, embedded count, MMFF setup error, and counts of
    /// stereo violations, unevaluable stereo and invalid coordinates.
    /// Enhanced stereo groups raise ValueError because group semantics are not checked.
    /// Rejection counts describe discarded candidates after optimization or
    /// MMFF setup failure; some other failure reasons are not counted.
    #[pyo3(signature = (num_confs, *, random_seed = 42, max_iterations = 0,
                        max_mmff_iters = 200, repair_mmff_iters = 0))]
    fn etkdg_embed_multiple_confs_mixed_checked_diagnostics(
        &self,
        py: Python<'_>,
        num_confs: usize,
        random_seed: i32,
        max_iterations: u32,
        max_mmff_iters: u32,
        repair_mmff_iters: u32,
    ) -> PyResult<FallbackDiagnostics> {
        use chematic_3d::rdkit_embed::{
            RdkitEmbedOptions, etkdg_embed_multiple_confs_mixed_checked_diagnostics,
        };
        let options = RdkitEmbedOptions {
            random_seed,
            max_iterations,
            ..Default::default()
        };
        let mol = self.inner.clone();
        py.detach(move || {
            etkdg_embed_multiple_confs_mixed_checked_diagnostics(
                &mol,
                num_confs,
                &options,
                max_mmff_iters,
                repair_mmff_iters,
            )
        })
        .map(|result| {
            let rows = result
                .conformers
                .into_iter()
                .map(|c| (c.status, c.energy, c.coords, c.force_field_error))
                .collect();
            (
                rows,
                result.embedded,
                result.force_field_error,
                result.stereo_violated,
                result.stereo_unevaluable,
                result.invalid_coordinates,
            )
        })
        .map_err(|error| PyValueError::new_err(error.to_string()))
    }
    /// Return (status, optional energy, coordinates, optional MMFF error).
    /// Status -1 retains the embedded coordinates after MMFF setup fails.
    /// Enhanced stereo groups raise ValueError because group semantics are not checked.
    #[pyo3(signature = (num_confs, *, random_seed = 42, max_iterations = 0,
                        max_mmff_iters = 200, repair_mmff_iters = 0))]
    fn etkdg_embed_multiple_confs_mixed_checked_with_fallback(
        &self,
        py: Python<'_>,
        num_confs: usize,
        random_seed: i32,
        max_iterations: u32,
        max_mmff_iters: u32,
        repair_mmff_iters: u32,
    ) -> PyResult<Vec<FallbackConformer>> {
        use chematic_3d::rdkit_embed::{
            RdkitEmbedOptions, etkdg_embed_multiple_confs_mixed_checked_with_fallback,
        };
        let options = RdkitEmbedOptions {
            random_seed,
            max_iterations,
            ..Default::default()
        };
        let mol = self.inner.clone();
        py.detach(move || {
            etkdg_embed_multiple_confs_mixed_checked_with_fallback(
                &mol,
                num_confs,
                &options,
                max_mmff_iters,
                repair_mmff_iters,
            )
        })
        .map(|conformers| {
            conformers
                .into_iter()
                .map(|c| (c.status, c.energy, c.coords, c.force_field_error))
                .collect()
        })
        .map_err(|error| PyValueError::new_err(error.to_string()))
    }
    /// Generate and optimize one ensemble using the corrected ETKDG torsion
    /// gradient. This uses the requested number of embedding attempts and
    /// MMFF94 minimizations without the extra batches in the quality profile.
    /// Status 0 additionally requires a finite final gradient whose largest
    /// absolute component is at most 0.01 kcal/mol/angstrom.
    /// If minimization violates declared stereo, the embedded coordinates are
    /// returned with status 1 when their stereo is evaluable and correct.
    /// Candidates whose embedded and optimized stereo both fail are omitted.
    /// Enhanced stereo groups raise ValueError because group semantics are not checked.
    /// `repair_mmff_iters` enables a bounded retry for near-linear nitrogen
    /// and supported aromatic carbon centers.
    /// When MMFF94 cannot be set up (for example Co, B, Hg or Zn), the default
    /// `mmff_unavailable="coordinates"` returns the stereo-checked embedded
    /// coordinates with status -1 and NaN energy and emits a `RuntimeWarning`
    /// naming the force-field error; `mmff_unavailable="error"` raises
    /// `ValueError` instead.
    #[pyo3(signature = (num_confs, *, random_seed = 42, max_iterations = 0, et_version = 2,
                        max_mmff_iters = 200, repair_mmff_iters = 0,
                        mmff_unavailable = "coordinates"))]
    #[allow(clippy::too_many_arguments)]
    fn etkdg_embed_multiple_confs_mmff_corrected(
        &self,
        py: Python<'_>,
        num_confs: usize,
        random_seed: i32,
        max_iterations: u32,
        et_version: u32,
        max_mmff_iters: u32,
        repair_mmff_iters: u32,
        mmff_unavailable: &str,
    ) -> PyResult<Vec<PyRdkitMmffConformer>> {
        use chematic_3d::rdkit_embed::{
            RdkitEmbedOptions, etkdg_embed_multiple_confs_mmff_corrected_with_fallback,
        };
        let raise_unavailable = match mmff_unavailable {
            "coordinates" => false,
            "error" => true,
            other => {
                return Err(PyValueError::new_err(format!(
                    "mmff_unavailable must be 'coordinates' or 'error', got {other:?}"
                )));
            }
        };
        let options = RdkitEmbedOptions {
            random_seed,
            max_iterations,
            et_version,
            ..Default::default()
        };
        let mol = self.inner.clone();
        let diagnostics = py
            .detach(move || {
                etkdg_embed_multiple_confs_mmff_corrected_with_fallback(
                    &mol,
                    num_confs,
                    &options,
                    max_mmff_iters,
                    repair_mmff_iters,
                )
            })
            .map_err(|error| PyValueError::new_err(error.to_string()))?;
        if let Some(reason) = &diagnostics.force_field_error {
            let message = format!("RDKit-compatible MMFF94: {reason}");
            if raise_unavailable {
                return Err(PyValueError::new_err(message));
            }
            let warning = format!(
                "{message}; returning {} unoptimized embedded conformer(s) with status -1 \
                 and NaN energy (not MMFF minima). Pass mmff_unavailable=\"error\" to raise, \
                 or use etkdg_embed_multiple_confs_mmff_corrected_report for per-conformer outcomes",
                diagnostics.conformers.len()
            );
            PyErr::warn(
                py,
                py.get_type::<pyo3::exceptions::PyRuntimeWarning>().as_any(),
                &std::ffi::CString::new(warning).unwrap_or_default(),
                1,
            )?;
        }
        Ok(diagnostics
            .conformers
            .into_iter()
            .map(|conformer| {
                (
                    conformer.status,
                    conformer.energy.unwrap_or(f64::NAN),
                    conformer.coords,
                )
            })
            .collect())
    }

    /// Generate an RDKit-compatible-gradient ensemble with the same stereo,
    /// final-gradient and optional nitrogen checks as the corrected profile.
    /// Enhanced stereo groups raise ValueError because group semantics are not checked.
    #[pyo3(signature = (num_confs, *, random_seed = 42, max_iterations = 0,
                        max_mmff_iters = 200, repair_mmff_iters = 0))]
    fn etkdg_embed_multiple_confs_mmff_compatible_checked(
        &self,
        py: Python<'_>,
        num_confs: usize,
        random_seed: i32,
        max_iterations: u32,
        max_mmff_iters: u32,
        repair_mmff_iters: u32,
    ) -> PyResult<Vec<PyRdkitMmffConformer>> {
        use chematic_3d::rdkit_embed::{
            RdkitEmbedOptions, etkdg_embed_multiple_confs_mmff_compatible_checked,
        };
        let options = RdkitEmbedOptions {
            random_seed,
            max_iterations,
            ..Default::default()
        };
        let mol = self.inner.clone();
        py.detach(move || {
            etkdg_embed_multiple_confs_mmff_compatible_checked(
                &mol,
                num_confs,
                &options,
                max_mmff_iters,
                repair_mmff_iters,
            )
        })
        .map(|conformers| {
            conformers
                .into_iter()
                .map(|conformer| (conformer.status, conformer.energy, conformer.coords))
                .collect()
        })
        .map_err(|error| PyValueError::new_err(error.to_string()))
    }

    /// Split one checked ensemble between compatibility and corrected gradients.
    /// Enhanced stereo groups raise ValueError because group semantics are not checked.
    #[pyo3(signature = (num_confs, *, random_seed = 42, max_iterations = 0,
                        max_mmff_iters = 200, repair_mmff_iters = 0))]
    fn etkdg_embed_multiple_confs_mmff_mixed_checked(
        &self,
        py: Python<'_>,
        num_confs: usize,
        random_seed: i32,
        max_iterations: u32,
        max_mmff_iters: u32,
        repair_mmff_iters: u32,
    ) -> PyResult<Vec<PyRdkitMmffConformer>> {
        use chematic_3d::rdkit_embed::{
            RdkitEmbedOptions, etkdg_embed_multiple_confs_mmff_mixed_checked,
        };
        let options = RdkitEmbedOptions {
            random_seed,
            max_iterations,
            ..Default::default()
        };
        let mol = self.inner.clone();
        py.detach(move || {
            etkdg_embed_multiple_confs_mmff_mixed_checked(
                &mol,
                num_confs,
                &options,
                max_mmff_iters,
                repair_mmff_iters,
            )
        })
        .map(|conformers| {
            conformers
                .into_iter()
                .map(|conformer| (conformer.status, conformer.energy, conformer.coords))
                .collect()
        })
        .map_err(|error| PyValueError::new_err(error.to_string()))
    }
}

/// Convert a Rust checked-ensemble report into the Python report dictionary.
fn report_to_dict<'py>(
    py: Python<'py>,
    report: chematic_3d::rdkit_embed::CheckedEnsembleReport,
) -> PyResult<Bound<'py, PyDict>> {
    let diagnostics = report.diagnostics;
    let rows = PyList::empty(py);
    for (conformer, outcome) in diagnostics.conformers.into_iter().zip(report.outcomes) {
        let row = PyDict::new(py);
        row.set_item("status", conformer.status)?;
        row.set_item("outcome", outcome.as_str())?;
        row.set_item("minimized", outcome.is_minimized())?;
        row.set_item("energy", conformer.energy)?;
        row.set_item("coordinates", conformer.coords)?;
        row.set_item("force_field_error", conformer.force_field_error)?;
        rows.append(row)?;
    }
    let result = PyDict::new(py);
    result.set_item("conformers", rows)?;
    result.set_item("embedded", diagnostics.embedded)?;
    result.set_item("force_field_error", diagnostics.force_field_error)?;
    result.set_item("stereo_violated", diagnostics.stereo_violated)?;
    result.set_item("stereo_unevaluable", diagnostics.stereo_unevaluable)?;
    result.set_item("invalid_coordinates", diagnostics.invalid_coordinates)?;
    Ok(result)
}

#[pymethods]
impl Mol {
    /// Minimize atom-ordered conformers with tetrahedral/E-Z stereo checks.
    /// Enhanced, allene and other non-tetrahedral stereo raise ValueError.
    /// Coordinate components outside +/-1,000,000 angstrom raise ValueError.
    /// Non-finite MMFF energies raise ValueError for the whole batch.
    /// A converged MMFF minimum is not an experimental-pose guarantee.
    #[pyo3(signature = (conformers, *, max_mmff_iters = 200, repair_mmff_iters = 0))]
    fn optimize_embedded_mmff_checked_report<'py>(
        &self,
        py: Python<'py>,
        conformers: Vec<Vec<[f64; 3]>>,
        max_mmff_iters: u32,
        repair_mmff_iters: u32,
    ) -> PyResult<Bound<'py, PyDict>> {
        use chematic_3d::rdkit_embed::optimize_embedded_checked_report;
        let mol = self.inner.clone();
        let report = py
            .detach(move || {
                optimize_embedded_checked_report(
                    &mol,
                    conformers,
                    max_mmff_iters,
                    repair_mmff_iters,
                )
            })
            .map_err(|error| PyValueError::new_err(error.to_string()))?;
        report_to_dict(py, report)
    }
}

#[pymethods]
impl Mol {
    /// Corrected-gradient ensemble as a report that names each conformer's
    /// outcome. Same embedding, checks and options as
    /// `etkdg_embed_multiple_confs_mmff_corrected`, but MMFF94 setup failure
    /// is reported in the result instead of by a warning or exception.
    /// Enhanced stereo groups raise ValueError because group semantics are not checked.
    ///
    /// Returns a dict with `conformers` (a list of dicts with `status`,
    /// `outcome`, `minimized`, `energy`, `coordinates`, `force_field_error`)
    /// and the counts `embedded`, `force_field_error`, `stereo_violated`,
    /// `stereo_unevaluable` and `invalid_coordinates`. `outcome` is one of
    /// `"converged"`, `"not_converged"`, `"line_search_failed"`,
    /// `"embedded_retained"` (minimization broke declared stereo, embedded
    /// coordinates kept, energy evaluated there) or `"mmff_unavailable"`
    /// (MMFF94 could not be set up, no energy).
    #[pyo3(signature = (num_confs, *, random_seed = 42, max_iterations = 0, et_version = 2,
                        max_mmff_iters = 200, repair_mmff_iters = 0))]
    #[allow(clippy::too_many_arguments)]
    fn etkdg_embed_multiple_confs_mmff_corrected_report<'py>(
        &self,
        py: Python<'py>,
        num_confs: usize,
        random_seed: i32,
        max_iterations: u32,
        et_version: u32,
        max_mmff_iters: u32,
        repair_mmff_iters: u32,
    ) -> PyResult<Bound<'py, PyDict>> {
        use chematic_3d::rdkit_embed::{
            RdkitEmbedOptions, etkdg_embed_multiple_confs_mmff_corrected_report,
        };
        let options = RdkitEmbedOptions {
            random_seed,
            max_iterations,
            et_version,
            ..Default::default()
        };
        let mol = self.inner.clone();
        let report = py
            .detach(move || {
                etkdg_embed_multiple_confs_mmff_corrected_report(
                    &mol,
                    num_confs,
                    &options,
                    max_mmff_iters,
                    repair_mmff_iters,
                )
            })
            .map_err(|error| PyValueError::new_err(error.to_string()))?;
        report_to_dict(py, report)
    }

    /// Mixed checked ensemble as a report with a named outcome per
    /// conformer; see `etkdg_embed_multiple_confs_mmff_corrected_report`
    /// for the result layout.
    /// Enhanced stereo groups raise ValueError because group semantics are not checked.
    #[pyo3(signature = (num_confs, *, random_seed = 42, max_iterations = 0,
                        max_mmff_iters = 200, repair_mmff_iters = 0))]
    fn etkdg_embed_multiple_confs_mixed_checked_report<'py>(
        &self,
        py: Python<'py>,
        num_confs: usize,
        random_seed: i32,
        max_iterations: u32,
        max_mmff_iters: u32,
        repair_mmff_iters: u32,
    ) -> PyResult<Bound<'py, PyDict>> {
        use chematic_3d::rdkit_embed::{
            RdkitEmbedOptions, etkdg_embed_multiple_confs_mixed_checked_report,
        };
        let options = RdkitEmbedOptions {
            random_seed,
            max_iterations,
            ..Default::default()
        };
        let mol = self.inner.clone();
        let report = py
            .detach(move || {
                etkdg_embed_multiple_confs_mixed_checked_report(
                    &mol,
                    num_confs,
                    &options,
                    max_mmff_iters,
                    repair_mmff_iters,
                )
            })
            .map_err(|error| PyValueError::new_err(error.to_string()))?;
        report_to_dict(py, report)
    }
}
