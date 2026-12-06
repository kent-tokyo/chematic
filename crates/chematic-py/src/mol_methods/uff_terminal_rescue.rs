use super::*;

fn diagnostic_dict<'py>(
    py: Python<'py>,
    report: chematic_ff::rdkit_uff::RdkitUffOptimizationReport,
) -> PyResult<Bound<'py, PyDict>> {
    let out = PyDict::new(py);
    out.set_item("status", report.status)?;
    out.set_item("cached_energy", report.cached_energy)?;
    out.set_item("energy_at_position", report.energy_at_position)?;
    out.set_item("max_abs_gradient", report.max_abs_gradient)?;
    Ok(out)
}

#[pymethods]
impl Mol {
    /// Experimentally retry a short-angle UFF stall by rotating a terminal heavy ligand.
    ///
    /// The original initial-coordinate force field is reused. A trial is accepted
    /// only when it lowers energy, meets the raw-gradient tolerance, and passes
    /// bounded geometry and declared-stereo screens. Unspecified stereo and
    /// physical conformer quality are not certified. Call on explicit-H graphs.
    #[pyo3(signature = (coords, *, max_iters = 200, gradient_tolerance = 0.01, max_trials = 16))]
    fn uff_terminal_angle_rescue<'py>(
        &self,
        py: Python<'py>,
        coords: Vec<[f64; 3]>,
        max_iters: u32,
        gradient_tolerance: f64,
        max_trials: usize,
    ) -> PyResult<Bound<'py, PyDict>> {
        let mol = self.inner.clone();
        let result = py
            .detach(move || {
                chematic_3d::rdkit_embed::uff_terminal_angle_rescue(
                    &mol,
                    &coords,
                    max_iters,
                    gradient_tolerance,
                    max_trials,
                )
            })
            .map_err(PyValueError::new_err)?;
        let out = PyDict::new(py);
        out.set_item("baseline", diagnostic_dict(py, result.baseline)?)?;
        out.set_item("result", diagnostic_dict(py, result.result)?)?;
        out.set_item("coordinates", result.coordinates)?;
        out.set_item("attempts", result.attempts)?;
        out.set_item("rescued", result.rescued)?;
        out.set_item("passes_screen", result.passes_screen)?;
        Ok(out)
    }
}
