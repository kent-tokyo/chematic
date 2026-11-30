use super::*;

/// Read a Quantum ESPRESSO pw.x output: every configuration of every run
/// with its cell (Angstrom), energy (Ry), forces (Ry/bohr) and stress
/// (Ry/bohr^3).
#[pyfunction]
pub(super) fn parse_pwscf_output<'py>(
    py: Python<'py>,
    #[pyo3(from_py_with = serialized_text)] text: &str,
) -> PyResult<Bound<'py, PyDict>> {
    let output =
        chematic_mol::parse_pwscf_output(text).map_err(|e| PyValueError::new_err(e.to_string()))?;
    materials::json_loads(py, &output.to_json().to_string())
}
