use super::*;

/// Read a CASTEP .castep output: every run and ionic step with cell and
/// positions (Angstrom), energies (eV), forces (eV/A) and stress (GPa).
#[pyfunction]
pub(super) fn parse_castep_output<'py>(
    py: Python<'py>,
    #[pyo3(from_py_with = serialized_text)] text: &str,
) -> PyResult<Bound<'py, PyDict>> {
    let output = chematic_mol::parse_castep_output(text)
        .map_err(|e| PyValueError::new_err(e.to_string()))?;
    materials::json_loads(py, &output.to_json().to_string())
}
