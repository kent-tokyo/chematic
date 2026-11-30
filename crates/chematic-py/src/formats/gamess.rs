use super::*;

/// Read a GAMESS (US) or Firefly log: atoms, charge, multiplicity, every
/// geometry-search frame (Angstrom) and every final SCF energy (Hartree).
#[pyfunction]
pub(super) fn parse_gamess_output<'py>(
    py: Python<'py>,
    #[pyo3(from_py_with = serialized_text)] text: &str,
) -> PyResult<Bound<'py, PyDict>> {
    let output = chematic_mol::parse_gamess_output(text)
        .map_err(|e| PyValueError::new_err(e.to_string()))?;
    materials::json_loads(py, &output.to_json().to_string())
}
