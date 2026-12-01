use super::*;

/// Read a Jaguar log: input, symmetrized, step and final geometries with
/// SCF energies, LMP2 energies, charge, multiplicity.
#[pyfunction]
pub(super) fn parse_jaguar_output<'py>(
    py: Python<'py>,
    #[pyo3(from_py_with = serialized_text)] text: &str,
) -> PyResult<Bound<'py, PyDict>> {
    let output = chematic_mol::parse_jaguar_output(text)
        .map_err(|e| PyValueError::new_err(e.to_string()))?;
    materials::json_loads(py, &output.to_json().to_string())
}
