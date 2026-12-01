use super::*;

/// Read a Molpro output: ATOMIC COORDINATES and optimization geometries,
/// every `!` energy line, charge, multiplicity.
#[pyfunction]
pub(super) fn parse_molpro_output<'py>(
    py: Python<'py>,
    #[pyo3(from_py_with = serialized_text)] text: &str,
) -> PyResult<Bound<'py, PyDict>> {
    let output = chematic_mol::parse_molpro_output(text)
        .map_err(|e| PyValueError::new_err(e.to_string()))?;
    materials::json_loads(py, &output.to_json().to_string())
}
