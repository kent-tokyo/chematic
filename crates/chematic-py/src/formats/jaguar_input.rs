use super::*;

/// Read a bounded Cartesian Jaguar input.
#[pyfunction]
pub(super) fn parse_jaguar_input<'py>(
    py: Python<'py>,
    #[pyo3(from_py_with=serialized_text)] text: &str,
) -> PyResult<Bound<'py, PyAny>> {
    let record = chematic_mol::parse_jaguar_input(text).map_err(PyValueError::new_err)?;
    let json = serde_json::to_string(&record).map_err(|e| PyValueError::new_err(e.to_string()))?;
    py.import("json")?.call_method1("loads", (json,))
}
/// Write a bounded Cartesian Jaguar input.
#[pyfunction]
pub(super) fn write_jaguar_input(record: &Bound<'_, PyDict>) -> PyResult<String> {
    let json = json_dumps_strict(record.as_any())?;
    let record: chematic_mol::JaguarInput =
        serde_json::from_str(&json).map_err(|e| PyValueError::new_err(e.to_string()))?;
    chematic_mol::write_jaguar_input(&record).map_err(PyValueError::new_err)
}
