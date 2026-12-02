use super::*;

/// Read a bounded Cartesian PQS input.
#[pyfunction]
pub(super) fn parse_pqs<'py>(
    py: Python<'py>,
    #[pyo3(from_py_with=serialized_text)] text: &str,
) -> PyResult<Bound<'py, PyAny>> {
    let record = chematic_mol::parse_pqs(text).map_err(PyValueError::new_err)?;
    let json = serde_json::to_string(&record).map_err(|e| PyValueError::new_err(e.to_string()))?;
    py.import("json")?.call_method1("loads", (json,))
}
/// Write a bounded Cartesian PQS input.
#[pyfunction]
pub(super) fn write_pqs(record: &Bound<'_, PyDict>) -> PyResult<String> {
    let kwargs = PyDict::new(record.py());
    kwargs.set_item("allow_nan", false)?;
    let json: String = record
        .py()
        .import("json")?
        .call_method("dumps", (record,), Some(&kwargs))?
        .extract()?;
    let record: chematic_mol::PqsInput =
        serde_json::from_str(&json).map_err(|e| PyValueError::new_err(e.to_string()))?;
    chematic_mol::write_pqs(&record).map_err(PyValueError::new_err)
}
