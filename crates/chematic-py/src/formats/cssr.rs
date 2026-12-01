use super::*;

fn failure(e: chematic_mol::CssrError) -> PyErr {
    PyValueError::new_err(e.to_string())
}

/// Read a CSSR file as an editable dict (plus `atomic_numbers` and
/// `cartesian_positions`).
#[pyfunction]
pub(super) fn parse_cssr<'py>(
    py: Python<'py>,
    #[pyo3(from_py_with = serialized_text)] text: &str,
) -> PyResult<Bound<'py, PyDict>> {
    let record = chematic_mol::parse_cssr(text).map_err(failure)?;
    materials::json_loads(py, &record.to_json().to_string())
}

/// Write a record from `parse_cssr`.
#[pyfunction]
pub(super) fn write_cssr(py: Python<'_>, record: &Bound<'_, PyDict>) -> PyResult<String> {
    let kwargs = PyDict::new(py);
    kwargs.set_item("allow_nan", false)?;
    let json: String = py
        .import("json")?
        .call_method("dumps", (record,), Some(&kwargs))?
        .extract()?;
    let record = chematic_mol::CssrRecord::from_json(&json).map_err(failure)?;
    chematic_mol::write_cssr(&record).map_err(failure)
}
