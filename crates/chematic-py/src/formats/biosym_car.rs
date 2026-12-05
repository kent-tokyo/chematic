use super::*;

fn failure(e: chematic_mol::BiosymCarError) -> PyErr {
    PyValueError::new_err(e.to_string())
}

/// Read a Biosym CAR file as an editable dict (plus `atomic_numbers`).
#[pyfunction]
pub(super) fn parse_biosym_car<'py>(
    py: Python<'py>,
    #[pyo3(from_py_with = serialized_text)] text: &str,
) -> PyResult<Bound<'py, PyDict>> {
    let record = chematic_mol::parse_biosym_car(text).map_err(failure)?;
    materials::json_loads(py, &record.to_json().to_string())
}

/// Write a record from `parse_biosym_car`.
#[pyfunction]
pub(super) fn write_biosym_car(record: &Bound<'_, PyDict>) -> PyResult<String> {
    let json = json_dumps_strict(record.as_any())?;
    let record = chematic_mol::BiosymCarRecord::from_json(&json).map_err(failure)?;
    chematic_mol::write_biosym_car(&record).map_err(failure)
}
