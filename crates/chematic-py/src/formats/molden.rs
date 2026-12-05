use super::*;

/// Read the Molden geometry/vibration profile without unit conversion or
/// electronic-section loss. Unsupported sections raise ValueError.
#[pyfunction]
pub(super) fn parse_molden<'py>(
    py: Python<'py>,
    #[pyo3(from_py_with=serialized_text)] text: &str,
) -> PyResult<Bound<'py, PyDict>> {
    let record =
        chematic_mol::parse_molden(text).map_err(|e| PyValueError::new_err(e.to_string()))?;
    let json = serde_json::to_string(&record).map_err(|e| PyValueError::new_err(e.to_string()))?;
    json_loads(py, &json)
}

/// Write an edited Molden record, validating current fields and all dimensions.
#[pyfunction]
pub(super) fn write_molden(record: &Bound<'_, PyDict>) -> PyResult<String> {
    let json = json_dumps_strict(record.as_any())?;
    let record = chematic_mol::molden_record_from_json(&json)
        .map_err(|e| PyValueError::new_err(e.to_string()))?;
    chematic_mol::write_molden(&record).map_err(|e| PyValueError::new_err(e.to_string()))
}
