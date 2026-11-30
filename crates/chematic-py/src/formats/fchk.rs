use super::*;

fn failure(e: chematic_mol::FchkError) -> PyErr {
    PyValueError::new_err(e.to_string())
}

fn record_from_dict(
    py: Python<'_>,
    record: &Bound<'_, PyDict>,
) -> PyResult<chematic_mol::FchkRecord> {
    let kwargs = PyDict::new(py);
    kwargs.set_item("allow_nan", false)?;
    let json: String = py
        .import("json")?
        .call_method("dumps", (record,), Some(&kwargs))?
        .extract()?;
    chematic_mol::parse_fchk_json(&json, &chematic_mol::FchkLimits::default()).map_err(failure)
}

/// Read a Gaussian formatted checkpoint: every section in file order, real
/// numbers as source decimal strings.
#[pyfunction]
pub(super) fn parse_fchk<'py>(
    py: Python<'py>,
    #[pyo3(from_py_with = serialized_text)] text: &str,
) -> PyResult<Bound<'py, PyDict>> {
    let record = chematic_mol::parse_fchk(text).map_err(failure)?;
    let json = serde_json::to_string(&record).map_err(|e| PyValueError::new_err(e.to_string()))?;
    materials::json_loads(py, &json)
}

/// Write a record from `parse_fchk` in Gaussian's layout.
#[pyfunction]
pub(super) fn write_fchk(py: Python<'_>, record: &Bound<'_, PyDict>) -> PyResult<String> {
    chematic_mol::write_fchk(&record_from_dict(py, record)?).map_err(failure)
}

/// Atomic numbers and Angstrom positions of a record from `parse_fchk`.
#[pyfunction]
pub(super) fn fchk_geometry(
    py: Python<'_>,
    record: &Bound<'_, PyDict>,
) -> PyResult<(Vec<u8>, Vec<[f64; 3]>)> {
    let geometry = record_from_dict(py, record)?.geometry().map_err(failure)?;
    Ok((
        geometry
            .elements
            .iter()
            .map(|e| e.atomic_number())
            .collect(),
        geometry.positions,
    ))
}
