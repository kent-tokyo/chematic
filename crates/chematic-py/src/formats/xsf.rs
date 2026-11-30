use super::*;

fn failure(e: chematic_mol::XsfError) -> PyErr {
    PyValueError::new_err(e.to_string())
}

fn record_from_dict(
    py: Python<'_>,
    record: &Bound<'_, PyDict>,
) -> PyResult<chematic_mol::XsfRecord> {
    let kwargs = PyDict::new(py);
    kwargs.set_item("allow_nan", false)?;
    let json: String = py
        .import("json")?
        .call_method("dumps", (record,), Some(&kwargs))?
        .extract()?;
    chematic_mol::parse_xsf_json(&json, &chematic_mol::XsfLimits::default()).map_err(failure)
}

/// Read an XCrySDen XSF/AXSF file: cells, frames, forces and verbatim
/// blocks; numbers stay source decimal strings.
#[pyfunction]
pub(super) fn parse_xsf<'py>(
    py: Python<'py>,
    #[pyo3(from_py_with = serialized_text)] text: &str,
) -> PyResult<Bound<'py, PyDict>> {
    let record = chematic_mol::parse_xsf(text).map_err(failure)?;
    let json = serde_json::to_string(&record).map_err(|e| PyValueError::new_err(e.to_string()))?;
    materials::json_loads(py, &json)
}

/// Write a record from `parse_xsf`.
#[pyfunction]
pub(super) fn write_xsf(py: Python<'_>, record: &Bound<'_, PyDict>) -> PyResult<String> {
    chematic_mol::write_xsf(&record_from_dict(py, record)?).map_err(failure)
}

/// Atomic numbers, Angstrom positions, cell and forces of one frame of a
/// `parse_xsf` record.
#[pyfunction]
#[pyo3(signature = (record, frame = 0))]
pub(super) fn xsf_frame_geometry<'py>(
    py: Python<'py>,
    record: &Bound<'py, PyDict>,
    frame: usize,
) -> PyResult<Bound<'py, PyDict>> {
    let geometry = record_from_dict(py, record)?
        .frame_geometry(frame)
        .map_err(failure)?;
    let numbers: Vec<u8> = geometry
        .elements
        .iter()
        .map(|e| e.atomic_number())
        .collect();
    let json = serde_json::json!({
        "atomic_numbers": numbers,
        "positions": geometry.positions,
        "cell": geometry.cell,
        "forces": geometry.forces,
    })
    .to_string();
    materials::json_loads(py, &json)
}
