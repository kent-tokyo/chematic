use pyo3::{exceptions::PyValueError, prelude::*};

#[pyfunction]
fn _sds_validate_json(document_json: &str) -> PyResult<String> {
    chematic_sds::validate_json(document_json).map_err(|e| PyValueError::new_err(e.to_string()))
}

#[pyfunction]
fn _sds_roundtrip_json(document_json: &str) -> PyResult<String> {
    chematic_sds::StructuredDocument::from_json(document_json)
        .and_then(|d| d.to_json())
        .map_err(|e| PyValueError::new_err(e.to_string()))
}

#[pyfunction]
fn _sds_compare_json(old_json: &str, new_json: &str) -> PyResult<String> {
    chematic_sds::compare_json(old_json, new_json).map_err(|e| PyValueError::new_err(e.to_string()))
}

pub(crate) fn register(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add_function(wrap_pyfunction!(_sds_validate_json, m)?)?;
    m.add_function(wrap_pyfunction!(_sds_roundtrip_json, m)?)?;
    m.add_function(wrap_pyfunction!(_sds_compare_json, m)?)
}
