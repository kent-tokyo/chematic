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

#[pyfunction]
fn _sds_screen_json(document_json: &str, as_of: &str) -> PyResult<String> {
    chematic_sds::screen_json(document_json, as_of)
        .map_err(|e| PyValueError::new_err(e.to_string()))
}

#[pyfunction]
fn _sds_assess_changes_json(documents: &str, previous: &str, current: &str) -> PyResult<String> {
    chematic_sds::assess_changes_json(documents, previous, current)
        .map_err(|e| PyValueError::new_err(e.to_string()))
}

#[pyfunction]
#[pyo3(signature = (mhlw_json, source_json=None))]
fn _sds_from_mhlw_json(mhlw_json: &str, source_json: Option<&str>) -> PyResult<String> {
    chematic_sds::from_mhlw_json(mhlw_json, source_json)
        .map_err(|e| PyValueError::new_err(e.to_string()))
}

#[pyfunction]
fn _sds_to_mhlw_json(document_json: &str) -> PyResult<String> {
    chematic_sds::to_mhlw_json(document_json).map_err(|e| PyValueError::new_err(e.to_string()))
}

pub(crate) fn register(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add_function(wrap_pyfunction!(_sds_validate_json, m)?)?;
    m.add_function(wrap_pyfunction!(_sds_roundtrip_json, m)?)?;
    m.add_function(wrap_pyfunction!(_sds_compare_json, m)?)?;
    m.add_function(wrap_pyfunction!(_sds_screen_json, m)?)?;
    m.add_function(wrap_pyfunction!(_sds_assess_changes_json, m)?)?;
    m.add_function(wrap_pyfunction!(_sds_from_mhlw_json, m)?)?;
    m.add_function(wrap_pyfunction!(_sds_to_mhlw_json, m)?)
}
