use pyo3::{exceptions::PyValueError, prelude::*};

#[pyfunction]
fn _sds_validate_json(document_json: &str) -> PyResult<String> {
    chemilva_sds::validate_json(document_json).map_err(|e| PyValueError::new_err(e.to_string()))
}

#[pyfunction]
fn _sds_roundtrip_json(document_json: &str) -> PyResult<String> {
    chemilva_sds::Document::from_json(document_json)
        .and_then(|d| d.to_json())
        .map_err(|e| PyValueError::new_err(e.to_string()))
}

#[pyfunction]
fn _sds_validate_detailed_json(document_json: &str) -> PyResult<String> {
    chemilva_sds::Document::from_json(document_json)
        .and_then(|d| {
            serde_json::to_string(&d.validate_detailed())
                .map_err(|e| chemilva_sds::Error(e.to_string()))
        })
        .map_err(|e| PyValueError::new_err(e.to_string()))
}

pub(crate) fn register(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add_function(wrap_pyfunction!(_sds_validate_json, m)?)?;
    m.add_function(wrap_pyfunction!(_sds_roundtrip_json, m)?)?;
    m.add_function(wrap_pyfunction!(_sds_validate_detailed_json, m)?)
}
