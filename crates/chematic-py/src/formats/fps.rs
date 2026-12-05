use super::{json_dumps_strict, serialized_text};
use pyo3::exceptions::PyValueError;
use pyo3::prelude::*;
use pyo3::types::PyDict;

/// Parse a bounded FPS fingerprint document into its header and hex records.
#[pyfunction]
pub(super) fn parse_fps_document<'py>(
    py: Python<'py>,
    #[pyo3(from_py_with=serialized_text)] text: &str,
) -> PyResult<Bound<'py, PyAny>> {
    let doc = chematic_fp::parse_fps_document(text).map_err(PyValueError::new_err)?;
    let json = serde_json::to_string(&doc).map_err(|e| PyValueError::new_err(e.to_string()))?;
    py.import("json")?.call_method1("loads", (json,))
}

/// Validate and write a bounded FPS fingerprint document.
#[pyfunction]
pub(super) fn write_fps_document(document: &Bound<'_, PyDict>) -> PyResult<String> {
    let json = json_dumps_strict(document.as_any())?;
    if json.len() > 16 * 1024 * 1024 {
        return Err(PyValueError::new_err(
            "FPS document input byte limit exceeded",
        ));
    }
    let doc: chematic_fp::FpsDocument =
        serde_json::from_str(&json).map_err(|e| PyValueError::new_err(e.to_string()))?;
    chematic_fp::write_fps_document(&doc).map_err(PyValueError::new_err)
}
