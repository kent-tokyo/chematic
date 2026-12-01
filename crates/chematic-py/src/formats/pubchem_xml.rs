use super::*;

/// Read PubChem XML structural projections and preserve the source XML.
#[pyfunction]
pub(super) fn parse_pubchem_xml<'py>(
    py: Python<'py>,
    #[pyo3(from_py_with=serialized_text)] text: &str,
) -> PyResult<Bound<'py, PyAny>> {
    let record = chematic_mol::parse_pubchem_xml(text).map_err(PyValueError::new_err)?;
    let json = serde_json::to_string(&record).map_err(|e| PyValueError::new_err(e.to_string()))?;
    py.import("json")?.call_method1("loads", (json,))
}

/// Apply supported coordinate edits to the preserved PubChem XML source.
#[pyfunction]
pub(super) fn write_pubchem_xml(py: Python<'_>, document: &Bound<'_, PyDict>) -> PyResult<String> {
    let kwargs = PyDict::new(py);
    kwargs.set_item("allow_nan", false)?;
    let json: String = py
        .import("json")?
        .call_method("dumps", (document,), Some(&kwargs))?
        .extract()?;
    let doc: chematic_mol::PubchemXmlDocument =
        serde_json::from_str(&json).map_err(|e| PyValueError::new_err(e.to_string()))?;
    chematic_mol::write_pubchem_xml(&doc).map_err(PyValueError::new_err)
}
