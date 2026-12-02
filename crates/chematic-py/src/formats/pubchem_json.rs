use super::*;

/// Read PubChem compound JSON (`PC_Compounds`): one dict per compound with
/// atoms, bonds, total charge, conformers, the source object and `smiles`.
#[pyfunction]
pub(super) fn parse_pubchem_json<'py>(
    py: Python<'py>,
    #[pyo3(from_py_with = serialized_text)] text: &str,
) -> PyResult<Bound<'py, PyAny>> {
    let compounds =
        chematic_mol::parse_pubchem_json(text).map_err(|e| PyValueError::new_err(e.to_string()))?;
    let json: Vec<serde_json::Value> = compounds.iter().map(|c| c.to_json()).collect();
    let text = serde_json::Value::Array(json).to_string();
    py.import("json")?.call_method1("loads", (text,))
}

/// Serialize parsed compound records, preserving source metadata and edited coordinates.
#[pyfunction]
pub(super) fn write_pubchem_json(
    py: Python<'_>,
    records: &Bound<'_, pyo3::types::PyList>,
) -> PyResult<String> {
    let kwargs = PyDict::new(py);
    kwargs.set_item("allow_nan", false)?;
    let json: String = py
        .import("json")?
        .call_method("dumps", (records,), Some(&kwargs))?
        .extract()?;
    let compounds: Vec<chematic_mol::PubchemCompound> =
        serde_json::from_str(&json).map_err(|e| PyValueError::new_err(e.to_string()))?;
    chematic_mol::write_pubchem_json(&compounds).map_err(|e| PyValueError::new_err(e.to_string()))
}
