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
