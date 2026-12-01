use super::*;

/// Write a Cartesian Q-Chem molecule and REM section from structured fields.
#[pyfunction]
pub(super) fn write_qchem_input(record: &Bound<'_, PyDict>) -> PyResult<String> {
    let kwargs = PyDict::new(record.py());
    kwargs.set_item("allow_nan", false)?;
    let json: String = record
        .py()
        .import("json")?
        .call_method("dumps", (record,), Some(&kwargs))?
        .extract()?;
    let input: chematic_mol::QchemInput =
        serde_json::from_str(&json).map_err(|e| PyValueError::new_err(e.to_string()))?;
    chematic_mol::write_qchem_input(&input).map_err(PyValueError::new_err)
}
