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

/// Write Open Babel ADF Cartesian input with charge and unpaired-spin count.
#[pyfunction]
pub(super) fn write_openbabel_adf(record: &Bound<'_, PyDict>) -> PyResult<String> {
    let kwargs = PyDict::new(record.py());
    kwargs.set_item("allow_nan", false)?;
    let json: String = record
        .py()
        .import("json")?
        .call_method("dumps", (record,), Some(&kwargs))?
        .extract()?;
    let input: chematic_mol::QchemInput =
        serde_json::from_str(&json).map_err(|e| PyValueError::new_err(e.to_string()))?;
    if !input.rem.is_empty() || input.comment.is_some() {
        return Err(PyValueError::new_err(
            "ADF input does not accept Q-Chem comments or REM keywords",
        ));
    }
    chematic_mol::write_openbabel_adf(
        &input
            .atoms
            .iter()
            .map(|a| (a.atomic_number, a.position))
            .collect::<Vec<_>>(),
        input.charge,
        input.multiplicity,
    )
    .map_err(PyValueError::new_err)
}

/// Read a bounded Open Babel Cartesian ADF template.
#[pyfunction]
pub(super) fn parse_adf_input<'py>(
    py: Python<'py>,
    #[pyo3(from_py_with=serialized_text)] text: &str,
) -> PyResult<Bound<'py, PyAny>> {
    let record = chematic_mol::parse_adf_input(text).map_err(PyValueError::new_err)?;
    let json = serde_json::to_string(&record).map_err(|e| PyValueError::new_err(e.to_string()))?;
    py.import("json")?.call_method1("loads", (json,))
}

/// Write a bounded Open Babel Cartesian ADF template.
#[pyfunction]
pub(super) fn write_adf_input(record: &Bound<'_, PyDict>) -> PyResult<String> {
    let kwargs = PyDict::new(record.py());
    kwargs.set_item("allow_nan", false)?;
    let json: String = record
        .py()
        .import("json")?
        .call_method("dumps", (record,), Some(&kwargs))?
        .extract()?;
    let input: chematic_mol::AdfInput =
        serde_json::from_str(&json).map_err(|e| PyValueError::new_err(e.to_string()))?;
    chematic_mol::write_adf_input(&input).map_err(PyValueError::new_err)
}

/// Write a Molpro XYZ geometry block from atom records (no electronic state).
#[pyfunction]
pub(super) fn write_molpro_geometry(atoms: &Bound<'_, pyo3::types::PyList>) -> PyResult<String> {
    let kwargs = PyDict::new(atoms.py());
    kwargs.set_item("allow_nan", false)?;
    let json: String = atoms
        .py()
        .import("json")?
        .call_method("dumps", (atoms,), Some(&kwargs))?
        .extract()?;
    let atoms: Vec<chematic_mol::QchemAtom> =
        serde_json::from_str(&json).map_err(|e| PyValueError::new_err(e.to_string()))?;
    let atoms: Vec<_> = atoms
        .iter()
        .map(|a| (a.atomic_number, a.position))
        .collect();
    chematic_mol::write_molpro_geometry(&atoms).map_err(PyValueError::new_err)
}

/// Read one Cartesian Q-Chem input job into a structured record.
#[pyfunction]
pub(super) fn parse_qchem_input<'py>(
    py: Python<'py>,
    #[pyo3(from_py_with=serialized_text)] text: &str,
) -> PyResult<Bound<'py, PyAny>> {
    let record = chematic_mol::parse_qchem_input(text).map_err(PyValueError::new_err)?;
    let json = serde_json::to_string(&record).map_err(|e| PyValueError::new_err(e.to_string()))?;
    py.import("json")?.call_method1("loads", (json,))
}
