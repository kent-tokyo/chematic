use super::*;

/// Read a Q-Chem log: every Standard Nuclear Orientation frame (Angstrom)
/// with its SCF energy (Hartree), charge and multiplicity.
#[pyfunction]
pub(super) fn parse_qchem_output<'py>(
    py: Python<'py>,
    #[pyo3(from_py_with = serialized_text)] text: &str,
) -> PyResult<Bound<'py, PyDict>> {
    let output =
        chematic_mol::parse_qchem_output(text).map_err(|e| PyValueError::new_err(e.to_string()))?;
    materials::json_loads(py, &output.to_json().to_string())
}
