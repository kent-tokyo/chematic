use super::*;

/// Read an NWChem log: every geometry table (Angstrom) with its SCF/DFT
/// energy, total energies, energy-gradient tables, charge, multiplicity.
#[pyfunction]
pub(super) fn parse_nwchem_output<'py>(
    py: Python<'py>,
    #[pyo3(from_py_with = serialized_text)] text: &str,
) -> PyResult<Bound<'py, PyDict>> {
    let output = chematic_mol::parse_nwchem_output(text)
        .map_err(|e| PyValueError::new_err(e.to_string()))?;
    materials::json_loads(py, &output.to_json().to_string())
}
