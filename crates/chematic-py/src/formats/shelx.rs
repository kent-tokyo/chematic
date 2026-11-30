use super::*;

fn failure(e: chematic_mol::ShelxError) -> PyErr {
    PyValueError::new_err(e.to_string())
}

/// Read a SHELX .ins/.res file: cell, LATT, SYMM, SFAC, FVAR, atoms and
/// Q peaks as coded in the file.
#[pyfunction]
pub(super) fn parse_shelx<'py>(
    py: Python<'py>,
    #[pyo3(from_py_with = serialized_text)] text: &str,
) -> PyResult<Bound<'py, PyDict>> {
    let doc = chematic_mol::parse_shelx(text).map_err(failure)?;
    materials::json_loads(py, &doc.to_json().to_string())
}

/// Decoded asymmetric unit of a SHELX file: names, atomic numbers,
/// fractional and Cartesian (Angstrom) positions, occupancies, lattice.
#[pyfunction]
pub(super) fn shelx_geometry<'py>(
    py: Python<'py>,
    #[pyo3(from_py_with = serialized_text)] text: &str,
) -> PyResult<Bound<'py, PyDict>> {
    let doc = chematic_mol::parse_shelx(text).map_err(failure)?;
    let json = doc.geometry_json().map_err(failure)?;
    materials::json_loads(py, &json.to_string())
}
