use super::*;

/// Normalize CXSMILES using the checked wavy-bond writer.
///
/// Raises ValueError for metadata the checked writer cannot preserve, including
/// bond-only waves, direct double-bond waves, zero bonds and unsupported groups.
/// Coordinates, supported wedges and atom stereo groups are retained.
/// Unrecognized CX fields are not retained.
#[pyfunction]
pub(super) fn normalize_cxsmiles_wavy_checked(
    #[pyo3(from_py_with = serialized_text)] s: &str,
) -> PyResult<String> {
    let (cx, origins) = chematic_smiles::parse_cxsmiles_with_wavy_origins(s)
        .map_err(|e| PyValueError::new_err(e.to_string()))?;
    let coordinates =
        chematic_smiles::cx_coordinates(s, cx.mol.atom_count()).map_err(PyValueError::new_err)?;
    let wedges = chematic_smiles::cx_wedges(s, &cx.mol).map_err(PyValueError::new_err)?;
    chematic_smiles::cx_validate_stereo_groups(s, &cx.mol).map_err(PyValueError::new_err)?;
    chematic_smiles::write_cxsmiles_with_geometry(&cx, &origins, coordinates.as_deref(), &wedges)
        .map_err(PyValueError::new_err)
}
