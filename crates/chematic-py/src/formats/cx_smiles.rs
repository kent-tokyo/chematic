use super::*;

/// Parse a CXSMILES string and return the molecule with CX metadata.
///
/// Returns a 2-tuple ``(mol, cx)`` where ``cx`` is a dict with:
///
/// - ``atom_labels``: list of atom label strings (or ``None`` per atom)
/// - ``atom_props``: list of ``{"atom_idx", "key", "value"}`` dicts
/// - ``atom_radicals``: list of radical class integers (or ``None`` per atom)
/// - ``wavy_bonds``: list of ``(bond_index, start_atom_index_or_None)`` pairs
/// - ``coordinates``: list of 3D triples in atom order, or ``None``
/// - ``atom_values``: decoded molfile values in atom order, or ``None``
/// - ``wedges``: list of ``(start_atom, bond, is_up)`` triples
///
/// Raises ``ValueError`` on parse failure. CXSMILES without a CX extension
/// block behaves like :func:`from_smiles` (all CX fields are empty).
///
///     mol, cx = chematic.from_cxsmiles("CC |$R1;R2$|")
///     print(cx['atom_labels'])   # ['R1', 'R2']
///
/// Accepts ``str`` or UTF-8 ``bytes``; malformed UTF-8 raises ``UnicodeDecodeError``.
#[pyfunction]
pub(super) fn from_cxsmiles<'py>(
    py: Python<'py>,
    #[pyo3(from_py_with = serialized_text)] s: &str,
) -> PyResult<(Mol, Bound<'py, PyDict>)> {
    let (cx, origins) = chematic_smiles::cx::parse_cxsmiles_with_wavy_origins(s)
        .map_err(|e| PyValueError::new_err(e.to_string()))?;

    let coordinates = chematic_smiles::cx::cx_coordinates(s, cx.mol.atom_count())
        .map_err(PyValueError::new_err)?
        .map(|points| points.iter().map(|p| (p.x, p.y, p.z)).collect::<Vec<_>>());
    let wedges: Vec<_> = chematic_smiles::cx::cx_wedges(s, &cx.mol)
        .map_err(PyValueError::new_err)?
        .iter()
        .map(|w| (w.atom.0, w.bond.0, w.up))
        .collect();
    let values = chematic_smiles::cx::cx_atom_values(s, cx.mol.atom_count())
        .map_err(PyValueError::new_err)?;
    let d = PyDict::new(py);
    d.set_item("atom_values", values)?;
    d.set_item("coordinates", coordinates)?;
    d.set_item("wedges", wedges)?;
    let labels: Vec<Option<&str>> = cx.atom_labels.iter().map(|l| l.as_deref()).collect();
    d.set_item("atom_labels", labels)?;
    let props: Vec<Bound<'py, PyDict>> = cx
        .atom_props
        .iter()
        .map(|p| {
            let pd = PyDict::new(py);
            pd.set_item("atom_idx", p.atom.0 as usize).unwrap();
            pd.set_item("key", &p.key).unwrap();
            pd.set_item("value", &p.value).unwrap();
            pd
        })
        .collect();
    d.set_item("atom_props", props)?;
    let radicals: Vec<Option<u8>> = cx.atom_radicals.clone();
    d.set_item("atom_radicals", radicals)?;
    let waves: Vec<(u32, Option<u32>)> = cx
        .wavy_bonds
        .iter()
        .zip(origins)
        .map(|(bond, atom)| (bond.0, atom.map(|a| a.0)))
        .collect();
    d.set_item("wavy_bonds", waves)?;

    Ok((
        Mol {
            num_rings_cache: Default::default(),
            inner: Arc::new(cx.mol),
            props: Default::default(),
        },
        d,
    ))
}

/// Normalize CXSMILES using the checked wavy-bond writer.
///
/// Raises ValueError for metadata the checked writer cannot preserve, including
/// bond-only waves, direct double-bond waves and unsupported groups.
/// Atom values, coordinates, zero and dative bonds, supported wedges and atom stereo groups are retained.
/// Unrecognized CX field classes are rejected; not all known-field payloads are validated.
#[pyfunction]
pub(super) fn normalize_cxsmiles_wavy_checked(
    #[pyo3(from_py_with = serialized_text)] s: &str,
) -> PyResult<String> {
    chematic_smiles::cx::cx_validate_known_fields(s).map_err(PyValueError::new_err)?;
    let (cx, origins) = chematic_smiles::cx::parse_cxsmiles_with_wavy_origins(s)
        .map_err(|e| PyValueError::new_err(e.to_string()))?;
    chematic_smiles::cx::cx_validate_atom_metadata(s, cx.mol.atom_count())
        .map_err(PyValueError::new_err)?;
    chematic_smiles::cx::cx_validate_bond_fields(s, &cx.mol).map_err(PyValueError::new_err)?;
    let coordinates = chematic_smiles::cx::cx_coordinates(s, cx.mol.atom_count())
        .map_err(PyValueError::new_err)?;
    let wedges = chematic_smiles::cx::cx_wedges(s, &cx.mol).map_err(PyValueError::new_err)?;
    chematic_smiles::cx::cx_validate_stereo_groups(s, &cx.mol).map_err(PyValueError::new_err)?;
    let values = chematic_smiles::cx::cx_atom_values(s, cx.mol.atom_count())
        .map_err(PyValueError::new_err)?;
    chematic_smiles::cx::write_cxsmiles_with_atom_values(
        &cx,
        &origins,
        coordinates.as_deref(),
        &wedges,
        values.as_deref(),
    )
    .map_err(PyValueError::new_err)
}
