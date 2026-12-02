use super::mmcif_structure::structure_error;
use super::*;

#[pyfunction]
#[pyo3(signature = (text, *, model_num=1, residue_index=None))]
pub(super) fn mmcif_deposited_connections<'py>(
    py: Python<'py>,
    text: &str,
    model_num: i32,
    residue_index: Option<usize>,
) -> PyResult<Vec<Bound<'py, PyDict>>> {
    let structure = chematic_mol::parse_mmcif_macromolecule(text).map_err(structure_error)?;
    structure
        .deposited_connections(model_num, residue_index)
        .map_err(structure_error)?
        .into_iter()
        .map(|connection| {
            let result = PyDict::new(py);
            result.set_item("source_index", connection.source_index)?;
            result.set_item("id", connection.id)?;
            result.set_item("kind", connection.kind)?;
            let endpoints = connection
                .endpoints
                .into_iter()
                .map(|endpoint| {
                    let row = PyDict::new(py);
                    let partner = endpoint.partner;
                    row.set_item("requires_symmetry", partner.requires_symmetry())?;
                    row.set_item("number", partner.number)?;
                    row.set_item("label_asym_id", partner.label_asym_id)?;
                    row.set_item("auth_asym_id", partner.auth_asym_id)?;
                    row.set_item("label_comp_id", partner.label_comp_id)?;
                    row.set_item("auth_comp_id", partner.auth_comp_id)?;
                    row.set_item("label_seq_id", partner.label_seq_id)?;
                    row.set_item("auth_seq_id", partner.auth_seq_id)?;
                    row.set_item("insertion_code", partner.insertion_code)?;
                    row.set_item("label_atom_id", partner.label_atom_id)?;
                    row.set_item("auth_atom_id", partner.auth_atom_id)?;
                    row.set_item("alt_id", partner.alt_id)?;
                    row.set_item("symmetry", partner.symmetry)?;
                    row.set_item("atom_indices", endpoint.atom_indices)?;
                    Ok(row)
                })
                .collect::<PyResult<Vec<_>>>()?;
            result.set_item("endpoints", endpoints)?;
            Ok(result)
        })
        .collect()
}
