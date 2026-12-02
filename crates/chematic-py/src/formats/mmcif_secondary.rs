use super::mmcif_structure::structure_error;
use super::*;

#[pyfunction]
#[pyo3(signature = (text, *, label_asym_id=None, label_seq_id=None))]
pub(super) fn mmcif_secondary_structure<'py>(
    py: Python<'py>,
    text: &str,
    label_asym_id: Option<&str>,
    label_seq_id: Option<i64>,
) -> PyResult<Vec<Bound<'py, PyDict>>> {
    if label_seq_id.is_some() && label_asym_id.is_none() {
        return Err(PyValueError::new_err("label_seq_id requires label_asym_id"));
    }
    let structure = chematic_mol::parse_mmcif_macromolecule(text).map_err(structure_error)?;
    structure
        .secondary_structure()
        .iter()
        .filter(|range| {
            label_asym_id.is_none_or(|chain| match label_seq_id {
                Some(position) => range.contains(chain, position),
                None => range.start_label_asym_id == chain || range.end_label_asym_id == chain,
            })
        })
        .map(|range| {
            let row = PyDict::new(py);
            row.set_item("id", &range.id)?;
            row.set_item("kind", range.kind.as_str())?;
            row.set_item("conformation_type", &range.conformation_type)?;
            row.set_item("sheet_id", &range.sheet_id)?;
            row.set_item("start_label_asym_id", &range.start_label_asym_id)?;
            row.set_item("start_label_seq_id", range.start_label_seq_id)?;
            row.set_item("end_label_asym_id", &range.end_label_asym_id)?;
            row.set_item("end_label_seq_id", range.end_label_seq_id)?;
            Ok(row)
        })
        .collect()
}
