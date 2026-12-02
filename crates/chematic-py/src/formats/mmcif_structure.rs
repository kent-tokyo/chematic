use super::*;

use chematic_mol::{
    MmcifStructureError, parse_ccd_component, parse_mmcif_structure as read_structure,
};

fn structure_error(error: MmcifStructureError) -> PyErr {
    PyValueError::new_err(error.to_string())
}

/// Inspect all residue identities and original atom rows for the workflow.
#[pyfunction]
pub(super) fn parse_mmcif_structure<'py>(
    py: Python<'py>,
    text: &str,
) -> PyResult<Bound<'py, PyDict>> {
    let structure = read_structure(text).map_err(structure_error)?;
    mmcif_residues::mmcif_residues_to_pydict(py, structure.document())
}

#[pyfunction]
#[pyo3(signature = (text, residue_index, ccd_text, *, alt_id=None, allow_stereo_loss=false))]
pub(super) fn extract_mmcif_ligand<'py>(
    py: Python<'py>,
    text: &str,
    residue_index: usize,
    ccd_text: &str,
    alt_id: Option<&str>,
    allow_stereo_loss: bool,
) -> PyResult<Bound<'py, PyDict>> {
    let structure = read_structure(text).map_err(structure_error)?;
    let component = parse_ccd_component(ccd_text)
        .map_err(|error| structure_error(MmcifStructureError::Ccd(error)))?;
    let ligand = structure
        .extract_ligand(residue_index, &component, alt_id, allow_stereo_loss)
        .map_err(structure_error)?;
    let result = PyDict::new(py);
    result.set_item(
        "mol",
        Mol {
            num_rings_cache: Default::default(),
            inner: Arc::new(ligand.molecule),
            props: Default::default(),
        },
    )?;
    result.set_item("alternate_location", ligand.alternate_location)?;
    let observations = ligand
        .observations
        .into_iter()
        .map(|observation| {
            observation.map(|row| {
                let [x, y, z] = row.coordinates;
                (row.atom_index, (x, y, z))
            })
        })
        .collect::<Vec<_>>();
    result.set_item("observations", observations)?;
    result.set_item("missing_heavy_atom_ids", ligand.missing_heavy_atom_ids)?;
    result.set_item("covalent_connection_ids", ligand.covalent_connection_ids)?;
    result.set_item("stereo_lost", ligand.stereo_lost)?;
    Ok(result)
}

#[pyfunction]
#[pyo3(signature = (text, residue_index, cutoff_angstrom, *, alt_id=None))]
pub(super) fn mmcif_residue_contacts<'py>(
    py: Python<'py>,
    text: &str,
    residue_index: usize,
    cutoff_angstrom: f64,
    alt_id: Option<&str>,
) -> PyResult<Vec<Bound<'py, PyDict>>> {
    let structure = read_structure(text).map_err(structure_error)?;
    structure
        .residue_contacts(residue_index, alt_id, cutoff_angstrom)
        .map_err(structure_error)?
        .into_iter()
        .map(|contact| {
            let result = PyDict::new(py);
            result.set_item("residue_index", contact.residue_index)?;
            result.set_item("ligand_atom_index", contact.ligand_atom_index)?;
            result.set_item("neighbor_atom_index", contact.neighbor_atom_index)?;
            result.set_item("distance_angstrom", contact.distance_angstrom)?;
            Ok(result)
        })
        .collect()
}
