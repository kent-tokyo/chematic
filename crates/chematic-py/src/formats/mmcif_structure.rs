use super::*;

use chematic_mol::{
    MmcifStructureError, parse_ccd_component, parse_mmcif_structure as read_structure,
};

pub(super) fn structure_error(error: MmcifStructureError) -> PyErr {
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
    let contacts = structure
        .residue_contacts(residue_index, alt_id, cutoff_angstrom)
        .map_err(structure_error)?;
    contact_dicts(py, contacts)
}

pub(super) fn contact_dicts(
    py: Python<'_>,
    contacts: Vec<chematic_mol::MmcifResidueContact>,
) -> PyResult<Vec<Bound<'_, PyDict>>> {
    contacts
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

#[pyfunction]
#[pyo3(signature = (text, *, model_num=1))]
pub(super) fn parse_mmcif_polymers<'py>(
    py: Python<'py>,
    text: &str,
    model_num: i32,
) -> PyResult<Bound<'py, PyDict>> {
    let macromolecule = chematic_mol::parse_mmcif_macromolecule(text).map_err(structure_error)?;
    let chains = macromolecule
        .polymer_chains(model_num)
        .map_err(structure_error)?;
    let result = PyDict::new(py);
    result.set_item(
        "source",
        mmcif_residues::mmcif_residues_to_pydict(py, macromolecule.structure().document())?,
    )?;
    let chains = chains
        .iter()
        .map(|chain| polymer_chain_dict(py, chain))
        .collect::<PyResult<Vec<_>>>()?;
    result.set_item("chains", chains)?;
    result.set_item(
        "assembly_ids",
        macromolecule.assembly_ids().collect::<Vec<_>>(),
    )?;
    Ok(result)
}

fn polymer_chain_dict<'py>(
    py: Python<'py>,
    chain: &chematic_mol::MmcifPolymerChain,
) -> PyResult<Bound<'py, PyDict>> {
    let result = PyDict::new(py);
    result.set_item("model_num", chain.model_num)?;
    result.set_item("label_asym_id", &chain.label_asym_id)?;
    result.set_item("entity_id", &chain.entity_id)?;
    result.set_item("polymer_type", &chain.polymer_type)?;
    result.set_item("canonical_sequence", &chain.canonical_sequence)?;
    result.set_item("observed_residue_indices", &chain.observed_residue_indices)?;
    let positions = chain
        .positions
        .as_ref()
        .map(|positions| {
            positions
                .iter()
                .map(|position| polymer_position_dict(py, position))
                .collect::<PyResult<Vec<_>>>()
        })
        .transpose()?;
    result.set_item("positions", positions)?;
    Ok(result)
}

fn polymer_position_dict<'py>(
    py: Python<'py>,
    position: &chematic_mol::MmcifPolymerPosition,
) -> PyResult<Bound<'py, PyDict>> {
    let result = PyDict::new(py);
    result.set_item("label_seq_id", position.label_seq_id)?;
    result.set_item("component_ids", &position.component_ids)?;
    result.set_item("residue_indices", &position.residue_indices)?;
    result.set_item("atom_indices", &position.atom_indices)?;
    let aliases = position
        .aliases
        .iter()
        .map(|alias| {
            let row = PyDict::new(py);
            row.set_item("component_id", &alias.component_id)?;
            row.set_item("pdb_seq_num", &alias.pdb_seq_num)?;
            row.set_item("auth_seq_num", &alias.auth_seq_num)?;
            row.set_item("insertion_code", &alias.insertion_code)?;
            row.set_item("author_chain_id", &alias.author_chain_id)?;
            Ok(row)
        })
        .collect::<PyResult<Vec<_>>>()?;
    result.set_item("aliases", aliases)?;
    Ok(result)
}
