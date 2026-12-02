use super::mmcif_structure::structure_error;
use super::*;

use chematic_mol::{
    MmcifAlignedResidue, MmcifAlignmentObservation, MmcifAlignmentOptions, MmcifChainSelection,
    MmcifParseLimits, parse_mmcif_macromolecule,
};

fn xyz([x, y, z]: [f64; 3]) -> (f64, f64, f64) {
    (x, y, z)
}

#[pyfunction]
#[pyo3(signature = (text, *, model_num=1, assembly_id=None, max_atoms=None))]
pub(super) fn mmcif_chain_instances<'py>(
    py: Python<'py>,
    text: &str,
    model_num: i32,
    assembly_id: Option<&str>,
    max_atoms: Option<usize>,
) -> PyResult<Bound<'py, PyDict>> {
    let parsed = parse_mmcif_macromolecule(text).map_err(structure_error)?;
    let max_atoms = max_atoms.unwrap_or_else(|| MmcifParseLimits::default().max_atoms);
    let coordinates = parsed
        .coordinate_set(model_num, assembly_id, max_atoms)
        .map_err(structure_error)?;
    let result = PyDict::new(py);
    result.set_item("model_num", coordinates.model_num())?;
    result.set_item("assembly_id", coordinates.assembly_id())?;
    let chains = coordinates
        .chains()
        .iter()
        .map(|chain| {
            let d = PyDict::new(py);
            d.set_item("label_asym_id", &chain.label_asym_id)?;
            d.set_item("operation_ids", &chain.operation_ids)?;
            d.set_item(
                "atoms",
                chain
                    .atoms
                    .iter()
                    .map(|a| (a.atom_index, xyz(a.coordinates)))
                    .collect::<Vec<_>>(),
            )?;
            Ok(d)
        })
        .collect::<PyResult<Vec<_>>>()?;
    result.set_item("chains", chains)?;
    Ok(result)
}

#[pyfunction]
#[pyo3(signature = (text, left_chain, right_chain, cutoff_angstrom, *, model_num=1, assembly_id=None))]
pub(super) fn mmcif_chain_contacts<'py>(
    py: Python<'py>,
    text: &str,
    left_chain: usize,
    right_chain: usize,
    cutoff_angstrom: f64,
    model_num: i32,
    assembly_id: Option<&str>,
) -> PyResult<Vec<Bound<'py, PyDict>>> {
    let parsed = parse_mmcif_macromolecule(text).map_err(structure_error)?;
    let coordinates = parsed
        .coordinate_set(
            model_num,
            assembly_id,
            MmcifParseLimits::default().max_atoms,
        )
        .map_err(structure_error)?;
    coordinates
        .chain_contacts(left_chain, right_chain, cutoff_angstrom)
        .map_err(structure_error)?
        .into_iter()
        .map(|contact| {
            let d = PyDict::new(py);
            d.set_item("left_residue_index", contact.left_residue_index)?;
            d.set_item("right_residue_index", contact.right_residue_index)?;
            d.set_item("left_atom_index", contact.left_atom_index)?;
            d.set_item("right_atom_index", contact.right_atom_index)?;
            d.set_item("left_label_seq_id", contact.left_label_seq_id)?;
            d.set_item("right_label_seq_id", contact.right_label_seq_id)?;
            d.set_item("distance_angstrom", contact.distance_angstrom)?;
            Ok(d)
        })
        .collect()
}

#[pyfunction]
#[pyo3(signature = (reference_text, reference, mobile_text, mobile, *, correspondence=None, atom_names=None))]
pub(super) fn align_mmcif_chains<'py>(
    py: Python<'py>,
    reference_text: &str,
    reference: (&str, i32, Option<&str>),
    mobile_text: &str,
    mobile: (&str, i32, Option<&str>),
    correspondence: Option<Vec<(i64, i64)>>,
    atom_names: Option<Vec<String>>,
) -> PyResult<Bound<'py, PyDict>> {
    let first = parse_mmcif_macromolecule(reference_text).map_err(structure_error)?;
    let second = if reference_text == mobile_text {
        None
    } else {
        Some(parse_mmcif_macromolecule(mobile_text).map_err(structure_error)?)
    };
    let selection = |(label_asym_id, model_num, alt_id)| MmcifChainSelection {
        label_asym_id,
        model_num,
        alt_id,
    };
    let atom_names = atom_names
        .as_ref()
        .map(|names| names.iter().map(String::as_str).collect::<Vec<_>>());
    let alignment = first
        .align_chain(
            selection(reference),
            second.as_ref().unwrap_or(&first),
            selection(mobile),
            MmcifAlignmentOptions {
                correspondence: correspondence.as_deref(),
                atom_names: atom_names
                    .as_deref()
                    .unwrap_or(MmcifAlignmentOptions::default().atom_names),
            },
        )
        .map_err(structure_error)?;
    let result = PyDict::new(py);
    result.set_item("rmsd_angstrom", alignment.transform.rmsd)?;
    result.set_item("rotation", alignment.transform.rotation.map(xyz))?;
    result.set_item("translation", xyz(alignment.transform.translation))?;
    let residues = alignment
        .residues
        .iter()
        .map(|residue| aligned_residue_dict(py, residue))
        .collect::<PyResult<Vec<_>>>()?;
    result.set_item("residues", residues)?;
    Ok(result)
}

fn observation(value: MmcifAlignmentObservation) -> (&'static str, Option<usize>) {
    match value {
        MmcifAlignmentObservation::Observed(index) => ("observed", Some(index)),
        MmcifAlignmentObservation::Missing => ("missing", None),
        MmcifAlignmentObservation::Ambiguous => ("ambiguous", None),
    }
}

fn aligned_residue_dict<'py>(
    py: Python<'py>,
    residue: &MmcifAlignedResidue,
) -> PyResult<Bound<'py, PyDict>> {
    let d = PyDict::new(py);
    d.set_item("reference_label_seq_id", residue.reference_label_seq_id)?;
    d.set_item("mobile_label_seq_id", residue.mobile_label_seq_id)?;
    d.set_item("rmsd_angstrom", residue.rmsd_angstrom)?;
    let atom_pairs = residue
        .atom_pairs
        .iter()
        .map(|pair| {
            let row = PyDict::new(py);
            row.set_item("atom_name", &pair.atom_name)?;
            row.set_item("reference_atom_index", pair.reference_atom_index)?;
            row.set_item("mobile_atom_index", pair.mobile_atom_index)?;
            row.set_item("distance_angstrom", pair.distance_angstrom)?;
            Ok(row)
        })
        .collect::<PyResult<Vec<_>>>()?;
    let omissions = residue
        .omissions
        .iter()
        .map(|omission| {
            let row = PyDict::new(py);
            row.set_item("atom_name", &omission.atom_name)?;
            row.set_item("reference", observation(omission.reference))?;
            row.set_item("mobile", observation(omission.mobile))?;
            Ok(row)
        })
        .collect::<PyResult<Vec<_>>>()?;
    d.set_item("atom_pairs", atom_pairs)?;
    d.set_item("omissions", omissions)?;
    Ok(d)
}
