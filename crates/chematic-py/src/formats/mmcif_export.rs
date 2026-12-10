//! Write selections and environments as mmCIF or checked PDB records.
use super::mmcif_selection::{PyMmcifSelection, PyMmcifStructure};
use super::mmcif_structure::structure_error;
use super::*;

use chematic_mol::{
    MmcifEnvironment, MmcifEnvironmentAtom, MmcifEnvironmentInstance, MmcifExport, MmcifExportLoss,
    PdbNamespace,
};
use pyo3::types::PyList;

fn loss_dict<'py>(py: Python<'py>, loss: &MmcifExportLoss) -> PyResult<Bound<'py, PyDict>> {
    let d = PyDict::new(py);
    d.set_item("code", loss.code())?;
    match loss {
        MmcifExportLoss::CutConnection {
            id,
            kind,
            operation_ids,
        } => {
            d.set_item("id", id)?;
            d.set_item("kind", kind)?;
            d.set_item("operation_ids", operation_ids)?;
        }
        MmcifExportLoss::UnwrittenConnection { id } => d.set_item("id", id)?,
        MmcifExportLoss::PartialResidue {
            residue_index,
            operation_ids,
        } => {
            d.set_item("residue_index", residue_index)?;
            d.set_item("operation_ids", operation_ids)?;
        }
        MmcifExportLoss::RenamedChain {
            label_asym_id,
            operation_ids,
            new_label_asym_id,
            new_auth_asym_id,
        } => {
            d.set_item("label_asym_id", label_asym_id)?;
            d.set_item("operation_ids", operation_ids)?;
            d.set_item("new_label_asym_id", new_label_asym_id)?;
            d.set_item("new_auth_asym_id", new_auth_asym_id)?;
        }
        MmcifExportLoss::TransformedCoordinates { operation_ids } => {
            d.set_item("operation_ids", operation_ids)?;
        }
        MmcifExportLoss::UnhandledAtomSiteColumns(columns) => d.set_item("columns", columns)?,
        _ => {}
    }
    Ok(d)
}

/// Rebuild the atoms and chain copies of an environment dict returned by
/// ``MmcifStructure.environments``; only those keys are used.
fn environment_from_dict(value: &Bound<'_, PyDict>) -> PyResult<MmcifEnvironment> {
    let item = |key: &str| {
        value
            .get_item(key)?
            .ok_or_else(|| PyValueError::new_err(format!("environment lacks {key:?}")))
    };
    let mut instances = Vec::new();
    for instance in item("instances")?.cast::<PyList>()?.iter() {
        instances.push(MmcifEnvironmentInstance {
            label_asym_id: instance.get_item("label_asym_id")?.extract()?,
            operation_ids: instance.get_item("operation_ids")?.extract()?,
        });
    }
    let atoms = environment_atoms(&item("atoms")?, instances.len())?;
    Ok(MmcifEnvironment {
        model_num: item("model_num")?.extract()?,
        assembly_id: item("assembly_id")?.extract()?,
        operation_ids: item("operation_ids")?.extract()?,
        instances,
        atoms,
        residues: Vec::new(),
        connections: Vec::new(),
    })
}

fn environment_atoms(
    atoms: &Bound<'_, PyAny>,
    instances: usize,
) -> PyResult<Vec<MmcifEnvironmentAtom>> {
    let mut result = Vec::new();
    for atom in atoms.cast::<PyList>()?.iter() {
        let instance: usize = atom.get_item("instance")?.extract()?;
        if instance >= instances {
            return Err(PyValueError::new_err(
                "environment atom names a missing instance",
            ));
        }
        let (x, y, z): (f64, f64, f64) = atom.get_item("coordinates")?.extract()?;
        result.push(MmcifEnvironmentAtom {
            instance,
            atom_index: atom.get_item("atom_index")?.extract()?,
            coordinates: [x, y, z],
            in_query: atom.get_item("in_query")?.extract()?,
            distance_angstrom: atom.get_item("distance_angstrom")?.extract()?,
        });
    }
    Ok(result)
}

impl PyMmcifStructure {
    fn export(&self, target: &Bound<'_, PyAny>) -> PyResult<MmcifExport> {
        if let Ok(selection) = target.cast::<PyMmcifSelection>() {
            let selection = self.own(selection.get())?;
            return self
                .inner
                .export_selection(selection)
                .map_err(structure_error);
        }
        let dict = target.cast::<PyDict>().map_err(|_| {
            PyValueError::new_err("expected an MmcifSelection or an environment dict")
        })?;
        let environment = environment_from_dict(dict)?;
        self.inner
            .export_environment(&environment)
            .map_err(structure_error)
    }
}

fn base_report<'py>(py: Python<'py>, export: &MmcifExport) -> PyResult<Bound<'py, PyDict>> {
    let d = PyDict::new(py);
    let losses = export
        .losses
        .iter()
        .map(|loss| loss_dict(py, loss))
        .collect::<PyResult<Vec<_>>>()?;
    d.set_item("losses", losses)?;
    d.set_item("source_atom_indices", &export.source_atom_indices)?;
    d.set_item("operation_ids", &export.operation_ids)?;
    let connections = export
        .connections
        .iter()
        .map(|c| (c.id.clone(), c.kind.clone(), c.atom_indices.to_vec()))
        .collect::<Vec<_>>();
    d.set_item("connections", connections)?;
    Ok(d)
}

#[pymethods]
impl PyMmcifStructure {
    /// Write a selection or an environment dict as mmCIF with complete label
    /// and author identifiers. ``losses`` lists what the file does not carry
    /// (cut connections, partial residues, renamed assembly copies, ...).
    #[pyo3(signature = (target, *, data_block="chematic"))]
    fn to_mmcif<'py>(
        &self,
        py: Python<'py>,
        target: &Bound<'py, PyAny>,
        data_block: &str,
    ) -> PyResult<Bound<'py, PyDict>> {
        let export = self.export(target)?;
        let d = base_report(py, &export)?;
        d.set_item("text", export.to_mmcif(data_block))?;
        Ok(d)
    }

    /// Write a selection or an environment dict as fixed-width PDB records
    /// (model 1 only). Identifiers PDB cannot hold raise ``ValueError``; PDB
    /// always drops namespace detail, so ``allow_metadata_loss`` must be true.
    #[pyo3(signature = (target, *, namespace="auth", allow_metadata_loss=false))]
    fn to_pdb<'py>(
        &self,
        py: Python<'py>,
        target: &Bound<'py, PyAny>,
        namespace: &str,
        allow_metadata_loss: bool,
    ) -> PyResult<Bound<'py, PyDict>> {
        let namespace = match namespace {
            "auth" => PdbNamespace::Author,
            "label" => PdbNamespace::Label,
            _ => return Err(PyValueError::new_err("namespace must be 'auth' or 'label'")),
        };
        let export = self.export(target)?;
        let report = export
            .to_pdb(namespace, allow_metadata_loss)
            .map_err(|e| PyValueError::new_err(e.to_string()))?;
        let d = base_report(py, &export)?;
        d.set_item("pdb", report.pdb)?;
        d.set_item("pdb_losses", report.losses)?;
        d.set_item(
            "max_coordinate_rounding_error",
            report.max_coordinate_rounding_error,
        )?;
        Ok(d)
    }
}

#[pymethods]
impl PyMmcifStructure {
    /// Write one observed CCD ligand residue as an SDF record with its
    /// deposited coordinates. Unobserved hydrogens are left out; an
    /// unobserved heavy atom raises ``ValueError``.
    #[pyo3(signature = (residue_index, ccd_text, *, alt_id=None, allow_stereo_loss=false))]
    fn ligand_sdf<'py>(
        &self,
        py: Python<'py>,
        residue_index: usize,
        ccd_text: &str,
        alt_id: Option<&str>,
        allow_stereo_loss: bool,
    ) -> PyResult<Bound<'py, PyDict>> {
        let component = chematic_mol::parse_ccd_component(ccd_text)
            .map_err(|error| structure_error(chematic_mol::MmcifStructureError::Ccd(error)))?;
        let output = self
            .inner
            .structure()
            .ligand_sdf(residue_index, &component, alt_id, allow_stereo_loss)
            .map_err(structure_error)?;
        let d = PyDict::new(py);
        d.set_item("sdf", &output.sdf)?;
        d.set_item("source_atom_indices", &output.source_atom_indices)?;
        d.set_item("ccd_atom_ids", &output.ccd_atom_ids)?;
        d.set_item("omitted_hydrogen_ids", &output.omitted_hydrogen_ids)?;
        d.set_item("stereo_lost", output.stereo_lost)?;
        d.set_item("covalent_connection_ids", &output.covalent_connection_ids)?;
        d.set_item(
            "mol",
            crate::Mol {
                num_rings_cache: Default::default(),
                inner: Arc::new(output.molecule),
                props: Default::default(),
            },
        )?;
        Ok(d)
    }
}
