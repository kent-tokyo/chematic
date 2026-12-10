//! Local environments of a selection, in a model or biological assembly.
use super::mmcif_selection::{PyMmcifSelection, PyMmcifStructure};
use super::mmcif_structure::structure_error;
use super::*;

use chematic_mol::{MmcifEnvironment, MmcifEnvironmentOptions, MmcifMacromolecule};

fn xyz([x, y, z]: [f64; 3]) -> (f64, f64, f64) {
    (x, y, z)
}

pub(super) fn environment_dict<'py>(
    py: Python<'py>,
    structure: &MmcifMacromolecule,
    env: &MmcifEnvironment,
) -> PyResult<Bound<'py, PyDict>> {
    let d = PyDict::new(py);
    d.set_item("model_num", env.model_num)?;
    d.set_item("assembly_id", &env.assembly_id)?;
    d.set_item("operation_ids", &env.operation_ids)?;
    let instances = env
        .instances
        .iter()
        .map(|instance| {
            let row = PyDict::new(py);
            row.set_item("label_asym_id", &instance.label_asym_id)?;
            row.set_item("operation_ids", &instance.operation_ids)?;
            Ok(row)
        })
        .collect::<PyResult<Vec<_>>>()?;
    d.set_item("instances", instances)?;
    d.set_item("atoms", atom_dicts(py, env)?)?;
    d.set_item("residues", residue_dicts(py, structure, env)?)?;
    d.set_item("connections", connection_dicts(py, env)?)?;
    Ok(d)
}

fn atom_dicts<'py>(py: Python<'py>, env: &MmcifEnvironment) -> PyResult<Vec<Bound<'py, PyDict>>> {
    env.atoms
        .iter()
        .map(|atom| {
            let row = PyDict::new(py);
            row.set_item("instance", atom.instance)?;
            row.set_item("atom_index", atom.atom_index)?;
            row.set_item("coordinates", xyz(atom.coordinates))?;
            row.set_item("in_query", atom.in_query)?;
            row.set_item("distance_angstrom", atom.distance_angstrom)?;
            Ok(row)
        })
        .collect()
}

fn residue_dicts<'py>(
    py: Python<'py>,
    structure: &MmcifMacromolecule,
    env: &MmcifEnvironment,
) -> PyResult<Vec<Bound<'py, PyDict>>> {
    let ranges = structure.secondary_structure();
    env.residues
        .iter()
        .map(|residue| {
            let row = PyDict::new(py);
            row.set_item("instance", residue.instance)?;
            row.set_item("residue_index", residue.residue_index)?;
            row.set_item("kind", residue.kind.as_str())?;
            row.set_item("in_query", residue.in_query)?;
            let nearest = residue
                .nearest
                .map(|(query, neighbor, distance)| {
                    let n = PyDict::new(py);
                    n.set_item("ligand_atom_index", query)?;
                    n.set_item("neighbor_atom_index", neighbor)?;
                    n.set_item("distance_angstrom", distance)?;
                    Ok::<_, PyErr>(n)
                })
                .transpose()?;
            row.set_item("nearest", nearest)?;
            let secondary = residue
                .secondary_structure
                .iter()
                .map(|&index| (ranges[index].id.clone(), ranges[index].kind.as_str()))
                .collect::<Vec<_>>();
            row.set_item("secondary_structure", secondary)?;
            Ok(row)
        })
        .collect()
}

fn connection_dicts<'py>(
    py: Python<'py>,
    env: &MmcifEnvironment,
) -> PyResult<Vec<Bound<'py, PyDict>>> {
    env.connections
        .iter()
        .map(|item| {
            let row = PyDict::new(py);
            row.set_item("id", &item.connection.id)?;
            row.set_item("kind", &item.connection.kind)?;
            row.set_item("operation_ids", &item.operation_ids)?;
            row.set_item(
                "endpoint_atom_indices",
                item.connection
                    .endpoints
                    .iter()
                    .map(|endpoint| endpoint.atom_indices.clone())
                    .collect::<Vec<_>>(),
            )?;
            row.set_item("present", &item.present)?;
            row.set_item("complete", item.is_complete())?;
            Ok(row)
        })
        .collect()
}

impl PyMmcifStructure {
    fn environment_options(
        &self,
        cutoff: f64,
        model: i32,
        assembly_id: Option<String>,
        [water, metals, whole]: [bool; 3],
        among: Option<&PyMmcifSelection>,
        max_atoms: Option<usize>,
    ) -> PyResult<MmcifEnvironmentOptions> {
        let mut options = MmcifEnvironmentOptions::new(cutoff)
            .model(model)
            .water(water)
            .metals(metals)
            .whole_residues(whole);
        if let Some(id) = assembly_id {
            options = options.assembly(id);
        }
        if let Some(limit) = max_atoms {
            options = options.max_atoms(limit);
        }
        if let Some(other) = among {
            options = options.neighbors(self.own(other)?.clone());
        }
        Ok(options)
    }
}

#[pymethods]
impl PyMmcifStructure {
    /// The selection and the residues around it, one result per copy of
    /// the selection (each assembly operation gives its own copy). Atom and
    /// residue indices are source rows; ``instance`` indexes ``instances``.
    #[pyo3(signature = (selection, cutoff=4.0, *, model=1, assembly_id=None,
        include_water=true, include_metals=true, whole_residues=true, among=None,
        max_atoms=None))]
    #[allow(clippy::too_many_arguments)]
    fn environments<'py>(
        &self,
        py: Python<'py>,
        selection: &PyMmcifSelection,
        cutoff: f64,
        model: i32,
        assembly_id: Option<String>,
        include_water: bool,
        include_metals: bool,
        whole_residues: bool,
        among: Option<PyRef<'_, PyMmcifSelection>>,
        max_atoms: Option<usize>,
    ) -> PyResult<Vec<Bound<'py, PyDict>>> {
        let query = self.own(selection)?;
        let options = self.environment_options(
            cutoff,
            model,
            assembly_id,
            [include_water, include_metals, whole_residues],
            among.as_deref(),
            max_atoms,
        )?;
        let structure = &self.inner;
        let envs = py
            .detach(|| structure.environments(query, &options))
            .map_err(structure_error)?;
        envs.iter()
            .map(|env| environment_dict(py, structure, env))
            .collect()
    }

    /// :meth:`environments` as one JSON array; each element follows the
    /// ``chematic.mmcif-environment/1`` schema with identifiers spelled out.
    #[pyo3(signature = (selection, cutoff=4.0, *, model=1, assembly_id=None,
        include_water=true, include_metals=true, whole_residues=true, among=None,
        max_atoms=None))]
    #[allow(clippy::too_many_arguments)]
    fn environments_json(
        &self,
        py: Python<'_>,
        selection: &PyMmcifSelection,
        cutoff: f64,
        model: i32,
        assembly_id: Option<String>,
        include_water: bool,
        include_metals: bool,
        whole_residues: bool,
        among: Option<PyRef<'_, PyMmcifSelection>>,
        max_atoms: Option<usize>,
    ) -> PyResult<String> {
        let query = self.own(selection)?;
        let options = self.environment_options(
            cutoff,
            model,
            assembly_id,
            [include_water, include_metals, whole_residues],
            among.as_deref(),
            max_atoms,
        )?;
        let structure = &self.inner;
        py.detach(|| {
            let documents = structure
                .environments(query, &options)?
                .iter()
                .map(|env| structure.environment_json(env))
                .collect::<Result<Vec<_>, _>>()?;
            Ok(format!("[{}]", documents.join(",")))
        })
        .map_err(structure_error)
    }

    /// The selected atoms and residues as JSON (``chematic.mmcif-environment/1``
    /// with every row a query member).
    fn to_json(&self, selection: &PyMmcifSelection) -> PyResult<String> {
        let query = self.own(selection)?;
        self.inner.selection_json(query).map_err(structure_error)
    }

    /// Registered biological assembly IDs.
    fn assembly_ids(&self) -> Vec<String> {
        self.inner.assembly_ids().map(str::to_owned).collect()
    }
}
