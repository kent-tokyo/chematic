//! JSON documents for selections and environments: atoms, residues,
//! contacts and annotations with every identifier spelled out.

use std::collections::{BTreeMap, HashSet};

use serde_json::{Value, json};

use super::{
    MmcifEnvironment, MmcifEnvironmentAtom, MmcifEnvironmentConnection, MmcifEnvironmentInstance,
    MmcifEnvironmentResidue, MmcifMacromolecule, MmcifSelection, MmcifStructureError,
};

/// Schema identifier written into every document.
pub const MMCIF_ENVIRONMENT_JSON_SCHEMA: &str = "chematic.mmcif-environment/1";

impl MmcifMacromolecule {
    /// The selected rows as an environment without neighbors: every atom
    /// and residue is a query member, chain copies are the deposited label
    /// chains, and connections touching the rows are reported with the
    /// endpoints that are present.
    pub fn selection_environment(
        &self,
        selection: &MmcifSelection,
    ) -> Result<MmcifEnvironment, MmcifStructureError> {
        self.check_selection(selection)?;
        let document = self.structure.document();
        let Some(&first) = selection.atom_indices().first() else {
            return Err(MmcifStructureError::EmptySelection);
        };
        let mut instances: Vec<MmcifEnvironmentInstance> = Vec::new();
        let mut atoms = Vec::new();
        let mut residues: BTreeMap<(usize, usize), ()> = BTreeMap::new();
        for &row in selection.atom_indices() {
            let residue = document.atom_to_residue[row];
            let chain = document.residues[residue]
                .identity
                .label_asym_id
                .clone()
                .unwrap_or_default();
            let instance = match instances.iter().position(|i| i.label_asym_id == chain) {
                Some(index) => index,
                None => {
                    instances.push(MmcifEnvironmentInstance {
                        label_asym_id: chain,
                        operation_ids: Vec::new(),
                    });
                    instances.len() - 1
                }
            };
            residues.insert((instance, residue), ());
            atoms.push(MmcifEnvironmentAtom {
                instance,
                atom_index: row,
                coordinates: super::selection::xyz(&document.parsed.atoms[row]),
                in_query: true,
                distance_angstrom: 0.0,
            });
        }
        atoms.sort_by_key(|atom| (atom.instance, atom.atom_index));
        let residues = residues
            .into_keys()
            .map(|(instance, residue)| MmcifEnvironmentResidue {
                instance,
                residue_index: residue,
                kind: self.classify(&document.residues[residue]).0,
                in_query: true,
                nearest: None,
                secondary_structure: self.secondary_structure_indices(residue),
            })
            .collect();
        let connections = self.selection_connections(selection)?;
        Ok(MmcifEnvironment {
            model_num: document.parsed.atoms[first].model_num,
            assembly_id: None,
            operation_ids: Vec::new(),
            instances,
            atoms,
            residues,
            connections,
        })
    }

    fn selection_connections(
        &self,
        selection: &MmcifSelection,
    ) -> Result<Vec<MmcifEnvironmentConnection>, MmcifStructureError> {
        let atoms = &self.structure.document().parsed.atoms;
        let mut models: Vec<i32> = selection
            .atom_indices()
            .iter()
            .map(|&row| atoms[row].model_num)
            .collect();
        models.sort_unstable();
        models.dedup();
        let rows: HashSet<usize> = selection.atom_indices().iter().copied().collect();
        let mut result = Vec::new();
        for model in models {
            for connection in self.deposited_connections(model, None)? {
                let inside = |endpoint: &crate::MmcifConnectionEndpoint| {
                    endpoint.atom_indices.iter().any(|row| rows.contains(row))
                };
                if !connection.endpoints.iter().any(inside) {
                    continue;
                }
                let present = connection
                    .endpoints
                    .iter()
                    .map(|e| inside(e) && e.partner.requires_symmetry() != Some(true))
                    .collect();
                result.push(MmcifEnvironmentConnection {
                    connection,
                    operation_ids: Vec::new(),
                    present,
                });
            }
        }
        Ok(result)
    }

    pub(super) fn secondary_structure_indices(&self, residue: usize) -> Vec<usize> {
        let identity = &self.structure.document().residues[residue].identity;
        let (Some(chain), Some(position)) =
            (identity.label_asym_id.as_deref(), identity.label_seq_id)
        else {
            return Vec::new();
        };
        self.secondary_structure()
            .iter()
            .enumerate()
            .filter(|(_, range)| range.contains(chain, position))
            .map(|(index, _)| index)
            .collect()
    }

    /// JSON for an environment (schema [`MMCIF_ENVIRONMENT_JSON_SCHEMA`]).
    pub fn environment_json(
        &self,
        environment: &MmcifEnvironment,
    ) -> Result<String, MmcifStructureError> {
        let document = self.structure.document();
        if let Some(atom) = environment
            .atoms
            .iter()
            .find(|atom| atom.atom_index >= document.parsed.atoms.len())
        {
            return Err(MmcifStructureError::AtomIndex(atom.atom_index));
        }
        if let Some(residue) = environment
            .residues
            .iter()
            .find(|residue| residue.residue_index >= document.residues.len())
        {
            return Err(MmcifStructureError::ResidueIndex(residue.residue_index));
        }
        let residue_slots: BTreeMap<(usize, usize), usize> = environment
            .residues
            .iter()
            .enumerate()
            .map(|(slot, residue)| ((residue.instance, residue.residue_index), slot))
            .collect();
        let value = json!({
            "schema": MMCIF_ENVIRONMENT_JSON_SCHEMA,
            "model_num": environment.model_num,
            "assembly_id": environment.assembly_id,
            "operation_ids": environment.operation_ids,
            "instances": environment.instances.iter().map(|instance| json!({
                "label_asym_id": instance.label_asym_id,
                "operation_ids": instance.operation_ids,
            })).collect::<Vec<_>>(),
            "residues": environment.residues.iter().map(|r| self.residue_json(r)).collect::<Vec<_>>(),
            "atoms": environment.atoms.iter().map(|atom| {
                let residue = residue_slots
                    .get(&(atom.instance, document.atom_to_residue[atom.atom_index]))
                    .copied();
                self.atom_json(atom, residue)
            }).collect::<Vec<_>>(),
            "connections": environment.connections.iter().map(connection_json).collect::<Vec<_>>(),
        });
        serde_json::to_string(&value)
            .map_err(|error| MmcifStructureError::Output(error.to_string()))
    }

    /// JSON for a selection, via [`Self::selection_environment`].
    pub fn selection_json(
        &self,
        selection: &MmcifSelection,
    ) -> Result<String, MmcifStructureError> {
        self.environment_json(&self.selection_environment(selection)?)
    }

    fn residue_json(&self, residue: &MmcifEnvironmentResidue) -> Value {
        let id = &self.structure.document().residues[residue.residue_index].identity;
        let (_, polymer) =
            self.classify(&self.structure.document().residues[residue.residue_index]);
        let ranges = self.secondary_structure();
        json!({
            "instance": residue.instance,
            "residue_index": residue.residue_index,
            "model_num": id.model_num,
            "label_asym_id": id.label_asym_id,
            "auth_asym_id": id.auth_asym_id,
            "entity_id": id.entity_id,
            "label_seq_id": id.label_seq_id,
            "auth_seq_id": id.auth_seq_id,
            "insertion_code": id.insertion_code,
            "label_comp_id": id.label_comp_id,
            "auth_comp_id": id.auth_comp_id,
            "kind": residue.kind.as_str(),
            "polymer_type": polymer.map(super::MmcifPolymerKind::as_str),
            "in_query": residue.in_query,
            "nearest": residue.nearest.map(|(query, neighbor, distance)| json!({
                "query_atom_index": query,
                "neighbor_atom_index": neighbor,
                "distance_angstrom": distance,
            })),
            "secondary_structure": residue.secondary_structure.iter().map(|&index| json!({
                "id": ranges[index].id,
                "kind": ranges[index].kind.as_str(),
            })).collect::<Vec<_>>(),
        })
    }

    fn atom_json(&self, atom: &MmcifEnvironmentAtom, residue: Option<usize>) -> Value {
        let document = self.structure.document();
        let record = &document.parsed.atoms[atom.atom_index];
        let ids = &document.atom_ids[atom.atom_index];
        let [x, y, z] = atom.coordinates;
        json!({
            "instance": atom.instance,
            "atom_index": atom.atom_index,
            "residue": residue,
            "serial": record.serial,
            "label_atom_id": ids.label_atom_id,
            "auth_atom_id": ids.auth_atom_id,
            "alt_id": ids.alt_id,
            "element": record.element.symbol(),
            "x": x,
            "y": y,
            "z": z,
            "occupancy": record.occupancy,
            "b_iso": record.b_iso,
            "formal_charge": record.formal_charge,
            "in_query": atom.in_query,
            "distance_angstrom": atom.distance_angstrom,
        })
    }
}

fn connection_json(item: &MmcifEnvironmentConnection) -> Value {
    json!({
        "id": item.connection.id,
        "kind": item.connection.kind,
        "operation_ids": item.operation_ids,
        "endpoint_atom_indices": item.connection.endpoints.iter()
            .map(|endpoint| endpoint.atom_indices.clone())
            .collect::<Vec<_>>(),
        "symmetry": item.connection.endpoints.iter()
            .map(|endpoint| endpoint.partner.symmetry.clone())
            .collect::<Vec<_>>(),
        "present": item.present,
        "complete": item.is_complete(),
    })
}
