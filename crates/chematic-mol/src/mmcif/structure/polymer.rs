//! Registered polymer sequence positions and model-specific coordinates.

mod alignment;
mod assembly;
mod deposited_connections;
mod environment;
mod export;
mod interface;
mod json;
mod sasa;
mod secondary_structure;
mod selection;
mod sequence;
mod tables;

use std::collections::{BTreeMap, HashMap};

use super::{AuthorSequence, structure_from_tokens, structure_tokens};
use crate::{MmcifParseLimits, MmcifStructure, MmcifStructureError};
use sequence::Registration;

pub use alignment::{
    MmcifAlignedResidue, MmcifAlignmentAtomPair, MmcifAlignmentObservation, MmcifAlignmentOmission,
    MmcifAlignmentOptions, MmcifChainAlignment, MmcifChainSelection,
};
pub use assembly::{MmcifChainInstance, MmcifCoordinateSet};
pub use deposited_connections::{
    MmcifConnectionEndpoint, MmcifConnectionPartner, MmcifDepositedConnection,
};
pub use environment::{
    MmcifEnvironment, MmcifEnvironmentAtom, MmcifEnvironmentConnection, MmcifEnvironmentInstance,
    MmcifEnvironmentOptions, MmcifEnvironmentResidue,
};
pub use export::{MmcifExport, MmcifExportConnection, MmcifExportLoss};
pub use interface::MmcifChainContact;
pub use json::MMCIF_ENVIRONMENT_JSON_SCHEMA;
pub use sasa::{
    MmcifAtomSasa, MmcifResidueSasa, MmcifSasa, MmcifSasaOptions, MmcifSasaRadiusSource,
};
pub use secondary_structure::{MmcifSecondaryStructureKind, MmcifSecondaryStructureRange};
pub use selection::{
    MmcifAltLocFilter, MmcifMoleculeKind, MmcifPolymerKind, MmcifSelection, MmcifSelectionQuery,
};

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct MmcifSequenceAlias {
    /// Registered component named by this mapping row.
    pub component_id: String,
    /// The PDB residue number recorded by the sequence scheme.
    pub pdb_seq_num: Option<String>,
    /// Original author numbering from the sequence scheme.
    pub auth_seq_num: Option<String>,
    pub insertion_code: Option<String>,
    pub author_chain_id: Option<String>,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct MmcifPolymerPosition {
    pub label_seq_id: i64,
    /// More than one component can be registered at a heterogeneous position.
    pub component_ids: Vec<String>,
    pub aliases: Vec<MmcifSequenceAlias>,
    /// Indices into the source residue document for the selected model.
    pub residue_indices: Vec<usize>,
    /// Zero-based source atom_site rows for all observed variants.
    pub atom_indices: Vec<usize>,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct MmcifPolymerChain {
    pub model_num: i32,
    pub label_asym_id: String,
    pub entity_id: Option<String>,
    pub polymer_type: Option<String>,
    /// Canonical one-letter string from _entity_poly, when supplied.
    pub canonical_sequence: Option<String>,
    /// None indicates unknown registered positions.
    pub positions: Option<Vec<MmcifPolymerPosition>>,
    /// All observed polymer residue rows, including any unmapped positions.
    pub observed_residue_indices: Vec<usize>,
}

#[derive(Debug, Clone)]
pub struct MmcifMacromolecule {
    structure: MmcifStructure,
    registration: Registration,
    assemblies: assembly::Definitions,
    connections: Vec<deposited_connections::Connection>,
    secondary_structure: Vec<MmcifSecondaryStructureRange>,
}

pub fn parse_mmcif_macromolecule(input: &str) -> Result<MmcifMacromolecule, MmcifStructureError> {
    parse_mmcif_macromolecule_with_limits(input, &MmcifParseLimits::default())
}

pub fn parse_mmcif_macromolecule_with_limits(
    input: &str,
    limits: &MmcifParseLimits,
) -> Result<MmcifMacromolecule, MmcifStructureError> {
    let tokens = structure_tokens(input, limits)?;
    let structure = structure_from_tokens(&tokens, limits, AuthorSequence::Text)?;
    // The atom_site loop has already been parsed into the structure. The
    // metadata readers do not use it, and macromolecular coordinates can make
    // it much larger than all the other categories combined.
    let metadata = tables::without_atom_site_loop(&tokens);
    let registration = sequence::read(&metadata)?;
    let assemblies = assembly::read(&metadata)?;
    let connections = deposited_connections::read(&metadata)?;
    let secondary_structure = secondary_structure::read(&metadata)?;
    Ok(MmcifMacromolecule {
        structure,
        registration,
        assemblies,
        connections,
        secondary_structure,
    })
}

impl MmcifMacromolecule {
    pub fn structure(&self) -> &MmcifStructure {
        &self.structure
    }

    /// Return the registered polymer chains and their observations in one deposited model.
    pub fn polymer_chains(
        &self,
        model_num: i32,
    ) -> Result<Vec<MmcifPolymerChain>, MmcifStructureError> {
        let doc = self.structure.document();
        if !doc
            .parsed
            .atoms
            .iter()
            .any(|atom| atom.model_num == model_num)
        {
            return Err(MmcifStructureError::UnknownModel(model_num));
        }
        let mut chains: BTreeMap<&str, (Option<&str>, Vec<usize>)> = self
            .registration
            .chains
            .iter()
            .filter(|(_, entity)| self.registration.entities.contains_key(entity.as_str()))
            .map(|(chain, entity)| (chain.as_str(), (Some(entity.as_str()), Vec::new())))
            .collect();
        for (index, residue) in doc.residues.iter().enumerate() {
            let id = &residue.identity;
            if id.model_num != model_num || id.label_seq_id.is_none() {
                continue;
            }
            if let Some(label) = id.label_asym_id.as_deref() {
                let (entity, observed) = chains.entry(label).or_insert((None, Vec::new()));
                if let Some(source) = id.entity_id.as_deref() {
                    if entity.is_some_and(|expected| expected != source) {
                        return Err(tables::invalid("atom_site", "inconsistent label_entity_id"));
                    }
                    *entity = Some(source);
                }
                observed.push(index);
            }
        }
        Ok(chains
            .into_iter()
            .map(|(label, (entity, observed))| {
                self.polymer_chain(model_num, label, entity, observed)
            })
            .collect())
    }

    fn polymer_chain(
        &self,
        model_num: i32,
        label: &str,
        entity: Option<&str>,
        observed: Vec<usize>,
    ) -> MmcifPolymerChain {
        let doc = self.structure.document();
        let annotation = entity.and_then(|id| self.registration.entities.get(id));
        let mut observed_positions: HashMap<i64, Vec<usize>> = HashMap::new();
        for &index in &observed {
            if let Some(position) = doc.residues[index].identity.label_seq_id {
                observed_positions.entry(position).or_default().push(index);
            }
        }
        let positions = annotation
            .filter(|entity| !entity.positions.is_empty())
            .map(|entity| {
                entity
                    .positions
                    .iter()
                    .map(|(&label_seq_id, component_ids)| {
                        let residue_indices =
                            observed_positions.remove(&label_seq_id).unwrap_or_default();
                        let mut atom_indices: Vec<_> = residue_indices
                            .iter()
                            .flat_map(|&index| doc.residues[index].atom_indices.iter().copied())
                            .collect();
                        atom_indices.sort_unstable();
                        MmcifPolymerPosition {
                            label_seq_id,
                            component_ids: component_ids.clone(),
                            aliases: self
                                .registration
                                .aliases
                                .get(label)
                                .and_then(|aliases| aliases.get(&label_seq_id))
                                .cloned()
                                .unwrap_or_default(),
                            residue_indices,
                            atom_indices,
                        }
                    })
                    .collect()
            });
        MmcifPolymerChain {
            model_num,
            label_asym_id: label.to_owned(),
            entity_id: entity.map(str::to_owned),
            polymer_type: annotation.and_then(|entry| entry.polymer_type.clone()),
            canonical_sequence: annotation.and_then(|entry| entry.canonical_sequence.clone()),
            positions,
            observed_residue_indices: observed,
        }
    }
}
