//! Reconstruct biological assemblies from the deposited Cartesian operations.

mod expression;

use std::collections::{BTreeMap, HashMap, HashSet};

use super::{MmcifMacromolecule, MmcifStructureError, tables};
use crate::{MmcifObservation, MmcifResidueDocument, ccd::tokens::Token};

/// An instance of a deposited label chain in a coordinate set.
#[derive(Debug, Clone, PartialEq)]
pub struct MmcifChainInstance {
    pub label_asym_id: String,
    /// Operation IDs in mmCIF expression order. Apply rightmost first.
    pub operation_ids: Vec<String>,
    pub atoms: Vec<MmcifObservation>,
}

/// Coordinates in one model, optionally expanded to a biological assembly.
#[derive(Debug)]
pub struct MmcifCoordinateSet<'a> {
    pub(super) document: &'a MmcifResidueDocument,
    pub(super) chains: Vec<MmcifChainInstance>,
    model_num: i32,
    assembly_id: Option<String>,
}

impl MmcifCoordinateSet<'_> {
    pub fn document(&self) -> &MmcifResidueDocument {
        self.document
    }

    pub fn chains(&self) -> &[MmcifChainInstance] {
        &self.chains
    }

    pub fn model_num(&self) -> i32 {
        self.model_num
    }

    pub fn assembly_id(&self) -> Option<&str> {
        self.assembly_id.as_deref()
    }
}

#[derive(Debug, Clone)]
struct Generation {
    chains: Vec<String>,
    expression: String,
}

#[derive(Debug, Clone, Default)]
pub(super) struct Definitions {
    assemblies: BTreeMap<String, Vec<Generation>>,
    operations: HashMap<String, Transform>,
}

#[derive(Debug, Clone, Copy)]
struct Transform {
    matrix: [[f64; 3]; 3],
    offset: [f64; 3],
}

impl Transform {
    const IDENTITY: Self = Self {
        matrix: [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]],
        offset: [0.0; 3],
    };

    fn apply(self, xyz: [f64; 3]) -> [f64; 3] {
        std::array::from_fn(|i| {
            self.offset[i] + (0..3).map(|j| self.matrix[i][j] * xyz[j]).sum::<f64>()
        })
    }

    fn compose(self, inner: Self) -> Self {
        Self {
            matrix: std::array::from_fn(|i| {
                std::array::from_fn(|j| {
                    (0..3).map(|k| self.matrix[i][k] * inner.matrix[k][j]).sum()
                })
            }),
            offset: self.apply(inner.offset),
        }
    }

    fn read(row: &tables::Row<'_, '_>) -> Result<Self, MmcifStructureError> {
        let number = |name: &str| {
            row.require(name)?
                .parse::<f64>()
                .ok()
                .filter(|x| x.is_finite())
                .ok_or_else(|| tables::invalid("pdbx_struct_oper_list", name))
        };
        let mut transform = Self::IDENTITY;
        for i in 1..=3 {
            transform.offset[i - 1] = number(&format!("vector[{i}]"))?;
            for j in 1..=3 {
                transform.matrix[i - 1][j - 1] = number(&format!("matrix[{i}][{j}]"))?;
            }
        }
        Ok(transform)
    }
}

pub(super) fn read(tokens: &[Token<'_>]) -> Result<Definitions, MmcifStructureError> {
    const ASSEMBLY: &str = "pdbx_struct_assembly";
    const GENERATION: &str = "pdbx_struct_assembly_gen";
    const OPERATION: &str = "pdbx_struct_oper_list";
    let tables = tables::read(tokens, &[ASSEMBLY, GENERATION, OPERATION])?;
    let mut definitions = Definitions::default();
    if let Some(table) = tables.get(ASSEMBLY) {
        for row in table.rows(ASSEMBLY) {
            let id = row.require("id")?.to_owned();
            if definitions.assemblies.insert(id, Vec::new()).is_some() {
                return Err(tables::invalid(ASSEMBLY, "duplicate id"));
            }
        }
    }
    if let Some(table) = tables.get(OPERATION) {
        for row in table.rows(OPERATION) {
            let id = row.require("id")?.to_owned();
            if definitions
                .operations
                .insert(id, Transform::read(&row)?)
                .is_some()
            {
                return Err(tables::invalid(OPERATION, "duplicate id"));
            }
        }
    }
    if let Some(table) = tables.get(GENERATION) {
        for row in table.rows(GENERATION) {
            let chains: Vec<_> = row
                .require("asym_id_list")?
                .split(',')
                .map(str::trim)
                .map(str::to_owned)
                .collect();
            if chains.iter().any(String::is_empty) {
                return Err(tables::invalid(GENERATION, "asym_id_list"));
            }
            definitions
                .assemblies
                .entry(row.require("assembly_id")?.to_owned())
                .or_default()
                .push(Generation {
                    chains,
                    expression: row.require("oper_expression")?.to_owned(),
                });
        }
    }
    Ok(definitions)
}

impl MmcifMacromolecule {
    pub fn assembly_ids(&self) -> impl Iterator<Item = &str> {
        self.assemblies.assemblies.keys().map(String::as_str)
    }

    /// Build one deposited model or its selected biological assembly.
    /// The expanded atom limit is checked before allocating transformed atoms.
    pub fn coordinate_set(
        &self,
        model_num: i32,
        assembly_id: Option<&str>,
        max_atoms: usize,
    ) -> Result<MmcifCoordinateSet<'_>, MmcifStructureError> {
        let document = self.structure().document();
        let source = self.source_chains(model_num)?;
        let chains = match assembly_id {
            Some(id) => self.expand_assembly(id, &source, max_atoms)?,
            None => {
                let count: usize = source.values().map(Vec::len).sum();
                if count > max_atoms {
                    return Err(MmcifStructureError::ExpandedAtomLimit(max_atoms));
                }
                source
                    .into_iter()
                    .map(|(label, atoms)| MmcifChainInstance {
                        label_asym_id: label.to_owned(),
                        operation_ids: Vec::new(),
                        atoms,
                    })
                    .collect()
            }
        };
        Ok(MmcifCoordinateSet {
            document,
            chains,
            model_num,
            assembly_id: assembly_id.map(str::to_owned),
        })
    }

    fn source_chains(
        &self,
        model_num: i32,
    ) -> Result<BTreeMap<&str, Vec<MmcifObservation>>, MmcifStructureError> {
        let document = self.structure().document();
        let mut chains: BTreeMap<&str, Vec<MmcifObservation>> = BTreeMap::new();
        let mut found = false;
        for (index, atom) in document.parsed.atoms.iter().enumerate() {
            if atom.model_num != model_num {
                continue;
            }
            found = true;
            let residue = &document.residues[document.atom_to_residue[index]];
            let label = residue
                .identity
                .label_asym_id
                .as_deref()
                .ok_or_else(|| tables::invalid("atom_site", "label_asym_id"))?;
            chains.entry(label).or_default().push(MmcifObservation {
                atom_index: index,
                coordinates: [atom.x, atom.y, atom.z],
            });
        }
        if !found {
            return Err(MmcifStructureError::UnknownModel(model_num));
        }
        Ok(chains)
    }

    fn expand_assembly(
        &self,
        id: &str,
        source: &BTreeMap<&str, Vec<MmcifObservation>>,
        max_atoms: usize,
    ) -> Result<Vec<MmcifChainInstance>, MmcifStructureError> {
        let Some(generations) = self
            .assemblies
            .assemblies
            .get(id)
            .filter(|rows| !rows.is_empty())
        else {
            return Err(MmcifStructureError::UnknownAssembly(id.to_owned()));
        };
        let mut result = Vec::new();
        let mut seen = HashSet::new();
        let mut remaining = max_atoms;
        for generation in generations {
            let mut chains: Vec<_> = generation.chains.iter().map(String::as_str).collect();
            chains.sort_unstable();
            chains.dedup();
            self.validate_assembly_chains(&chains, source)?;
            let atom_count: usize = chains
                .iter()
                .filter_map(|label| source.get(label))
                .map(Vec::len)
                .sum();
            if atom_count == 0 {
                continue;
            }
            let paths = expression::paths(
                &generation.expression,
                &self.assemblies.operations,
                atom_count,
                max_atoms,
            )?;
            for path in paths.iter() {
                let transform = path.iter().fold(Transform::IDENTITY, |outer, id| {
                    outer.compose(self.assemblies.operations[*id])
                });
                for &chain in &chains {
                    let Some(atoms) = source.get(chain) else {
                        continue;
                    };
                    if seen.insert((chain, path.clone())) {
                        remaining = remaining
                            .checked_sub(atoms.len())
                            .ok_or(MmcifStructureError::ExpandedAtomLimit(max_atoms))?;
                        result.push(transformed_chain(chain, &path, transform, atoms)?);
                    }
                }
            }
        }
        Ok(result)
    }

    fn validate_assembly_chains(
        &self,
        chains: &[&str],
        source: &BTreeMap<&str, Vec<MmcifObservation>>,
    ) -> Result<(), MmcifStructureError> {
        for &label in chains {
            if !source.contains_key(label)
                && !self.registration.chains.contains_key(label)
                && !self
                    .structure
                    .document()
                    .residues
                    .iter()
                    .any(|residue| residue.identity.label_asym_id.as_deref() == Some(label))
            {
                return Err(tables::invalid(
                    "pdbx_struct_assembly_gen",
                    &format!("chain {label}"),
                ));
            }
        }
        Ok(())
    }
}

fn transformed_chain(
    label: &str,
    path: &[&str],
    transform: Transform,
    source: &[MmcifObservation],
) -> Result<MmcifChainInstance, MmcifStructureError> {
    let atoms = source
        .iter()
        .map(|atom| {
            let coordinates = transform.apply(atom.coordinates);
            if coordinates.iter().all(|x| x.is_finite()) {
                Ok(MmcifObservation {
                    coordinates,
                    ..*atom
                })
            } else {
                Err(tables::invalid(
                    "pdbx_struct_oper_list",
                    "transformed coordinates",
                ))
            }
        })
        .collect::<Result<_, _>>()?;
    Ok(MmcifChainInstance {
        label_asym_id: label.to_owned(),
        operation_ids: path.iter().map(|id| (*id).to_owned()).collect(),
        atoms,
    })
}
