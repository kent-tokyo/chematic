//! Assemble environment atoms, residues and deposited annotations.

use std::collections::{BTreeMap, BTreeSet, HashMap, HashSet};

use super::{
    MmcifEnvironment, MmcifEnvironmentAtom, MmcifEnvironmentConnection, MmcifEnvironmentInstance,
    MmcifEnvironmentOptions, MmcifEnvironmentResidue, Query, nearest_distance,
};
use crate::{MmcifChainInstance, MmcifDepositedConnection, MmcifMacromolecule};

type Hits = BTreeMap<(usize, usize), (f64, usize, usize)>;

pub(super) fn build(
    structure: &MmcifMacromolecule,
    chains: &[MmcifChainInstance],
    query: &Query<'_>,
    options: &MmcifEnvironmentOptions,
    hits: &Hits,
    close: &HashSet<(usize, usize)>,
    connections: &[MmcifDepositedConnection],
) -> MmcifEnvironment {
    let map = &structure.structure.document().atom_to_residue;
    let query_rows: HashSet<_> = query.rows.iter().copied().collect();
    let mut residues: BTreeSet<(usize, usize)> = hits.keys().copied().collect();
    let mut chosen: BTreeMap<usize, Vec<(usize, bool)>> = BTreeMap::new();
    for &instance in &query.instances {
        for atom in &chains[instance].atoms {
            if query_rows.contains(&atom.atom_index) {
                residues.insert((instance, map[atom.atom_index]));
                chosen
                    .entry(instance)
                    .or_default()
                    .push((atom.atom_index, true));
            }
        }
    }
    for (instance, chain) in chains.iter().enumerate() {
        for atom in &chain.atoms {
            let row = atom.atom_index;
            let keep = if options.whole_residues {
                hits.contains_key(&(instance, map[row]))
                    && options
                        .neighbors
                        .as_ref()
                        .is_none_or(|allowed| allowed.contains(row))
            } else {
                close.contains(&(instance, row))
            };
            if keep {
                chosen.entry(instance).or_default().push((row, false));
            }
        }
    }
    let renumber: HashMap<usize, usize> = chosen
        .keys()
        .enumerate()
        .map(|(new, &old)| (old, new))
        .collect();
    let instances = chosen
        .keys()
        .map(|&old| MmcifEnvironmentInstance {
            label_asym_id: chains[old].label_asym_id.clone(),
            operation_ids: chains[old].operation_ids.clone(),
        })
        .collect();
    let atoms = environment_atoms(chains, query, &chosen, &renumber);
    let residues = residues
        .into_iter()
        .map(|(instance, residue)| {
            let nearest = hits.get(&(instance, residue)).copied();
            let record = &structure.structure.document().residues[residue];
            MmcifEnvironmentResidue {
                instance: renumber[&instance],
                residue_index: residue,
                kind: structure.classify(record).0,
                in_query: nearest.is_none(),
                nearest: nearest.map(|(distance, q, n)| (q, n, distance)),
                secondary_structure: secondary_structure(structure, residue),
            }
        })
        .collect();
    let connections = environment_connections(chains, &chosen, connections);
    MmcifEnvironment {
        model_num: options.model_num,
        assembly_id: options.assembly_id.clone(),
        operation_ids: query.operation_ids.to_vec(),
        instances,
        atoms,
        residues,
        connections,
    }
}

fn environment_atoms(
    chains: &[MmcifChainInstance],
    query: &Query<'_>,
    chosen: &BTreeMap<usize, Vec<(usize, bool)>>,
    renumber: &HashMap<usize, usize>,
) -> Vec<MmcifEnvironmentAtom> {
    let mut atoms = Vec::new();
    for (&instance, rows) in chosen {
        let wanted: HashMap<usize, bool> = rows.iter().copied().collect();
        for atom in &chains[instance].atoms {
            if let Some(&in_query) = wanted.get(&atom.atom_index) {
                atoms.push(MmcifEnvironmentAtom {
                    instance: renumber[&instance],
                    atom_index: atom.atom_index,
                    coordinates: atom.coordinates,
                    in_query,
                    distance_angstrom: if in_query {
                        0.0
                    } else {
                        nearest_distance(&query.points, atom.coordinates)
                    },
                });
            }
        }
    }
    atoms
}

fn secondary_structure(structure: &MmcifMacromolecule, residue: usize) -> Vec<usize> {
    let identity = &structure.structure.document().residues[residue].identity;
    let (Some(chain), Some(position)) = (identity.label_asym_id.as_deref(), identity.label_seq_id)
    else {
        return Vec::new();
    };
    structure
        .secondary_structure()
        .iter()
        .enumerate()
        .filter(|(_, range)| range.contains(chain, position))
        .map(|(index, _)| index)
        .collect()
}

fn environment_connections(
    chains: &[MmcifChainInstance],
    chosen: &BTreeMap<usize, Vec<(usize, bool)>>,
    connections: &[MmcifDepositedConnection],
) -> Vec<MmcifEnvironmentConnection> {
    let mut by_path: BTreeMap<&[String], HashSet<usize>> = BTreeMap::new();
    for (&instance, rows) in chosen {
        by_path
            .entry(chains[instance].operation_ids.as_slice())
            .or_default()
            .extend(rows.iter().map(|&(row, _)| row));
    }
    let mut result = Vec::new();
    for (path, rows) in by_path {
        for connection in connections {
            let present: Vec<bool> = connection
                .endpoints
                .iter()
                .map(|endpoint| {
                    endpoint.partner.requires_symmetry() != Some(true)
                        && endpoint.atom_indices.iter().any(|row| rows.contains(row))
                })
                .collect();
            let touches = connection
                .endpoints
                .iter()
                .any(|endpoint| endpoint.atom_indices.iter().any(|row| rows.contains(row)));
            if touches {
                result.push(MmcifEnvironmentConnection {
                    connection: connection.clone(),
                    operation_ids: path.to_vec(),
                    present,
                });
            }
        }
    }
    result
}
