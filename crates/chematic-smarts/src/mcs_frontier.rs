//! Frontier expansion for the connected-growth MCS search.

use std::collections::HashSet;

use chematic_core::{AtomIdx, BondOrder, Molecule};

use super::{
    CartesianProduct, McsState, PartialMapping, RingSet, SearchConfig, atoms_compatible,
    bonds_compatible, grow,
};

/// Explore every compatible tuple for one frontier atom.
pub(super) fn extend_frontier_atom(
    state: &mut McsState<'_>,
    mapping: &mut PartialMapping,
    n0: AtomIdx,
) {
    let mol0 = state.mols[0];
    let mapped_parents: Vec<(usize, BondOrder)> = mol0
        .neighbors(n0)
        .filter_map(|(neighbor, bond_idx)| {
            if !state.source_bond_allowed(bond_idx) {
                return None;
            }
            mapping
                .query_idx_of(0, neighbor)
                .map(|query_idx| (query_idx, mol0.bond(bond_idx).order))
        })
        .collect();
    if state.mols.len() == 2 {
        extend_pair(state, mapping, n0, &mapped_parents);
        return;
    }
    let mut seen_tuples = (mapped_parents.len() > 1).then(HashSet::new);

    for (parent_q, parent_bond_order) in mapped_parents {
        let candidates_per_mol = build_candidates(state, mapping, n0, parent_q, parent_bond_order);
        explore_candidate_tuples(
            state,
            mapping,
            n0,
            &candidates_per_mol,
            seen_tuples.as_mut(),
        );
        if state.timed_out || state.resource_limited || state.proven_optimal {
            return;
        }
    }
}

/// Two inputs (the common case): the same exploration as the general path,
/// without a Cartesian product or a tuple allocation per candidate.
fn extend_pair(
    state: &mut McsState<'_>,
    mapping: &mut PartialMapping,
    n0: AtomIdx,
    mapped_parents: &[(usize, BondOrder)],
) {
    let mut seen: Vec<AtomIdx> = Vec::new();
    for &(parent_q, parent_bond_order) in mapped_parents {
        let candidates = build_candidates(state, mapping, n0, parent_q, parent_bond_order);
        for &candidate in &candidates[0] {
            if state.timed_out || state.resource_limited || state.proven_optimal {
                return;
            }
            if mapped_parents.len() > 1 {
                if seen.contains(&candidate) {
                    continue;
                }
                seen.push(candidate);
            }
            let Some(extra_bonds) = count_common_new_bonds(state, mapping, n0, &[candidate]) else {
                continue;
            };
            debug_assert!(extra_bonds > 0);
            let atoms = [n0, candidate];
            mapping.extend(&atoms, extra_bonds);
            grow(state, mapping);
            mapping.retract(&atoms, extra_bonds);
        }
        if state.timed_out || state.resource_limited || state.proven_optimal {
            return;
        }
    }
}

fn explore_candidate_tuples(
    state: &mut McsState<'_>,
    mapping: &mut PartialMapping,
    n0: AtomIdx,
    candidates_per_mol: &[Vec<AtomIdx>],
    mut seen_tuples: Option<&mut HashSet<Vec<AtomIdx>>>,
) {
    let mut atoms = Vec::with_capacity(state.mols.len());
    atoms.push(n0);
    for tuple in CartesianProduct::new(candidates_per_mol) {
        if state.timed_out || state.resource_limited || state.proven_optimal {
            return;
        }
        if let Some(seen) = &mut seen_tuples
            && !seen.insert(tuple.clone())
        {
            continue;
        }

        atoms.truncate(1);
        atoms.extend_from_slice(&tuple);

        let Some(extra_bonds) = count_common_new_bonds(state, mapping, n0, &tuple) else {
            continue;
        };
        debug_assert!(extra_bonds > 0);

        mapping.extend(&atoms, extra_bonds);
        grow(state, mapping);
        mapping.retract(&atoms, extra_bonds);
    }
}

/// For each molecule after the first, collect atoms that can extend the mapping
/// through the selected mapped parent.
fn build_candidates(
    state: &McsState<'_>,
    mapping: &PartialMapping,
    n0: AtomIdx,
    parent_q: usize,
    parent_bond_order: BondOrder,
) -> Vec<Vec<AtomIdx>> {
    let mols = state.mols;
    let config = state.config;
    let ring_sets = &state.ring_sets;
    let atom0 = mols[0].atom(n0);
    let n0_in_ring = !ring_sets.is_empty() && ring_sets[0].contains_atom(n0);
    let parent0 = mapping.query_to_mol[parent_q][0];
    let parent_bond_in_ring =
        config.bond_ring_matches_ring_only() && bond_in_ring(mols[0], &ring_sets[0], n0, parent0);
    let mut result = Vec::with_capacity(mols.len() - 1);

    for mi in 1..mols.len() {
        let parent_i = mapping.query_to_mol[parent_q][mi];
        let mol = mols[mi];
        let mut candidates: Vec<_> = mol
            .neighbors(parent_i)
            .filter(|&(ai, bond_idx)| {
                !mapping.is_mapped(mi, ai)
                    && atoms_compatible(
                        atom0,
                        mol.atom(ai),
                        &config.atom,
                        state.rdkit_heavy,
                        config.match_chiral_tag,
                        config.match_charge,
                        config.match_isotope,
                    )
                    && config.valences_match(n0, mi, ai)
                    && (!config.ring_matches_ring_only
                        || n0_in_ring == ring_sets[mi].contains_atom(ai))
                    && (!config.bond_ring_matches_ring_only()
                        || parent_bond_in_ring == bond_in_ring(mol, &ring_sets[mi], parent_i, ai))
                    && (!config.match_bonds
                        || bonds_compatible(
                            parent_bond_order,
                            mol.bond(bond_idx).order,
                            &config.bond,
                        ))
            })
            .map(|(atom_idx, _)| atom_idx)
            .collect();
        // Preserve the previous atom-index traversal order for ties and limits.
        candidates.sort_unstable_by_key(|idx| idx.0);
        result.push(candidates);
    }

    result
}

/// Count edges from a proposed new atom that are common to every molecule.
fn count_common_new_bonds(
    state: &McsState<'_>,
    mapping: &PartialMapping,
    n0: AtomIdx,
    tuple: &[AtomIdx],
) -> Option<usize> {
    let mols = state.mols;
    let config = state.config;
    let mut count = 0;
    for (neighbor, bond_idx) in mols[0].neighbors(n0) {
        let Some(q) = mapping.query_idx_of(0, neighbor) else {
            continue;
        };
        let row = &mapping.query_to_mol[q];
        let bond0 = mols[0].bond(bond_idx);
        let common = tuple.iter().enumerate().all(|(offset, &candidate)| {
            let mi = offset + 1;
            mols[mi]
                .bond_between(candidate, row[mi])
                .is_some_and(|(_, bond)| {
                    (!config.bond_ring_matches_ring_only()
                        || bond_in_ring(mols[0], &state.ring_sets[0], n0, neighbor)
                            == bond_in_ring(mols[mi], &state.ring_sets[mi], candidate, row[mi]))
                        && (!config.match_bonds
                            || bonds_compatible(bond0.order, bond.order, &config.bond))
                })
        });
        if common {
            // An earlier include branch already covered this mapping.
            if !state.source_bond_allowed(bond_idx) {
                return None;
            }
            count += 1;
        }
    }
    Some(count)
}

pub(super) fn mapped_rows_share_common_bond(
    mols: &[&Molecule],
    mapping: &PartialMapping,
    q1: usize,
    q2: usize,
    config: &SearchConfig,
    ring_sets: &[RingSet],
) -> bool {
    let row1 = &mapping.query_to_mol[q1];
    let row2 = &mapping.query_to_mol[q2];
    let Some((index, bond0)) = mols[0].bond_between(row1[0], row2[0]) else {
        return false;
    };
    if mapping.omitted_bonds.binary_search(&index).is_ok() {
        return false;
    }
    mols.iter().enumerate().skip(1).all(|(mi, mol)| {
        mol.bond_between(row1[mi], row2[mi])
            .is_some_and(|(_, bond)| {
                (!config.bond_ring_matches_ring_only()
                    || bond_in_ring(mols[0], &ring_sets[0], row1[0], row2[0])
                        == bond_in_ring(mol, &ring_sets[mi], row1[mi], row2[mi]))
                    && (!config.match_bonds
                        || bonds_compatible(bond0.order, bond.order, &config.bond))
            })
    })
}

pub(super) fn bond_in_ring(mol: &Molecule, rings: &RingSet, left: AtomIdx, right: AtomIdx) -> bool {
    if mol
        .bond_between(left, right)
        .is_none_or(|(_, bond)| bond.order == BondOrder::Dative)
    {
        return false;
    }
    rings
        .rings()
        .iter()
        .any(|ring| ring.contains(&left) && ring.contains(&right))
}
