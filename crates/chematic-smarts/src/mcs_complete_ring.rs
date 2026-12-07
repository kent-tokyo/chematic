//! Complete-ring validation for MCS candidates.

use super::*;

// ---------------------------------------------------------------------------
// complete_rings_only candidate validation
// ---------------------------------------------------------------------------

/// Rings used by the `complete_rings_only` check, on the input RDKit's FMCS
/// treats as its query (the first input with the fewest bonds), using
/// RDKit's default ring set (symmetrized SSSR).
pub(super) struct CompleteRingQuery {
    mol: usize,
    /// Bond indices of each ring.
    ring_bonds: Vec<Vec<usize>>,
    /// Rings containing each bond of the query input.
    bond_rings: Vec<Vec<usize>>,
}

impl CompleteRingQuery {
    pub(super) fn new(mols: &[&Molecule]) -> Option<Self> {
        let mol = (0..mols.len()).min_by_key(|&index| mols[index].bond_count())?;
        let molecule = mols[mol];
        let rings = chematic_perception::find_symmetrized_sssr(molecule);
        let mut bond_rings = vec![Vec::new(); molecule.bond_count()];
        let ring_bonds = rings
            .rings()
            .iter()
            .enumerate()
            .map(|(ring_index, ring)| {
                (0..ring.len())
                    .filter_map(|index| {
                        let (bond, _) =
                            molecule.bond_between(ring[index], ring[(index + 1) % ring.len()])?;
                        bond_rings[bond.0 as usize].push(ring_index);
                        Some(bond.0 as usize)
                    })
                    .collect()
            })
            .collect();
        Some(Self {
            mol,
            ring_bonds,
            bond_rings,
        })
    }
}

/// RDKit FMCS `CompleteRingsOnly` (`checkIfRingsAreClosed`, 2026.09.3, as
/// set by Python `FindMCS(completeRingsOnly=True)`), on the query input:
///
/// - a common-subgraph bond that lies on exactly one ring selects that ring,
///   and every bond of a selected ring must be in the common subgraph, except
///   fusion bonds shared with another selected ring;
/// - if no ring was selected but the subgraph has fusion bonds, one of the
///   rings through them must be complete;
/// - a single atom that is a ring atom in any input is not a valid result.
pub(super) fn mapping_has_complete_rings(
    mols: &[&Molecule],
    mapping: &PartialMapping,
    ring_sets: &[RingSet],
    query: &CompleteRingQuery,
    config: &SearchConfig,
) -> bool {
    let qi = query.mol;
    if mapping.size == 1 {
        return !ring_sets
            .iter()
            .zip(&mapping.query_to_mol[0])
            .any(|(rings, &atom)| rings.contains_atom(atom));
    }
    if query.ring_bonds.is_empty() {
        return true;
    }
    let mut in_subgraph = vec![false; query.bond_rings.len()];
    let mut selected = vec![false; query.ring_bonds.len()];
    for q1 in 0..mapping.size {
        for q2 in (q1 + 1)..mapping.size {
            if !mapped_rows_share_common_bond(mols, mapping, q1, q2, config, ring_sets) {
                continue;
            }
            let (a, b) = (mapping.query_to_mol[q1][qi], mapping.query_to_mol[q2][qi]);
            let Some((bond, _)) = mols[qi].bond_between(a, b) else {
                continue;
            };
            let bond = bond.0 as usize;
            in_subgraph[bond] = true;
            if let [ring] = query.bond_rings[bond][..] {
                selected[ring] = true;
            }
        }
    }
    for (ring, bonds) in query.ring_bonds.iter().enumerate() {
        if !selected[ring] {
            continue;
        }
        for &bond in bonds {
            let shared_with_selected = query.bond_rings[bond]
                .iter()
                .any(|&other| other != ring && selected[other]);
            if !shared_with_selected && !in_subgraph[bond] {
                return false;
            }
        }
    }
    if selected.iter().any(|&ring| ring) {
        return true;
    }
    let mut fused = query
        .bond_rings
        .iter()
        .zip(&in_subgraph)
        .filter(|&(rings, &inside)| inside && rings.len() > 1)
        .flat_map(|(rings, _)| rings.iter().copied())
        .peekable();
    if fused.peek().is_none() {
        return true;
    }
    fused.any(|ring| query.ring_bonds[ring].iter().all(|&bond| in_subgraph[bond]))
}

/// Whether some growth of `mapping` can still pass
/// [`mapping_has_complete_rings`]. A ring is selected once one of its
/// single-ring bonds is common; it stays selected as the mapping grows, so
/// each of its other single-ring bonds must still be able to become common.
/// A bond is lost for good when both ends are mapped without it, or when the
/// include/exclude search has excluded it or one of its unmapped ends.
/// Needs the query input to be the first input (the one the search grows on).
pub(super) fn complete_rings_feasible(state: &McsState<'_>, mapping: &PartialMapping) -> bool {
    let Some(query) = &state.complete_ring_query else {
        return true;
    };
    if query.mol != 0 || query.ring_bonds.is_empty() || mapping.size < 2 {
        return true;
    }
    let mol = state.mols[0];
    let mut covered = vec![false; query.bond_rings.len()];
    let mut selected = vec![false; query.ring_bonds.len()];
    for (q1, row) in mapping.query_to_mol.iter().enumerate() {
        for (neighbor, bond) in mol.neighbors(row[0]) {
            let Some(q2) = mapping.query_idx_of(0, neighbor) else {
                continue;
            };
            if q2 > q1
                && mapped_rows_share_common_bond(
                    state.mols,
                    mapping,
                    q1,
                    q2,
                    state.config,
                    &state.ring_sets,
                )
            {
                let bond = bond.0 as usize;
                covered[bond] = true;
                if let [ring] = query.bond_rings[bond][..] {
                    selected[ring] = true;
                }
            }
        }
    }
    let lost = |bond: usize| {
        let entry = mol.bond(BondIdx(bond as u32));
        let (a, b) = (entry.atom1, entry.atom2);
        match (mapping.is_mapped(0, a), mapping.is_mapped(0, b)) {
            (true, true) => true,
            (mapped_a, mapped_b) => {
                !state.source_bond_allowed(BondIdx(bond as u32))
                    || (!mapped_a && state.atom_bound.is_excluded(a))
                    || (!mapped_b && state.atom_bound.is_excluded(b))
            }
        }
    };
    query
        .ring_bonds
        .iter()
        .zip(&selected)
        .filter(|&(_, &chosen)| chosen)
        .all(|(bonds, _)| {
            bonds
                .iter()
                .all(|&bond| covered[bond] || query.bond_rings[bond].len() > 1 || !lost(bond))
        })
}
