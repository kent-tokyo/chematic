//! Reachability-based atom-objective bound for the MCS search.

use super::*;

/// Atom-objective bound: only atoms reachable from the mapping through
/// source bonds that are still allowed (and atoms not yet excluded) can join
/// it. Edge exclusion in `grow` makes this much tighter than the global
/// per-class count.
pub(super) fn reachable_atoms_can_improve(
    state: &mut McsState<'_>,
    mapping: &PartialMapping,
) -> bool {
    // The mapping itself is reachable, so it alone can tie the best.
    // Without a kept-alive frontier atom the per-class bound is already exact
    // about what the old atom exclusion could prune.
    if state.undo_kept.is_empty() || mapping.size >= state.best.size {
        return true;
    }
    let Some(mut reach) = state.reach_bound.take() else {
        return true;
    };
    let source = state.mols[0];
    let state_ref = &*state;
    if reach.small() {
        let mapped = mapping
            .query_to_mol
            .iter()
            .fold(0u64, |bits, row| bits | (1 << row[0].0));
        let total = reach.total_small(&state_ref.atom_bound, mapped, |x| {
            source.neighbors(AtomIdx(x as u32)).any(|(neighbor, bond)| {
                mapped & (1 << neighbor.0) != 0 && state_ref.source_bond_allowed(bond)
            })
        });
        #[cfg(test)]
        trace_reach_state(state_ref, mapping, total);
        let improves = total >= state.best.size;
        state.reach_bound = Some(reach);
        return improves;
    }
    let seeds = mapping.query_to_mol.iter().flat_map(|row| {
        source
            .neighbors(row[0])
            .filter(|&(neighbor, bond)| {
                !mapping.is_mapped(0, neighbor)
                    && !state_ref.atom_bound.is_excluded(neighbor)
                    && state_ref.source_bond_allowed(bond)
            })
            .map(|(neighbor, _)| neighbor)
    });
    let mapped = mapping.query_to_mol.iter().map(|row| row[0]);
    let total = reach.total(&state.atom_bound, mapped, seeds);
    #[cfg(test)]
    trace_reach_state(state, mapping, total);
    let improves = total >= state.best.size;
    state.reach_bound = Some(reach);
    improves
}

/// Test-only tracing of reachability bound states (`CHEMATIC_REACH_SEARCH_TRACE`).
#[cfg(test)]
fn trace_reach_state(state: &McsState<'_>, mapping: &PartialMapping, total: usize) {
    if std::env::var_os("CHEMATIC_REACH_SEARCH_TRACE").is_none()
        || state.mols.len() != 2
        || state.config.atom != McsAtomComparison::Elements
    {
        return;
    }
    static TRACED: std::sync::atomic::AtomicUsize = std::sync::atomic::AtomicUsize::new(0);
    if TRACED.fetch_add(1, std::sync::atomic::Ordering::Relaxed) >= 4096 {
        return;
    }
    let list = |values: Vec<usize>| {
        if values.is_empty() {
            "-".to_owned()
        } else {
            values
                .iter()
                .map(ToString::to_string)
                .collect::<Vec<_>>()
                .join(",")
        }
    };
    let source = state.mols[0];
    let mapped = mapping
        .query_to_mol
        .iter()
        .map(|row| row[0].0 as usize)
        .collect();
    let excluded = source
        .atoms()
        .filter(|(i, _)| state.atom_bound.is_excluded(*i))
        .map(|(i, _)| i.0 as usize)
        .collect();
    let labels = |m: &Molecule| {
        m.atoms()
            .map(|(_, a)| crate::match_vf2::effective_atomic_number(a) as usize)
            .collect()
    };
    let bonds = |only_allowed: bool| {
        let values: Vec<_> = source
            .bonds()
            .filter(|(i, _)| !only_allowed || state.source_bond_allowed(*i))
            .map(|(_, b)| format!("{}:{}", b.atom1.0, b.atom2.0))
            .collect();
        if values.is_empty() {
            "-".to_owned()
        } else {
            values.join(",")
        }
    };
    println!(
        "REACH search {total} {} {} {} {} {} {}",
        list(labels(source)),
        list(labels(state.mols[1])),
        list(mapped),
        list(excluded),
        bonds(false),
        bonds(true)
    );
}
