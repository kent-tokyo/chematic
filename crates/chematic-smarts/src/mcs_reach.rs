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

// Test-only tracing of reachability bound states (`CHEMATIC_REACH_SEARCH_TRACE`).
// A test can collect the trace lines of its own thread instead of printing.
#[cfg(test)]
thread_local! {
    static CAPTURED: std::cell::RefCell<Option<Vec<String>>> = const { std::cell::RefCell::new(None) };
}

#[cfg(test)]
fn trace_reach_state(state: &McsState<'_>, mapping: &PartialMapping, total: usize) {
    let capturing = CAPTURED.with(|c| c.borrow().is_some());
    if (!capturing && std::env::var_os("CHEMATIC_REACH_SEARCH_TRACE").is_none())
        || state.mols.len() != 2
        || state.config.atom != McsAtomComparison::Elements
    {
        return;
    }
    static TRACED: std::sync::atomic::AtomicUsize = std::sync::atomic::AtomicUsize::new(0);
    if !capturing && TRACED.fetch_add(1, std::sync::atomic::Ordering::Relaxed) >= 4096 {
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
    let line = format!(
        "REACH search {total} {} {} {} {} {} {}",
        list(labels(source)),
        list(labels(state.mols[1])),
        list(mapped),
        list(excluded),
        bonds(false),
        bonds(true)
    );
    if capturing {
        CAPTURED.with(|c| c.borrow_mut().as_mut().unwrap().push(line));
    } else {
        println!("{line}");
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use chematic_smiles::parse;

    fn traced(a: &str, b: &str) -> (McsOutcome, Vec<String>) {
        CAPTURED.with(|c| *c.borrow_mut() = Some(Vec::new()));
        let (x, y) = (parse(a).unwrap(), parse(b).unwrap());
        let outcome = find_mcs_with_config_checked(&[&x, &y], &McsConfig::default());
        (outcome, CAPTURED.with(|c| c.borrow_mut().take().unwrap()))
    }

    #[test]
    fn reach_bound_states_are_traced_for_small_and_large_sources() {
        let small = traced("CC(O)C(N)CC(=O)O", "OC(CN)CC(C)C(=O)N");
        let large_chain = format!("CCC(O)CC{}", "O".repeat(60));
        let large_target = format!("CCC(N)CC{}", "N".repeat(60));
        let large = traced(&large_chain, &large_target);
        for (outcome, lines) in [small, large] {
            assert!(!lines.is_empty());
            assert!(lines.iter().all(|l| l.starts_with("REACH search ")));
            assert!(outcome.into_query().atoms.len() > 1);
        }
    }
}
