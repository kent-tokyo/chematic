//! Seeded MCS search: grow only from matches of the RDKit `seedSmarts`.
//!
//! RDKit FMCS starts its growth from the initial seed instead of every bond
//! of the query input. Every mapping that contains a seed match is a
//! connected superset of the seed's own mapping (when the seed is connected),
//! so growing from each common placement of each seed match reaches all of
//! them, and nothing else has to be searched.

use super::*;

/// One placement of a seed match: a row (one atom per input) per seed atom,
/// and the seed bonds as pairs of row indices.
pub(super) struct SeedStart {
    rows: Vec<Vec<AtomIdx>>,
}

/// Seed placements common to every input, or `None` when the seeded search
/// does not apply (no seed, or a seed whose bonds do not connect its atoms).
fn seed_starts(
    mols: &[&Molecule],
    config: &SearchConfig,
    ring_sets: &[RingSet],
    rdkit_heavy: bool,
) -> Option<Vec<SeedStart>> {
    let extras = config.extras.as_ref()?;
    let (qi, embeddings) = extras.seed_matches()?;
    let mut starts = Vec::new();
    for (atoms, bonds) in embeddings {
        if atoms.is_empty() || !connected(atoms, bonds) {
            return None;
        }
        let per_mol: Vec<Vec<Vec<AtomIdx>>> = (0..mols.len())
            .map(|mi| {
                if mi == qi {
                    vec![atoms.clone()]
                } else {
                    placements(mols, qi, mi, atoms, bonds, config, ring_sets, rdkit_heavy)
                }
            })
            .collect();
        if per_mol.iter().any(Vec::is_empty) {
            continue;
        }
        let indices: Vec<Vec<usize>> = per_mol.iter().map(|p| (0..p.len()).collect()).collect();
        for choice in CartesianProduct::new(&indices) {
            let rows = (0..atoms.len())
                .map(|k| {
                    choice
                        .iter()
                        .enumerate()
                        .map(|(mi, &index)| per_mol[mi][index][k])
                        .collect()
                })
                .collect();
            starts.push(SeedStart { rows });
        }
    }
    Some(starts)
}

fn connected(atoms: &[AtomIdx], bonds: &[(AtomIdx, AtomIdx)]) -> bool {
    let mut reached = vec![false; atoms.len()];
    reached[0] = true;
    let mut changed = true;
    while changed {
        changed = false;
        for &(a, b) in bonds {
            let (Some(i), Some(j)) = (
                atoms.iter().position(|&x| x == a),
                atoms.iter().position(|&x| x == b),
            ) else {
                continue;
            };
            if reached[i] != reached[j] {
                reached[i] = true;
                reached[j] = true;
                changed = true;
            }
        }
    }
    reached.iter().all(|&r| r)
}

/// Injective placements of the seed atoms of input `qi` in input `mi` that
/// keep every atom compatible and every seed bond common.
#[allow(clippy::too_many_arguments)]
fn placements(
    mols: &[&Molecule],
    qi: usize,
    mi: usize,
    atoms: &[AtomIdx],
    bonds: &[(AtomIdx, AtomIdx)],
    config: &SearchConfig,
    ring_sets: &[RingSet],
    rdkit_heavy: bool,
) -> Vec<Vec<AtomIdx>> {
    let (query, target) = (mols[qi], mols[mi]);
    let extras = config.extras.as_ref();
    let atom_ok = |qa: AtomIdx, ta: AtomIdx| {
        atoms_compatible(
            query.atom(qa),
            target.atom(ta),
            &config.atom,
            rdkit_heavy,
            config.match_chiral_tag,
            config.match_charge,
            config.match_isotope,
        ) && extras.is_none_or(|e| e.valence(qi, qa) == e.valence(mi, ta))
            && (!config.ring_matches_ring_only
                || ring_sets[qi].contains_atom(qa) == ring_sets[mi].contains_atom(ta))
    };
    let bond_ok = |qa: AtomIdx, qb: AtomIdx, ta: AtomIdx, tb: AtomIdx| {
        let (Some((_, qbond)), Some((_, tbond))) =
            (query.bond_between(qa, qb), target.bond_between(ta, tb))
        else {
            return false;
        };
        (!config.match_bonds || bonds_compatible(qbond.order, tbond.order, &config.bond))
            && (!config.bond_ring_matches_ring_only()
                || bond_in_ring(query, &ring_sets[qi], qa, qb)
                    == bond_in_ring(target, &ring_sets[mi], ta, tb))
    };
    let mut found = Vec::new();
    let mut current: Vec<AtomIdx> = Vec::with_capacity(atoms.len());
    place(
        atoms,
        bonds,
        target,
        &atom_ok,
        &bond_ok,
        &mut current,
        &mut found,
    );
    found
}

fn place(
    atoms: &[AtomIdx],
    bonds: &[(AtomIdx, AtomIdx)],
    target: &Molecule,
    atom_ok: &dyn Fn(AtomIdx, AtomIdx) -> bool,
    bond_ok: &dyn Fn(AtomIdx, AtomIdx, AtomIdx, AtomIdx) -> bool,
    current: &mut Vec<AtomIdx>,
    found: &mut Vec<Vec<AtomIdx>>,
) {
    let k = current.len();
    if k == atoms.len() {
        found.push(current.clone());
        return;
    }
    let qa = atoms[k];
    for (ta, _) in target.atoms() {
        if current.contains(&ta) || !atom_ok(qa, ta) {
            continue;
        }
        let bonds_hold = bonds.iter().all(|&(a, b)| {
            let other = if a == qa {
                b
            } else if b == qa {
                a
            } else {
                return true;
            };
            match atoms[..k].iter().position(|&x| x == other) {
                Some(j) => bond_ok(qa, other, ta, current[j]),
                None => true,
            }
        });
        if bonds_hold {
            current.push(ta);
            place(atoms, bonds, target, atom_ok, bond_ok, current, found);
            current.pop();
        }
    }
}

/// Above this many seed placements, growing from each one repeats too much
/// work (a mapping is found once per placement it contains); the caller's
/// single search with [`seed_still_possible`] pruning is used instead.
const MAX_SEED_STARTS: usize = 64;

/// Seeded search when it applies; `false` leaves the search to the caller.
pub(super) fn run(state: &mut McsState<'_>, rdkit_heavy: bool) -> bool {
    match seed_starts(state.mols, state.config, &state.ring_sets, rdkit_heavy) {
        Some(starts) if starts.len() <= MAX_SEED_STARTS => {
            search_from_starts(state, &starts);
            true
        }
        _ => false,
    }
}

/// Node checks of the RDKit options that can rule out every growth of
/// `mapping`: complete rings, the seed and ring fusion.
pub(super) fn feasible(state: &McsState<'_>, mapping: &PartialMapping) -> bool {
    complete_ring::complete_rings_feasible(state, mapping)
        && seed_still_possible(state, mapping)
        && state
            .config
            .extras
            .as_ref()
            .is_none_or(|extras| extras.fusion_still_possible(state, mapping))
}

/// Some seed match on the first input (the query input) can still be
/// covered: none of its atoms is excluded unmapped, and each seed bond is
/// common already or can still become common (both ends mapped without the
/// bond, or an excluded bond or end, rule it out for every growth).
fn seed_still_possible(state: &McsState<'_>, mapping: &PartialMapping) -> bool {
    let Some((0, embeddings)) = state.config.extras.as_ref().and_then(|e| e.seed_matches()) else {
        return true;
    };
    let mol = state.mols[0];
    let open_atom =
        |atom: AtomIdx| mapping.is_mapped(0, atom) || !state.atom_bound.is_excluded(atom);
    let open_bond = |a: AtomIdx, b: AtomIdx| {
        let Some((bond, _)) = mol.bond_between(a, b) else {
            return false;
        };
        match (mapping.query_idx_of(0, a), mapping.query_idx_of(0, b)) {
            (Some(qa), Some(qb)) => mapped_rows_share_common_bond(
                state.mols,
                mapping,
                qa,
                qb,
                state.config,
                &state.ring_sets,
            ),
            _ => state.source_bond_allowed(bond),
        }
    };
    embeddings.iter().any(|(atoms, bonds)| {
        atoms.iter().all(|&atom| open_atom(atom)) && bonds.iter().all(|&(a, b)| open_bond(a, b))
    })
}

/// Grow the mapping from every seed placement.
fn search_from_starts(state: &mut McsState<'_>, starts: &[SeedStart]) {
    let mols = state.mols;
    for start in starts {
        if state.timed_out || state.resource_limited || state.proven_optimal {
            return;
        }
        if let Some(d) = state.deadline
            && Instant::now() >= d
        {
            state.timed_out = true;
            return;
        }
        if !state.bounds_can_improve() {
            return;
        }
        let first = &start.rows[0];
        let mut mapping = PartialMapping::from_seed(mols, first[0], &first[1..]);
        let mut valid = true;
        for row in &start.rows[1..] {
            if (0..mols.len()).any(|mi| mapping.is_mapped(mi, row[mi])) {
                valid = false;
                break;
            }
            let q = mapping.extend(row, 0);
            let mut common = 0;
            for earlier in 0..q {
                if mapped_rows_share_common_bond(
                    mols,
                    &mapping,
                    earlier,
                    q,
                    state.config,
                    &state.ring_sets,
                ) {
                    if let Some((bond, _)) =
                        mols[0].bond_between(mapping.query_to_mol[earlier][0], row[0])
                        && !state.source_bond_allowed(bond)
                    {
                        valid = false;
                    }
                    common += 1;
                }
            }
            mapping.bond_count += common;
        }
        if valid {
            grow(state, &mut mapping);
        }
    }
}
