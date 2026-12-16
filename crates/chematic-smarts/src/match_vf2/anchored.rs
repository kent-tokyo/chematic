//! First anchored match per atom over a list of queries (Crippen typing).

use rustc_hash::FxHashMap;

use chematic_core::{AtomIdx, Molecule};
use chematic_perception::RingSet;

use super::{
    EvalCtx, MatchConfig, PlanInfo, effective_atomic_number, has_match_anchored, prefilter,
};
use crate::query::{AtomPrimitive, AtomQuery, QueryMolecule};

/// For every target atom, the index of the first query (in slice order) that
/// has at least one embedding with query atom 0 mapped to that atom.
///
/// This is the "first matching atom-type pattern wins" primitive used by
/// atom-typing schemes such as Wildman–Crippen. It is equivalent to running
/// an unbounded, non-uniquified [`find_matches`](crate::find_matches) for every query and taking
/// the first query whose match set contains the atom as query atom 0, but it
/// stops at the first embedding per (atom, query) pair and skips queries whose
/// first atom cannot match. `None` entries in `queries` never match.
pub fn first_anchored_match_per_atom(
    queries: &[Option<&QueryMolecule>],
    mol: &Molecule,
    rings: &RingSet,
) -> Vec<Option<usize>> {
    let anchor_z: Vec<Option<u8>> = queries
        .iter()
        .map(|q| q.and_then(anchor_atomic_number))
        .collect();
    first_anchored_match_per_atom_impl(queries, &anchor_z, mol, rings, FxHashMap::default())
}

/// The element query atom 0 pins, if any.
fn anchor_atomic_number(query: &QueryMolecule) -> Option<u8> {
    query
        .atoms
        .first()
        .and_then(|a| prefilter::implied_atomic_number(&a.query))
}

fn first_anchored_match_per_atom_impl(
    queries: &[Option<&QueryMolecule>],
    anchor_z: &[Option<u8>],
    mol: &Molecule,
    rings: &RingSet,
    plans: FxHashMap<(usize, bool), std::sync::Arc<PlanInfo>>,
) -> Vec<Option<usize>> {
    let config = MatchConfig {
        uniquify: false,
        ..MatchConfig::default()
    };
    let ctx = EvalCtx {
        mol,
        rings_given: Some(rings),
        rings_lazy: std::cell::OnceCell::new(),
        ring_atoms_lazy: std::cell::OnceCell::new(),
        hybridization_lazy: std::cell::OnceCell::new(),
        ez_facts_lazy: std::sync::OnceLock::new(),
        config: &config,
        visit_budget: std::cell::Cell::new(u64::MAX),
        budget_exhausted: std::cell::Cell::new(false),
        min_ring_size_by_atom: std::cell::RefCell::new(None),
        ring_counts: std::cell::OnceCell::new(),
        cycle_atoms: std::cell::OnceCell::new(),
        prune_warmup: std::cell::Cell::new(0),
        plans: std::cell::RefCell::new(plans),
        scratch: std::cell::RefCell::new(Vec::new()),
        props: std::cell::OnceCell::new(),
    };
    (0..mol.atom_count())
        .map(|a| {
            let anchor = AtomIdx(a as u32);
            let z = effective_atomic_number(mol.atom(anchor));
            // An atom of another element than query atom 0 pins fails that
            // atom's test, so skipping the query keeps the first match.
            queries.iter().zip(anchor_z).position(|(q, qz)| {
                qz.is_none_or(|qz| qz == z)
                    && q.is_some_and(|q| has_match_anchored(q, anchor, &ctx))
            })
        })
        .collect()
}

/// A fixed list of anchored queries for [`AnchoredQuerySet::first_match_per_atom`]:
/// the same answer as [`first_anchored_match_per_atom`], with the search
/// plans of every query and recursive sub-query built once instead of once
/// per molecule.
pub struct AnchoredQuerySet {
    queries: Vec<Option<QueryMolecule>>,
    anchor_z: Vec<Option<u8>>,
    plans: FxHashMap<(usize, bool), std::sync::Arc<PlanInfo>>,
}

impl AnchoredQuerySet {
    /// Compile `queries` (a `None` entry never matches, keeping positions).
    pub fn new(queries: Vec<Option<QueryMolecule>>) -> Self {
        fn collect(
            q: &QueryMolecule,
            plans: &mut FxHashMap<(usize, bool), std::sync::Arc<PlanInfo>>,
        ) {
            if q.atoms.len() > 1 {
                plans
                    .entry((q as *const QueryMolecule as usize, true))
                    .or_insert_with(|| std::sync::Arc::new(PlanInfo::build(q, Some(0))));
            }
            fn walk(a: &AtomQuery, plans: &mut FxHashMap<(usize, bool), std::sync::Arc<PlanInfo>>) {
                match a {
                    AtomQuery::Primitive(AtomPrimitive::Recursive(sub)) => collect(sub, plans),
                    AtomQuery::Primitive(_) => {}
                    AtomQuery::And(x, y) | AtomQuery::Or(x, y) => {
                        walk(x, plans);
                        walk(y, plans);
                    }
                    AtomQuery::Not(x) => walk(x, plans),
                }
            }
            for atom in &q.atoms {
                walk(&atom.query, plans);
            }
        }
        let anchor_z = queries
            .iter()
            .map(|q| q.as_ref().and_then(anchor_atomic_number))
            .collect();
        // The queries live in the vector's heap buffer, which never moves, so
        // their addresses (the plan keys) stay valid for the set's lifetime.
        let mut plans = FxHashMap::default();
        for q in queries.iter().flatten() {
            collect(q, &mut plans);
        }
        Self {
            queries,
            anchor_z,
            plans,
        }
    }

    /// The queries, in order.
    pub fn queries(&self) -> &[Option<QueryMolecule>] {
        &self.queries
    }

    /// For each atom of `mol`, the index of the first query with an embedding
    /// that maps query atom 0 onto it; see [`first_anchored_match_per_atom`].
    pub fn first_match_per_atom(&self, mol: &Molecule, rings: &RingSet) -> Vec<Option<usize>> {
        let refs: Vec<Option<&QueryMolecule>> = self.queries.iter().map(Option::as_ref).collect();
        first_anchored_match_per_atom_impl(&refs, &self.anchor_z, mol, rings, self.plans.clone())
    }
}
