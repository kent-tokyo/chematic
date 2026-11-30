//! VF2 subgraph isomorphism: find all embeddings of a `QueryMolecule` in a target `Molecule`.
//!
//! The classic VF2 algorithm explores a state-space search tree.  At each step
//! it picks the next unmapped query atom and tries to extend the current partial
//! mapping with every compatible target atom.  Compatibility is checked at two
//! levels:
//!
//! 1. **Atom compatibility** — the target atom must satisfy the query atom's
//!    `AtomQuery` expression.
//! 2. **Bond compatibility** — for every already-mapped query neighbour of the
//!    candidate query atom, the corresponding target atoms must be bonded in the
//!    target molecule, and that bond must satisfy the query bond's `BondQuery`
//!    expression.

use rustc_hash::{FxHashMap, FxHashSet};

use chematic_core::{AtomIdx, BondOrder, Molecule, implicit_hcount};
use chematic_perception::RingSet;
#[cfg(test)]
use chematic_perception::find_sssr;

use crate::query::{AtomPrimitive, AtomQuery, BondPrimitive, BondQuery, QueryMolecule};

pub(crate) use crate::match_chirality::mapped_chirality_primitive_with_map;

// ---------------------------------------------------------------------------
// Evaluation context (precomputed per `find_matches` call)
// ---------------------------------------------------------------------------

/// Per-call evaluation context: the target molecule, precomputed ring set, and match config.
///
/// `rings` is borrowed so callers can compute SSSR once and reuse it across many
/// pattern matches (e.g. the 117 Crippen patterns or 480 PAINS patterns).
struct EvalCtx<'a> {
    mol: &'a Molecule,
    /// Caller-supplied rings, or `None` to derive them lazily (memoized SSSR)
    /// only if a ring-dependent primitive is actually evaluated. Both paths
    /// see the same `find_sssr` result, so this is purely an optimization.
    rings_given: Option<&'a RingSet>,
    rings_lazy: std::cell::OnceCell<std::sync::Arc<RingSet>>,
    /// Lazily computed cyclic-atom flags, used for `[R]`/`[!R]` only when the
    /// rings are self-derived (`rings_given == None`). An atom belongs to some
    /// SSSR ring exactly when it lies on a cycle, so this avoids building the
    /// SSSR for ring-membership-only queries without changing results.
    ring_atoms_lazy: std::cell::OnceCell<Vec<bool>>,
    /// The target's hybridization memo, looked up once per match call.
    hybridization_lazy: std::cell::OnceCell<std::sync::Arc<crate::hybridization::LazyFacts>>,
    /// Read target E/Z markers only for stereo queries, once per search.
    ez_facts_lazy: std::sync::OnceLock<Option<(Vec<chematic_core::ez_markers::EzFact>, bool)>>,
    config: &'a MatchConfig,
    /// Remaining visit budget shared across all recursive calls (including nested
    /// recursive-SMARTS `$(...)`).  Decremented on every `match_recursive` /
    /// `has_match_recursive` entry.  `u64::MAX` when no limit is configured.
    visit_budget: std::cell::Cell<u64>,
    /// Set to `true` the moment a recursive call is abandoned because
    /// `visit_budget` was already at zero (see the early-exit branches in
    /// `match_recursive` / `has_match_recursive`). This is the ONLY reliable
    /// signal that the search was cut short before it could finish exploring
    /// the state space — a plain "did we find zero results" check cannot
    /// distinguish a truncated search from a genuinely exhaustive one that
    /// happened to use its very last unit of budget on its final (successful)
    /// step. Callers must treat `true` here as "unknown", never as "no match".
    budget_exhausted: std::cell::Cell<bool>,
    /// Lazily-computed, memoized per atom index: the size of the *smallest* SSSR
    /// ring containing that atom (`None` if the atom is in no ring). Backs `[rN]`
    /// (`AtomPrimitive::MinRingSize`) — computed at most once per `find_matches`
    /// call (not once per atom, not once per VF2 backtrack step, which re-evaluates
    /// atom predicates many times) and only if a query actually uses `[rN]`, since
    /// most patterns never do. Distinct from `[kN]` (`AtomPrimitive::RingSize`),
    /// which needs no such cache -- it's a direct scan of `rings` per query, same as
    /// before this variant existed.
    min_ring_size_by_atom: std::cell::RefCell<Option<Vec<Option<u8>>>>,
    /// Target atoms lying on a cycle of the full molecular graph, or `None`
    /// when that cannot be derived exactly from the ring-eligible bond flags
    /// (the molecule has zero-order/dative/query bonds, which a `~` query bond
    /// may traverse). Lazily computed; used only for exact pruning.
    cycle_atoms: std::cell::OnceCell<Option<Vec<bool>>>,
    /// Ring-atom candidate checks done before `cycle_atoms` is computed.
    prune_warmup: std::cell::Cell<u32>,
    /// Search plans keyed by (query address, seeded), see [`PlanInfo`].
    plans: std::cell::RefCell<FxHashMap<(usize, bool), std::sync::Arc<PlanInfo>>>,
    /// Reusable `MapState` buffers.
    scratch: std::cell::RefCell<Vec<(Vec<u32>, Vec<bool>)>>,
    /// Packed per-atom label properties (see `set::target_props`), filled
    /// only by callers that precompute them ([`SmartsSet`]); when present,
    /// the existence search tests query-atom labels against them first.
    props: std::cell::OnceCell<Vec<u64>>,
}

impl EvalCtx<'_> {
    fn plan_info(&self, query: &QueryMolecule, seed: Option<usize>) -> std::sync::Arc<PlanInfo> {
        debug_assert!(seed.is_none() || seed == Some(0));
        let key = (query as *const QueryMolecule as usize, seed.is_some());
        if let Some(info) = self.plans.borrow().get(&key) {
            return info.clone();
        }
        let info = std::sync::Arc::new(PlanInfo::build(query, seed));
        self.plans.borrow_mut().insert(key, info.clone());
        info
    }

    /// `true` when query atom `q` (on a query cycle) cannot map onto target
    /// atom `t` because `t` lies on no cycle of the molecule. Exact: never
    /// rejects a candidate that could complete an embedding. Disabled under a
    /// visit budget (skipping work would move the cut-off point).
    #[inline]
    fn prunes_acyclic_target(
        &self,
        query: &QueryMolecule,
        st: &MapState,
        q: usize,
        t: AtomIdx,
    ) -> bool {
        if self.config.max_visit_budget.is_some() {
            return false;
        }
        // The cycle flags cost a linear pass over the molecule. Searches that
        // finish within a few hundred candidate checks (most existence
        // queries on drug-sized molecules) are cheaper without the pruning,
        // so it is only switched on once a search has done that much work.
        // Pruning never changes results, only the work done.
        if self.cycle_atoms.get().is_none() {
            let seen = self.prune_warmup.get();
            if seen < PRUNE_WARMUP_CHECKS {
                self.prune_warmup.set(seen + 1);
                return false;
            }
        }
        let q_cyclic = st.info.q_cyclic.get_or_init(|| query_cyclic_atoms(query));
        if q_cyclic.is_empty() || !q_cyclic[q] {
            return false;
        }
        let flags = self.cycle_atoms.get_or_init(|| {
            let all_eligible = self.mol.bonds().all(|(_, b)| {
                matches!(
                    b.order,
                    BondOrder::Single
                        | BondOrder::Double
                        | BondOrder::Triple
                        | BondOrder::Quadruple
                        | BondOrder::Aromatic
                        | BondOrder::Up
                        | BondOrder::Down
                )
            });
            all_eligible.then(|| chematic_perception::ring_atom_flags(self.mol))
        });
        match flags {
            Some(f) => !f[t.0 as usize],
            None => false,
        }
    }

    /// `true` when target atom `t` has fewer neighbours than query atom `q`
    /// has query bonds, so no embedding can map `q` onto it. Exact; disabled
    /// under a visit budget like every other pruning.
    #[inline]
    fn prunes_low_degree(&self, st: &MapState, q: usize, t: AtomIdx) -> bool {
        self.config.max_visit_budget.is_none()
            && (self.mol.neighbor_slice(t).len() as u32) < st.info.qdeg[q]
    }

    fn in_any_ring(&self, idx: AtomIdx) -> bool {
        match self.rings_given {
            Some(r) => r.contains_atom(idx),
            None => self
                .ring_atoms_lazy
                .get_or_init(|| chematic_perception::ring_atom_flags(self.mol))
                .get(idx.0 as usize)
                .copied()
                .unwrap_or(false),
        }
    }

    fn rings(&self) -> &RingSet {
        match self.rings_given {
            Some(r) => r,
            None => self
                .rings_lazy
                .get_or_init(|| chematic_perception::find_sssr_shared(self.mol)),
        }
    }

    /// The smallest SSSR ring size containing `idx`, or `None` if `idx` isn't in any
    /// ring. Computes and caches the whole per-atom table on first call.
    fn min_ring_size(&self, idx: AtomIdx) -> Option<u8> {
        let mut cache = self.min_ring_size_by_atom.borrow_mut();
        let table = cache.get_or_insert_with(|| {
            let mut table = vec![None; self.mol.atom_count()];
            for ring in self.rings().rings() {
                let size = ring.len() as u8;
                for &atom in ring {
                    let slot = &mut table[atom.0 as usize];
                    *slot = Some(slot.map_or(size, |current: u8| current.min(size)));
                }
            }
            table
        });
        table[idx.0 as usize]
    }
}

// ---------------------------------------------------------------------------
// Public entry point
// ---------------------------------------------------------------------------

/// Configuration for subgraph matching.
#[derive(Debug, Clone)]
pub struct MatchConfig {
    /// Maximum number of matches to return.
    ///
    /// `None` (default) returns all matches.  Set to `Some(n)` to stop after
    /// the first `n` results — useful for large molecules or generic queries
    /// where an unbounded search would be slow or produce huge `Vec`s.
    pub max_matches: Option<usize>,

    /// When `true`, `[@]` / `[@@]` chirality primitives in the query are
    /// enforced against the target atom's chirality annotation.
    ///
    /// Defaults to `false` (chirality is ignored, matching RDKit's default
    /// `useChirality=False` behaviour).
    pub use_chirality: bool,

    /// When `true`, isotope primitives (`[13C]`, `[2H]`, …) are enforced
    /// against the target atom's isotope label; an unlabelled atom counts
    /// as isotope 0.
    ///
    /// Defaults to `true`, as in RDKit, where an isotope in a query always
    /// constrains the match (`[12C]` does not match an unlabelled carbon).
    /// `false` ignores isotope primitives.
    pub use_isotopes: bool,

    /// When `true`, deduplicate matches: only return one mapping per unique
    /// set of target atoms covered, even if different orderings exist.
    ///
    /// Defaults to `true` (matching RDKit's `uniquify=True` default).
    /// For symmetric queries on symmetric targets, this prevents returning
    /// multiple embeddings of the same substructure.
    pub uniquify: bool,

    /// Maximum number of recursive VF2 state-space visits across the entire
    /// search (including nested recursive-SMARTS `$(...)`).
    ///
    /// `None` (default) is unbounded — preserving the existing behaviour.
    ///
    /// **Warning — opt-in only.** When the budget is exhausted the search stops
    /// early: `find_matches` returns the partial result set, and
    /// `has_match`/`brenk_passes`/`pains_passes` may silently return `false`
    /// even when a match exists.  Only set this for DoS-prevention in
    /// untrusted-input contexts where false negatives are acceptable.
    pub max_visit_budget: Option<u64>,
}

impl Default for MatchConfig {
    fn default() -> Self {
        Self {
            max_matches: None,
            use_chirality: false,
            use_isotopes: true,
            uniquify: true,
            max_visit_budget: None,
        }
    }
}

/// Find all non-overlapping (injective) embeddings of `query` in `mol`.
///
/// Returns a `Vec` of mappings, each mapping a query atom index to a target
/// `AtomIdx`.  Each individual mapping is injective (no two query atoms map to
/// the same target atom), but the same target atom may appear in different
/// mappings.
pub fn find_matches(query: &QueryMolecule, mol: &Molecule) -> Vec<FxHashMap<usize, AtomIdx>> {
    find_matches_with_config(query, mol, &MatchConfig::default())
}

/// Like [`find_matches`] but with explicit configuration.
///
/// Use `config.max_matches = Some(n)` to cap the result count.
pub fn find_matches_with_config(
    query: &QueryMolecule,
    mol: &Molecule,
    config: &MatchConfig,
) -> Vec<FxHashMap<usize, AtomIdx>> {
    // Early-exit before the expensive SSSR computation.
    if query.atoms.is_empty() {
        return vec![];
    }
    if query.atoms.len() > mol.atom_count() {
        return vec![];
    }
    // Rings are derived lazily: most queries never evaluate a ring primitive.
    find_matches_impl(query, mol, None, config).0
}

/// Like [`find_matches`] but reuses a pre-computed [`RingSet`].
///
/// Use this when matching many patterns against the same molecule to avoid
/// recomputing the SSSR for each pattern:
///
/// ```ignore
/// use chematic_perception::find_sssr;
/// let rings = find_sssr(&mol);
/// for query in &queries {
///     let hits = find_matches_with_rings(query, &mol, &rings);
/// }
/// ```
pub fn find_matches_with_rings(
    query: &QueryMolecule,
    mol: &Molecule,
    rings: &RingSet,
) -> Vec<FxHashMap<usize, AtomIdx>> {
    find_matches_with_rings_and_config(query, mol, rings, &MatchConfig::default())
}

/// Like [`find_matches_with_config`] but reuses a pre-computed [`RingSet`].
///
/// **Silent-truncation note:** if `config.max_visit_budget` is set and gets
/// exhausted mid-search, this returns whatever partial result set it had
/// collected so far — which may be empty even when a match actually exists.
/// Callers that set a budget and need to tell "confirmed no match" apart from
/// "the search was cut off" must use
/// [`find_matches_with_rings_and_config_checked`] instead; folding the two
/// together into a plain empty `Vec` here is the documented behaviour of this
/// function (kept for the existing unbounded call sites), not a recommendation.
pub fn find_matches_with_rings_and_config(
    query: &QueryMolecule,
    mol: &Molecule,
    rings: &RingSet,
    config: &MatchConfig,
) -> Vec<FxHashMap<usize, AtomIdx>> {
    find_matches_with_rings_and_config_checked(query, mol, rings, config).0
}

/// Like [`find_matches_with_rings_and_config`], but also reports whether
/// `config.max_visit_budget` was exhausted before the search finished — see
/// [`MatchOutcome`] / [`has_match_bounded`] for the same distinction on an
/// existence-only search.
///
/// When the returned `bool` is `true`, the returned `Vec` is **not**
/// authoritative: more embeddings may exist beyond what was collected before
/// the cutoff, and an empty `Vec` does not mean no match exists. Callers must
/// not treat `(vec![], true)` the same as `(vec![], false)`.
pub fn find_matches_with_rings_and_config_checked(
    query: &QueryMolecule,
    mol: &Molecule,
    rings: &RingSet,
    config: &MatchConfig,
) -> (Vec<FxHashMap<usize, AtomIdx>>, bool) {
    find_matches_impl(query, mol, Some(rings), config)
}

fn find_matches_impl(
    query: &QueryMolecule,
    mol: &Molecule,
    rings: Option<&RingSet>,
    config: &MatchConfig,
) -> (Vec<FxHashMap<usize, AtomIdx>>, bool) {
    if query.atoms.is_empty() {
        return (vec![], false);
    }
    // A query with more heavy atoms than the target can never match (RDKit PR #9201).
    if query.atoms.len() > mol.atom_count() {
        return (vec![], false);
    }

    // Exact element screen (no embedding can exist); skipped under a visit
    // budget, whose exhaustion flag a real search could have set.
    if config.max_visit_budget.is_none() && !element_counts_allow_match(query, mol) {
        return (vec![], false);
    }
    let (mut results, budget_exhausted) =
        run_match_recursive(query, mol, rings, config, config.max_matches);

    // Deduplicate matches: keep only one mapping per unique set of target atoms.
    if config.uniquify {
        let mut seen = FxHashSet::default();
        results.retain(|m| {
            let mut key: Vec<u32> = m.values().map(|idx| idx.0).collect();
            key.sort_unstable();
            seen.insert(key)
        });
    }

    (results, budget_exhausted)
}

mod embedding_visitor;
pub(crate) use embedding_visitor::for_each_embedding_until;
pub use embedding_visitor::{for_each_embedding, has_at_least_distinct_embeddings};

mod prefilter;
mod set;
pub(crate) use prefilter::passes_size_and_element_screen;
use prefilter::{element_counts_allow_match, implied_atomic_number};
pub use prefilter::{element_presence, required_element_mask};
pub use set::{SmartsSet, SmartsSetError, SmartsSetStats};

/// Whether `query` has at least one embedding in `mol`.
///
/// Equivalent to `!find_matches_with_config(query, mol, &c).is_empty()` for
/// `c` = `config` with `max_matches: Some(1)` (so `max_matches` and
/// `uniquify` are ignored), but runs the existence-only search, which does
/// not materialize mappings. With a `max_visit_budget`, a search cut off by
/// the budget returns `false` exactly like the `find_matches` form.
pub fn has_match_with_config(query: &QueryMolecule, mol: &Molecule, config: &MatchConfig) -> bool {
    if query.atoms.is_empty() || query.atoms.len() > mol.atom_count() {
        return false;
    }
    // The most common existence queries (`[#6]`, `[#7]`, ...) need neither
    // VF2 state nor an evaluation context. This is an exact fast path: an
    // isolated atomic-number primitive has no bond, aromaticity, ring,
    // isotope or chirality semantics to evaluate.
    if query.atoms.len() == 1
        && query.bonds.is_empty()
        && let AtomQuery::Primitive(AtomPrimitive::AtomicNum(atomic_number)) = &query.atoms[0].query
    {
        return mol
            .atoms()
            .any(|(_, atom)| effective_atomic_number(atom) == *atomic_number);
    }
    // The element screen skips work a budgeted search would have counted, so
    // it is only used when no visit budget is configured.
    if config.max_visit_budget.is_none() && !element_counts_allow_match(query, mol) {
        return false;
    }
    exists_match(query, mol, None, config).0
}

/// Existence-only counterpart of [`run_match_recursive`] with `max = Some(1)`:
/// the same visiting order, pruning and visit-budget accounting, without the
/// result mappings. Returns `(found, budget_exhausted)`.
fn exists_match(
    query: &QueryMolecule,
    mol: &Molecule,
    rings: Option<&RingSet>,
    config: &MatchConfig,
) -> (bool, bool) {
    let ctx = EvalCtx {
        mol,
        rings_given: rings,
        rings_lazy: std::cell::OnceCell::new(),
        ring_atoms_lazy: std::cell::OnceCell::new(),
        hybridization_lazy: std::cell::OnceCell::new(),
        ez_facts_lazy: std::sync::OnceLock::new(),
        config,
        visit_budget: std::cell::Cell::new(config.max_visit_budget.unwrap_or(u64::MAX)),
        budget_exhausted: std::cell::Cell::new(false),
        min_ring_size_by_atom: std::cell::RefCell::new(None),
        cycle_atoms: std::cell::OnceCell::new(),
        prune_warmup: std::cell::Cell::new(0),
        plans: std::cell::RefCell::new(FxHashMap::default()),
        scratch: std::cell::RefCell::new(Vec::new()),
        props: std::cell::OnceCell::new(),
    };
    if let [atom] = query.atoms.as_slice()
        && query.bonds.is_empty()
        && config.max_visit_budget.is_none()
        && !config.use_chirality
    {
        let found = mol
            .atoms()
            .any(|(idx, _)| eval_atom_query(&atom.query, idx, &ctx));
        return (found, false);
    }
    let mut st = MapState::new(query, mol.atom_count(), None, &ctx);
    let found = has_match_recursive(query, &ctx, &mut st);
    (found, ctx.budget_exhausted.get())
}

/// Outcome of an existence-only VF2 search bounded by
/// `MatchConfig::max_visit_budget` — see [`has_match_bounded`].
///
/// The whole point of this type is that `BudgetExhausted` must never be
/// treated as `NotFound`: a cut-off search has not ruled anything out.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum MatchOutcome {
    /// At least one embedding was found.
    Found,
    /// The search explored the whole state space (within budget) and
    /// confirmed no embedding exists.
    NotFound,
    /// `max_visit_budget` was exhausted before the search could find a match
    /// or rule one out. A match may still exist — this is a distinct,
    /// explicit "unknown", not a negative.
    BudgetExhausted,
}

/// Existence-only VF2 search: stops at the first embedding instead of
/// enumerating, and returns a [`MatchOutcome`] that keeps "confirmed no
/// match" distinguishable from "the visit budget ran out before this could
/// be resolved".
///
/// Prefer this over `find_matches_with_rings_and_config(..).is_empty()`
/// whenever a caller only needs a yes/no per query (e.g. PAINS/Brenk
/// structural alerts: "does pattern X match at least once") *and* sets
/// `max_visit_budget` — the plain `is_empty()` check cannot tell a budget
/// cutoff apart from a genuine negative, silently turning a "don't know"
/// into "no alert".
pub fn has_match_bounded(
    query: &QueryMolecule,
    mol: &Molecule,
    rings: &RingSet,
    config: &MatchConfig,
) -> MatchOutcome {
    if query.atoms.is_empty() {
        return MatchOutcome::NotFound;
    }
    if query.atoms.len() > mol.atom_count() {
        return MatchOutcome::NotFound;
    }
    let (found, budget_exhausted) = exists_match(query, mol, Some(rings), config);
    if found {
        MatchOutcome::Found
    } else if budget_exhausted {
        MatchOutcome::BudgetExhausted
    } else {
        MatchOutcome::NotFound
    }
}

/// For every target atom, the index of the first query (in slice order) that
/// has at least one embedding with query atom 0 mapped to that atom.
///
/// This is the "first matching atom-type pattern wins" primitive used by
/// atom-typing schemes such as Wildman–Crippen. It is equivalent to running
/// an unbounded, non-uniquified [`find_matches`] for every query and taking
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

/// Shared driver behind [`find_matches_with_rings_and_config_checked`] and
/// [`has_match_bounded`]: builds the per-call [`EvalCtx`], runs
/// [`match_recursive`], and reports whether the visit budget was exhausted.
fn run_match_recursive(
    query: &QueryMolecule,
    mol: &Molecule,
    rings: Option<&RingSet>,
    config: &MatchConfig,
    max: Option<usize>,
) -> (Vec<FxHashMap<usize, AtomIdx>>, bool) {
    let ctx = EvalCtx {
        mol,
        rings_given: rings,
        rings_lazy: std::cell::OnceCell::new(),
        ring_atoms_lazy: std::cell::OnceCell::new(),
        hybridization_lazy: std::cell::OnceCell::new(),
        ez_facts_lazy: std::sync::OnceLock::new(),
        config,
        visit_budget: std::cell::Cell::new(config.max_visit_budget.unwrap_or(u64::MAX)),
        budget_exhausted: std::cell::Cell::new(false),
        min_ring_size_by_atom: std::cell::RefCell::new(None),
        cycle_atoms: std::cell::OnceCell::new(),
        prune_warmup: std::cell::Cell::new(0),
        plans: std::cell::RefCell::new(FxHashMap::default()),
        scratch: std::cell::RefCell::new(Vec::new()),
        props: std::cell::OnceCell::new(),
    };
    let mut mapping: FxHashMap<usize, AtomIdx> = FxHashMap::default();
    let mut results: Vec<FxHashMap<usize, AtomIdx>> = Vec::new();

    let mut st = MapState::new(query, mol.atom_count(), None, &ctx);
    match_recursive(query, &ctx, &mut mapping, &mut st, &mut results, max);

    (results, ctx.budget_exhausted.get())
}

// ---------------------------------------------------------------------------
// Recursive VF2 search
// ---------------------------------------------------------------------------

/// Select the next query atom with the strongest currently usable constraints.
///
/// A plain lowest-index walk is correct, but it can defer a highly connected
/// query atom until after a large symmetric region has already been explored.
/// Prefer atoms adjacent to the current partial mapping, then higher query
/// degree.  The final tie-break is the lowest index, so traversal remains
/// deterministic.  This is only an ordering change: every candidate is still
/// enumerated and the returned mappings retain their original query indices.
fn next_unmapped_by(mapped: &[bool], query: &QueryMolecule) -> usize {
    (0..query.atoms.len())
        .filter(|&i| !mapped[i])
        .max_by_key(|&i| {
            let mapped_neighbors = query.adj[i]
                .iter()
                .filter(|&&(_, neighbor)| mapped[neighbor])
                .count();
            // Reverse the index tie-break without requiring a second sort.
            (mapped_neighbors, query.adj[i].len(), usize::MAX - i)
        })
        .unwrap() // safe: caller guarantees mapping.len() < query.atoms.len()
}

fn match_recursive(
    query: &QueryMolecule,
    ctx: &EvalCtx<'_>,
    mapping: &mut FxHashMap<usize, AtomIdx>,
    st: &mut MapState,
    results: &mut Vec<FxHashMap<usize, AtomIdx>>,
    max: Option<usize>,
) {
    // Early exit if the result cap has been reached.
    if max.is_some_and(|m| results.len() >= m) {
        return;
    }

    // Decrement shared visit budget; stop if exhausted.
    let remaining = ctx.visit_budget.get();
    if remaining == 0 {
        ctx.budget_exhausted.set(true);
        return;
    }
    ctx.visit_budget.set(remaining - 1);

    // Base case: all query atoms have been mapped.
    if mapping.len() == query.atoms.len() {
        if mapped_chirality_compatible(query, &st.q2t, ctx) {
            results.push(mapping.clone());
        }
        return;
    }

    // Pick the most constrained unmapped query atom.
    let q_next = st.info.plan[st.count];

    // Try each target atom as a candidate for q_next (ascending index order;
    // see `Candidates` for the adjacency restriction).
    let candidates = Candidates::new(q_next, st, query, ctx);
    for t in candidates.iter() {
        if max.is_some_and(|m| results.len() >= m) {
            break;
        }
        let t_idx = AtomIdx(t);

        // 1. Injectivity: target atom must not already be mapped.
        if st.used[t as usize] {
            continue;
        }
        if st.info.implied[q_next]
            .is_some_and(|z| effective_atomic_number(ctx.mol.atom(t_idx)) != z)
        {
            continue;
        }
        // Exact cycle pruning. Restricted to queries of at most 7 atoms: the
        // result maps are clones of `mapping`, whose layout must not depend
        // on which dead branches were explored. With at most 7 keys the table
        // never exceeds 8 buckets, so a removal always leaves an EMPTY slot
        // (never a tombstone) on every hashbrown group width, and the layout
        // is a function of the (fixed) key insertion sequence alone.
        if query.atoms.len() <= 7
            && (ctx.prunes_low_degree(st, q_next, t_idx)
                || ctx.prunes_acyclic_target(query, st, q_next, t_idx))
        {
            continue;
        }

        // 2. Atom query must match.
        if !eval_atom_query(&query.atoms[q_next].query, t_idx, ctx) {
            continue;
        }

        // 3. Bond constraints from already-mapped neighbours of q_next.
        if !bonds_compatible(q_next, t_idx, st, query, ctx) {
            continue;
        }

        // Extend the mapping and recurse.
        mapping.insert(q_next, t_idx);
        st.set(q_next, t_idx);
        match_recursive(query, ctx, mapping, st, results, max);
        st.unset(q_next, t_idx);
        mapping.remove(&q_next);
    }
}

/// Candidate target atoms for query atom `q`, in ascending index order.
///
/// Historically every target atom was tried and non-adjacent ones were
/// rejected by [`bonds_compatible`] (the target must be bonded to the image of
/// each mapped query neighbour). When `q` already has a mapped neighbour, only
/// the neighbours of that neighbour's image can pass, so enumerating exactly
/// those — sorted ascending — yields the same accepted candidates in the same
/// order, and therefore identical mappings, result order and map histories.
///
/// With a configured `max_visit_budget` the historical full scan is kept:
/// atom predicates containing recursive SMARTS consume budget, and skipping
/// them would change where a bounded search is cut off.
/// Array mirror of the partial mapping used for O(1) lookups during the
/// search. The `FxHashMap` mapping is still updated with exactly the same
/// insert/remove sequence (its clones are the public results), so result
/// contents *and* map iteration order are unchanged.
struct MapState {
    q2t: Vec<u32>,
    used: Vec<bool>,
    count: usize,
    info: std::sync::Arc<PlanInfo>,
}

/// Per-(query, seed) search plan; depends only on the query, so it is built
/// once per [`EvalCtx`] and shared by every search of that query (recursive
/// SMARTS sub-queries are searched once per anchor atom).
struct PlanInfo {
    /// `plan[d]` is the query atom extended at depth `d`. `next_unmapped`
    /// depends only on *which* query atoms are mapped — never on their
    /// targets — so the visiting order is a fixed sequence per search and can
    /// be computed once instead of at every search state.
    plan: Vec<usize>,
    /// For `plan[d]`, the first already-mapped query neighbour in adjacency
    /// order (the adjacency anchor used by `Candidates`), if any.
    plan_anchor: Vec<Option<usize>>,
    /// Query atoms lying on a cycle of the query graph (empty when the query
    /// is acyclic). Such an atom can only map onto a target atom that lies on
    /// a cycle, since an embedding maps query cycles onto target cycles.
    q_cyclic: std::sync::OnceLock<Vec<bool>>,
    /// Atomic number every target of query atom `q` must have
    /// ([`implied_atomic_number`]); a cheap pre-filter before the full atom
    /// query, which would reject any other element anyway.
    implied: Vec<Option<u8>>,
    /// Query-graph degree of each query atom. An embedding maps the query
    /// bonds of `q` onto distinct target bonds of its image, so a target atom
    /// with fewer neighbours can never complete one (exact pruning).
    qdeg: Vec<u32>,
    /// `(mask, value, complete)` label of each query atom (see
    /// `set::atom_label`): a target atom can match only when
    /// `props & mask == value`, and when `complete` that test *is* the atom
    /// query. Only read when the context carries target `props`, so it is
    /// built on first use: per-pair matching builds a plan per call and
    /// never reads it.
    label: std::sync::OnceLock<Vec<(u64, u64, bool)>>,
}

impl PlanInfo {
    fn build(query: &QueryMolecule, seed: Option<usize>) -> Self {
        let n = query.atoms.len();
        let mut plan = Vec::with_capacity(n);
        let mut plan_anchor = Vec::with_capacity(n);
        // Simulate the dynamic selection on a scratch "mapped" mask.
        let mut mapped = vec![false; n];
        if let Some(q0) = seed {
            mapped[q0] = true;
            plan.push(q0);
            plan_anchor.push(None);
        }
        // Mapped-neighbour counts maintained incrementally; the selection key
        // is exactly `next_unmapped_by`'s.
        let mut mapped_nb = vec![0usize; n];
        if let Some(q0) = seed {
            for &(_, nb) in &query.adj[q0] {
                mapped_nb[nb] += 1;
            }
        }
        while plan.len() < n {
            let q = (0..n)
                .filter(|&i| !mapped[i])
                .max_by_key(|&i| (mapped_nb[i], query.adj[i].len(), usize::MAX - i))
                .expect("an unmapped query atom remains");
            debug_assert_eq!(q, next_unmapped_by(&mapped, query));
            for &(_, nb) in &query.adj[q] {
                mapped_nb[nb] += 1;
            }
            plan_anchor.push(
                query.adj[q]
                    .iter()
                    .find(|&&(_, q_nb)| mapped[q_nb])
                    .map(|&(_, q_nb)| q_nb),
            );
            plan.push(q);
            mapped[q] = true;
        }
        PlanInfo {
            plan,
            plan_anchor,
            q_cyclic: std::sync::OnceLock::new(),
            implied: query
                .atoms
                .iter()
                .map(|a| implied_atomic_number(&a.query))
                .collect(),
            qdeg: query.adj.iter().map(|a| a.len() as u32).collect(),
            label: std::sync::OnceLock::new(),
        }
    }
}

const UNMAPPED: u32 = u32::MAX;

/// Ring-atom candidate checks a search performs before it computes the
/// target's cycle flags for exact pruning (see `prunes_acyclic_target`).
const PRUNE_WARMUP_CHECKS: u32 = 256;

/// Flags for query atoms that lie on a cycle of the query graph (an endpoint
/// of a non-bridge bond); empty for acyclic queries. Linear-time bridge
/// search (Tarjan low-link, iterative).
fn query_cyclic_atoms(query: &QueryMolecule) -> Vec<bool> {
    let n = query.atoms.len();
    const UNSEEN: usize = usize::MAX;
    let mut disc = vec![UNSEEN; n];
    let mut low = vec![0usize; n];
    let mut cyclic = vec![false; n];
    let mut any = false;
    let mut time = 0usize;
    // (atom, parent bond, next adjacency offset)
    let mut stack: Vec<(usize, usize, usize)> = Vec::new();
    for root in 0..n {
        if disc[root] != UNSEEN {
            continue;
        }
        disc[root] = time;
        low[root] = time;
        time += 1;
        stack.push((root, usize::MAX, 0));
        while let Some(&mut (a, parent_bond, ref mut next)) = stack.last_mut() {
            if let Some(&(b_idx, b)) = query.adj[a].get(*next) {
                *next += 1;
                if b_idx == parent_bond {
                    continue;
                }
                if disc[b] == UNSEEN {
                    disc[b] = time;
                    low[b] = time;
                    time += 1;
                    stack.push((b, b_idx, 0));
                } else {
                    low[a] = low[a].min(disc[b]);
                    // A back edge closes a cycle through both endpoints.
                    cyclic[a] = true;
                    cyclic[b] = true;
                    any = true;
                }
                continue;
            }
            stack.pop();
            if let Some(&(parent, _, _)) = stack.last() {
                low[parent] = low[parent].min(low[a]);
                if low[a] <= disc[parent] {
                    // Tree edge parent-a is not a bridge.
                    cyclic[parent] = true;
                    cyclic[a] = true;
                    any = true;
                }
            }
        }
    }
    if any { cyclic } else { Vec::new() }
}

impl MapState {
    fn new(
        query: &QueryMolecule,
        target_len: usize,
        seed: Option<usize>,
        ctx: &EvalCtx<'_>,
    ) -> Self {
        let n = query.atoms.len();
        let (q2t, used) = ctx.scratch.borrow_mut().pop().unwrap_or_default();
        let mut st = Self {
            q2t,
            used,
            count: 0,
            info: ctx.plan_info(query, seed),
        };
        st.q2t.clear();
        st.q2t.resize(n, UNMAPPED);
        st.used.clear();
        st.used.resize(target_len, false);
        st
    }

    /// Like [`MapState::new`] for an unseeded search, with a plan the caller
    /// already built (compiled pattern sets keep one per pattern).
    fn with_plan(
        query: &QueryMolecule,
        target_len: usize,
        info: std::sync::Arc<PlanInfo>,
        ctx: &EvalCtx<'_>,
    ) -> Self {
        let n = query.atoms.len();
        let (mut q2t, mut used) = ctx.scratch.borrow_mut().pop().unwrap_or_default();
        q2t.clear();
        q2t.resize(n, UNMAPPED);
        used.clear();
        used.resize(target_len, false);
        Self {
            q2t,
            used,
            count: 0,
            info,
        }
    }

    /// Return the scratch buffers to `ctx` for reuse by later searches.
    fn recycle(self, ctx: &EvalCtx<'_>) {
        ctx.scratch.borrow_mut().push((self.q2t, self.used));
    }
    #[inline]
    fn get(&self, q: usize) -> Option<AtomIdx> {
        let t = self.q2t[q];
        (t != UNMAPPED).then_some(AtomIdx(t))
    }
    #[inline]
    fn set(&mut self, q: usize, t: AtomIdx) {
        self.q2t[q] = t.0;
        self.used[t.0 as usize] = true;
        self.count += 1;
    }
    #[inline]
    fn unset(&mut self, q: usize, t: AtomIdx) {
        self.q2t[q] = UNMAPPED;
        self.used[t.0 as usize] = false;
        self.count -= 1;
    }
}

enum Candidates {
    All(u32),
    Few { buf: [u32; 12], len: usize },
}

impl Candidates {
    fn new(q: usize, st: &MapState, query: &QueryMolecule, ctx: &EvalCtx<'_>) -> Self {
        let all = Candidates::All(ctx.mol.atom_count() as u32);
        if ctx.config.max_visit_budget.is_some() {
            return all;
        }
        debug_assert_eq!(st.info.plan[st.count], q);
        let _ = query;
        let Some(anchor) = st.info.plan_anchor[st.count].and_then(|q_nb| st.get(q_nb)) else {
            return all;
        };
        let mut buf = [0u32; 12];
        let mut len = 0usize;
        for (nb, _) in ctx.mol.neighbors(anchor) {
            if len == buf.len() {
                return all; // unusually high degree: fall back, still correct
            }
            buf[len] = nb.0;
            len += 1;
        }
        buf[..len].sort_unstable();
        Candidates::Few { buf, len }
    }

    fn iter(&self) -> impl Iterator<Item = u32> + '_ {
        let (range, slice): (std::ops::Range<u32>, &[u32]) = match self {
            Candidates::All(n) => (0..*n, &[]),
            Candidates::Few { buf, len } => (0..0, &buf[..*len]),
        };
        range.chain(slice.iter().copied())
    }
}

// ---------------------------------------------------------------------------
// Bond compatibility check
// ---------------------------------------------------------------------------

/// For every already-mapped query neighbour of `q`, verify that the
/// corresponding target atoms are bonded and satisfy the query bond condition.
fn bonds_compatible(
    q: usize,
    t: AtomIdx,
    st: &MapState,
    query: &QueryMolecule,
    ctx: &EvalCtx<'_>,
) -> bool {
    for &(bond_idx, q_nb) in &query.adj[q] {
        // Only check neighbours that are already mapped.
        if let Some(t_nb) = st.get(q_nb) {
            // The target must have a bond between t and t_nb.
            match ctx.mol.bond_between(t, t_nb) {
                None => return false,
                Some((_bidx, bond_entry)) => {
                    let qbond = &query.bonds[bond_idx];
                    // Whether the target bond runs in the query bond's own
                    // atom1 -> atom2 direction (dative `->` / `<-`).
                    let image_of_atom1 = if qbond.atom1 == q { t } else { t_nb };
                    let forward = bond_entry.atom1 == image_of_atom1;
                    if !eval_bond_query(&qbond.query, bond_entry.order, t, t_nb, forward, ctx) {
                        return false;
                    }
                }
            }
        }
    }
    true
}

fn eval_atom_query(q: &AtomQuery, idx: AtomIdx, ctx: &EvalCtx<'_>) -> bool {
    if ctx.config.use_chirality {
        // Defer exact @/@@ parity until the mapping is complete.
        return crate::match_chirality::candidate_query_result(q, |primitive| {
            eval_atom_primitive(primitive, idx, ctx)
        })
        .unwrap_or(true);
    }
    match q {
        AtomQuery::Primitive(p) => eval_atom_primitive(p, idx, ctx),
        AtomQuery::And(a, b) => eval_atom_query(a, idx, ctx) && eval_atom_query(b, idx, ctx),
        AtomQuery::Or(a, b) => eval_atom_query(a, idx, ctx) || eval_atom_query(b, idx, ctx),
        AtomQuery::Not(a) => !eval_atom_query(a, idx, ctx),
    }
}

pub(crate) fn effective_atomic_number(atom: &chematic_core::Atom) -> u8 {
    // A target `*` carries a placeholder element but has atomic number zero.
    if atom.wildcard {
        0
    } else {
        atom.element.atomic_number()
    }
}

fn eval_atom_primitive(p: &AtomPrimitive, idx: AtomIdx, ctx: &EvalCtx<'_>) -> bool {
    let atom = ctx.mol.atom(idx);
    match p {
        AtomPrimitive::AtomicNum(n) => effective_atomic_number(atom) == *n,
        AtomPrimitive::Symbol(s) => !atom.wildcard && atom.element.symbol() == s.as_str(),
        AtomPrimitive::Aromatic(a) => atom.aromatic == *a,
        AtomPrimitive::Charge(c) => atom.charge == *c,
        AtomPrimitive::HCount(h) => eval_hcount(idx, ctx, *h),
        AtomPrimitive::ImplicitHCount(h) => implicit_hcount(ctx.mol, idx) == *h,
        AtomPrimitive::Degree(d) => ctx.mol.neighbors(idx).count() as u8 == *d,
        AtomPrimitive::RingMembership(r) => ctx.in_any_ring(idx) == *r,
        AtomPrimitive::RingSize(n) => ctx
            .rings()
            .rings()
            .iter()
            .any(|ring| ring.len() == *n as usize && ring.contains(&idx)),
        AtomPrimitive::MinRingSize(n) => ctx.min_ring_size(idx) == Some(*n),
        AtomPrimitive::Wildcard => true,
        AtomPrimitive::Recursive(sub_query) => has_match_anchored(sub_query, idx, ctx),
        AtomPrimitive::Valence(v) => eval_valence(idx, ctx, *v),
        AtomPrimitive::RingBondCount(x) => eval_ring_bond_count(idx, ctx, *x),
        AtomPrimitive::TotalConnectivity(x) => {
            ctx.mol.neighbors(idx).count() as u8 + implicit_hcount(ctx.mol, idx) == *x
        }
        AtomPrimitive::RingCount(n) => {
            ctx.rings()
                .rings()
                .iter()
                .filter(|r| r.contains(&idx))
                .count() as u8
                == *n
        }
        AtomPrimitive::Hybridization(h) => eval_hybridization(idx, ctx, *h),
        // An unlabelled atom has isotope 0, as in RDKit (`[0C]` matches it).
        AtomPrimitive::Isotope(mass) => {
            !ctx.config.use_isotopes || ctx.mol.atom(idx).isotope.unwrap_or(0) == *mass
        }
        AtomPrimitive::Chirality(kind) => eval_chirality(idx, ctx, *kind),
        AtomPrimitive::HeteroNeighborCount(n) => {
            hetero_neighbor_count(ctx.mol, idx, false) == usize::from(*n)
        }
        AtomPrimitive::AliphaticHeteroNeighborCount(n) => {
            hetero_neighbor_count(ctx.mol, idx, true) == usize::from(*n)
        }
        AtomPrimitive::HeavyDegree(n) => {
            ctx.mol
                .neighbors(idx)
                .filter(|(nb, _)| ctx.mol.atom(*nb).element.atomic_number() != 1)
                .count()
                == usize::from(*n)
        }
    }
}

/// Heteroatom neighbours (not C, not H) of `idx`, only non-aromatic ones
/// when `aliphatic_only` — RDKit's `z` / `Z` SMARTS extensions.
pub(crate) fn hetero_neighbor_count(
    mol: &chematic_core::Molecule,
    idx: AtomIdx,
    aliphatic_only: bool,
) -> usize {
    mol.neighbors(idx)
        .filter(|(nb, _)| {
            let a = mol.atom(*nb);
            let hetero = !a.wildcard && !matches!(a.element.atomic_number(), 1 | 6);
            let counted = !aliphatic_only || !a.aromatic;
            hetero && counted
        })
        .count()
}

/// Total H count (explicit H neighbors + implicit H) for HCount primitive.
fn eval_hcount(idx: AtomIdx, ctx: &EvalCtx<'_>, h: u8) -> bool {
    smarts_total_hcount(ctx.mol, idx) == h
}

pub(crate) fn smarts_total_hcount(mol: &Molecule, idx: AtomIdx) -> u8 {
    let explicit_h = mol
        .neighbors(idx)
        .filter(|(nb, _)| mol.atom(*nb).element.atomic_number() == 1)
        .count() as u8;
    let atom = mol.atom(idx);
    let bracket_h = if atom.wildcard {
        atom.hydrogen_count.unwrap_or(0)
    } else {
        implicit_hcount(mol, idx)
    };
    explicit_h + bracket_h
}

/// Total valence (bond order sum + implicit H) for Valence primitive.
fn eval_valence(idx: AtomIdx, ctx: &EvalCtx<'_>, v: u8) -> bool {
    smarts_total_valence(ctx.mol, idx) == v
}

/// Daylight/RDKit total valence: bond orders of the Kekulé form plus all
/// hydrogens, so benzene carbon is `v4` and pyrrole nitrogen `v3`. When the
/// aromatic system cannot be kekulized an aromatic bond counts 1.
pub(crate) fn total_valence(mol: &Molecule, idx: AtomIdx) -> u8 {
    total_valence_with(mol, idx, false)
}

/// [`total_valence`] as SMARTS `v` reads it (`Atom::getTotalValence`):
/// a dative bond counts for its acceptor only (`getValenceContrib`).
pub(crate) fn smarts_total_valence(mol: &Molecule, idx: AtomIdx) -> u8 {
    total_valence_with(mol, idx, true)
}

fn total_valence_with(mol: &Molecule, idx: AtomIdx, dative_acceptor_only: bool) -> u8 {
    let has_aromatic = mol
        .neighbors(idx)
        .any(|(_, bid)| mol.bond(bid).order == BondOrder::Aromatic);
    let kekule = has_aromatic.then(|| {
        mol.derived(
            chematic_core::derived_cache::DerivedSlot::KekuleOrders,
            || chematic_core::kekulize(mol).ok(),
        )
    });
    let bond_sum: u8 = mol
        .neighbors(idx)
        .map(|(_, bid)| {
            let order = mol.bond(bid).order;
            if dative_acceptor_only && order == BondOrder::Dative {
                return u8::from(mol.bond(bid).atom1 != idx);
            }
            let order = match (&kekule, order) {
                (Some(k), BondOrder::Aromatic) => k
                    .as_ref()
                    .as_ref()
                    .and_then(|map| map.get(&bid).copied())
                    .unwrap_or(order),
                _ => order,
            };
            bond_order_int(order)
        })
        .sum();
    bond_sum + implicit_hcount(mol, idx)
}

/// Ring bond count: bonds where both endpoints share at least one SSSR ring.
fn eval_ring_bond_count(idx: AtomIdx, ctx: &EvalCtx<'_>, x: u8) -> bool {
    let count = ctx
        .mol
        .neighbors(idx)
        .filter(|(nb, _)| {
            ctx.rings()
                .rings()
                .iter()
                .any(|ring| ring.contains(&idx) && ring.contains(nb))
        })
        .count() as u8;
    count == x
}

/// Inferred hybridization: aromatic→sp2, triple→sp, double→sp2, else→sp3.
/// RDKit's hybridization (`^n`), see [`crate::hybridization`].
fn eval_hybridization(idx: AtomIdx, ctx: &EvalCtx<'_>, h: u8) -> bool {
    let lazy = ctx
        .hybridization_lazy
        .get_or_init(|| crate::hybridization::lazy_facts(ctx.mol));
    crate::hybridization::hybridization_from(ctx.mol, lazy, idx) == Some(h)
}

fn eval_chirality(idx: AtomIdx, ctx: &EvalCtx<'_>, _kind: u8) -> bool {
    use chematic_core::Chirality;
    !ctx.config.use_chirality || ctx.mol.atom(idx).chirality != Chirality::None
}

fn mapped_chirality_compatible(query: &QueryMolecule, mapping: &[u32], ctx: &EvalCtx<'_>) -> bool {
    crate::match_chirality::mapped_chirality_compatible(
        query,
        mapping,
        ctx.mol,
        ctx.config.use_chirality,
        &ctx.ez_facts_lazy,
        |primitive, target| eval_atom_primitive(primitive, target, ctx),
    )
}

// ---------------------------------------------------------------------------
// Anchored match helpers (for recursive SMARTS)
// ---------------------------------------------------------------------------

/// Returns `true` if there exists at least one embedding of `query` in `ctx.mol`
/// with query atom 0 forced to map to `anchor`.
fn has_match_anchored(query: &QueryMolecule, anchor: AtomIdx, ctx: &EvalCtx<'_>) -> bool {
    if query.atoms.is_empty() {
        return false;
    }
    if query.atoms.len() > ctx.mol.atom_count() {
        return false;
    }
    // Quick check: anchor must satisfy the first query atom.
    if !eval_atom_query(&query.atoms[0].query, anchor, ctx) {
        return false;
    }
    // Seed the mapping with query atom 0 → anchor.
    // Single-atom query — the anchor already satisfies it.
    if query.atoms.len() == 1 {
        return true;
    }
    let mut st = MapState::new(query, ctx.mol.atom_count(), Some(0), ctx);
    if ctx.prunes_acyclic_target(query, &st, 0, anchor) {
        st.recycle(ctx);
        return false;
    }
    st.set(0, anchor);
    let found = has_match_recursive(query, ctx, &mut st);
    st.recycle(ctx);
    found
}

/// Depth-first search for a complete embedding, starting from a partial
/// `mapping`.  Returns as soon as the first complete match is found.
fn has_match_recursive(query: &QueryMolecule, ctx: &EvalCtx<'_>, st: &mut MapState) -> bool {
    // Decrement shared visit budget; stop if exhausted (may produce false negatives
    // — only enabled when max_visit_budget is explicitly set).
    let remaining = ctx.visit_budget.get();
    if remaining == 0 {
        ctx.budget_exhausted.set(true);
        return false;
    }
    ctx.visit_budget.set(remaining - 1);

    // Base case: all query atoms mapped.
    if st.count == query.atoms.len() {
        return mapped_chirality_compatible(query, &st.q2t, ctx);
    }

    // Pick the most constrained unmapped query atom.
    let q_next = st.info.plan[st.count];

    let candidates = Candidates::new(q_next, st, query, ctx);
    for t in candidates.iter() {
        let t_idx = AtomIdx(t);
        if st.used[t as usize] {
            continue;
        }
        let label_decides = match ctx.props.get() {
            Some(props) => {
                let (mask, value, complete) = st.info.label.get_or_init(|| {
                    query
                        .atoms
                        .iter()
                        .map(|a| set::atom_label(&a.query))
                        .collect()
                })[q_next];
                if props[t as usize] & mask != value {
                    continue;
                }
                complete
            }
            None => {
                if st.info.implied[q_next]
                    .is_some_and(|z| effective_atomic_number(ctx.mol.atom(t_idx)) != z)
                {
                    continue;
                }
                false
            }
        };
        if ctx.prunes_low_degree(st, q_next, t_idx)
            || ctx.prunes_acyclic_target(query, st, q_next, t_idx)
        {
            continue;
        }
        if !label_decides && !eval_atom_query(&query.atoms[q_next].query, t_idx, ctx) {
            continue;
        }
        if !bonds_compatible(q_next, t_idx, st, query, ctx) {
            continue;
        }
        st.set(q_next, t_idx);
        if has_match_recursive(query, ctx, st) {
            st.unset(q_next, t_idx);
            return true;
        }
        st.unset(q_next, t_idx);
    }
    false
}

// ---------------------------------------------------------------------------
// Bond query evaluation
// ---------------------------------------------------------------------------

fn eval_bond_query(
    q: &BondQuery,
    order: BondOrder,
    a: AtomIdx,
    b: AtomIdx,
    forward: bool,
    ctx: &EvalCtx<'_>,
) -> bool {
    match q {
        BondQuery::Primitive(p) => eval_bond_primitive(p, order, a, b, forward, ctx),
        BondQuery::And(x, y) => {
            eval_bond_query(x, order, a, b, forward, ctx)
                && eval_bond_query(y, order, a, b, forward, ctx)
        }
        BondQuery::Or(x, y) => {
            eval_bond_query(x, order, a, b, forward, ctx)
                || eval_bond_query(y, order, a, b, forward, ctx)
        }
        BondQuery::Not(x) => !eval_bond_query(x, order, a, b, forward, ctx),
        // Unspecified bond (`CC` in SMARTS): Daylight/RDKit semantics are
        // "single or aromatic", not "any" — `C#C` or `N=N` must not match `CC`/`NN`.
        BondQuery::Any => matches!(
            order,
            BondOrder::Single
                | BondOrder::Up
                | BondOrder::Down
                | BondOrder::Aromatic
                | BondOrder::QuerySingleOrAromatic
        ),
    }
}

/// Convert a `BondOrder` to its integer contribution for valence-style sums.
///
/// Stereo bonds (Up/Down) are treated as single. Aromatic bonds are counted
/// as 1 (SMARTS valence convention).
fn bond_order_int(order: BondOrder) -> u8 {
    match order {
        BondOrder::Zero => 0,
        BondOrder::Single
        | BondOrder::Up
        | BondOrder::Down
        | BondOrder::Aromatic
        | BondOrder::Dative
        | BondOrder::QueryAny
        | BondOrder::QuerySingleOrDouble
        | BondOrder::QuerySingleOrAromatic
        | BondOrder::QueryDoubleOrAromatic => 1,
        BondOrder::Double => 2,
        BondOrder::Triple => 3,
        BondOrder::Quadruple => 4,
    }
}

fn eval_bond_primitive(
    p: &BondPrimitive,
    order: BondOrder,
    a: AtomIdx,
    b: AtomIdx,
    forward: bool,
    ctx: &EvalCtx<'_>,
) -> bool {
    match p {
        BondPrimitive::Single => {
            matches!(
                order,
                BondOrder::Single
                    | BondOrder::Up
                    | BondOrder::Down
                    | BondOrder::QuerySingleOrDouble
                    | BondOrder::QuerySingleOrAromatic
            )
        }
        BondPrimitive::Double => matches!(
            order,
            BondOrder::Double | BondOrder::QuerySingleOrDouble | BondOrder::QueryDoubleOrAromatic
        ),
        BondPrimitive::Triple => matches!(order, BondOrder::Triple),
        BondPrimitive::Quadruple => matches!(order, BondOrder::Quadruple),
        BondPrimitive::Aromatic => matches!(
            order,
            BondOrder::Aromatic
                | BondOrder::QuerySingleOrAromatic
                | BondOrder::QueryDoubleOrAromatic
        ),
        BondPrimitive::Any => true,
        BondPrimitive::Ring => {
            // A bond is a "ring bond" if both its endpoints share at least one
            // common ring. A dative bond never is: ring perception skips it
            // (as RDKit's does), even when both ends lie on other rings.
            order != BondOrder::Dative
                && ctx
                    .rings()
                    .rings()
                    .iter()
                    .any(|ring| ring.contains(&a) && ring.contains(&b))
        }
        // `/` and `\\` match a single or aromatic bond without constraining
        // cis/trans, as in RDKit (which ignores bond stereo when matching):
        // `C/C` matches ethane, and the answer for `F/C=C/F` does not depend
        // on how the target was written.
        BondPrimitive::Up | BondPrimitive::Down => matches!(
            order,
            BondOrder::Single
                | BondOrder::Up
                | BondOrder::Down
                | BondOrder::Aromatic
                | BondOrder::QuerySingleOrDouble
                | BondOrder::QuerySingleOrAromatic
        ),
        // Dative bond: the target's donor (its `atom1`) is the image of the
        // query bond's atom1 for `->`, of its atom2 for `<-`.
        BondPrimitive::DativeForward => order == BondOrder::Dative && forward,
        BondPrimitive::DativeBackward => order == BondOrder::Dative && !forward,
    }
}

// ---------------------------------------------------------------------------
// Tests
// ---------------------------------------------------------------------------

#[cfg(test)]
mod tests;
