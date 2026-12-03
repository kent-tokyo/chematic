//! Opt-in RDKit-parity SMARTS matching mode.
//!
//! This module deliberately retains its own VF2 control flow so RDKit ring
//! semantics stay isolated from the default matcher. The parity-aware final
//! tetrahedral check is shared with [`crate::match_vf2`] so recursive SMARTS
//! chirality cannot drift between the two modes. The evaluator otherwise
//! diverges from `match_vf2.rs` for `AtomPrimitive::RingCount`
//! (`[RN]`) and `AtomPrimitive::RingSize` (`[kN]`). See
//! [`crate::rdkit_ring_model`] for the ring-count model. Ring-size membership
//! uses a separately bounded symmetrized-SSSR selection. The narrow
//! Fe--[C-] cleanup below also makes `[xN]` and ring-bond `@`/`!@` exclude
//! a converted dative bond. Other ring primitives retain the plain-SSSR
//! formula from `match_vf2.rs`.
//!
//! Other atom and bond primitives, recursive-SMARTS anchoring, and the
//! visit-budget/`MatchOutcome` contract remain behaviorally aligned with the
//! default matcher.

use std::sync::OnceLock;

use rustc_hash::{FxHashMap, FxHashSet};

use chematic_core::{AtomIdx, BondIdx, BondOrder, Element, Molecule, implicit_hcount};
use chematic_perception::{RingSet, SymmetrizedSssrStatus};

use crate::match_vf2::{
    MatchConfig, MatchOutcome, hetero_neighbor_count, mapped_chirality_primitive_with_map,
};
use crate::query::{AtomPrimitive, AtomQuery, BondPrimitive, BondQuery, QueryMolecule};
use crate::rdkit_ring_model::{
    RdkitParityError, RdkitParityRingModel, RdkitRingModelBudget, build_rdkit_parity_ring_model,
    build_shared_symmetrized_ring_model,
};

/// Configuration for [`find_matches_rdkit_parity`] / [`has_match_rdkit_parity_bounded`].
#[derive(Debug, Clone, Default)]
pub struct RdkitParityConfig {
    /// Everything [`MatchConfig`] already covers (chirality/isotope
    /// enforcement, `max_matches`, `uniquify`, VF2 `max_visit_budget`) —
    /// unaffected by, and orthogonal to, this mode's ring-count model.
    pub base: MatchConfig,
    /// Resource bound on the RDKit-parity ring-count and ring-size candidate
    /// searches. See [`RdkitRingModelBudget`].
    pub ring_model_budget: RdkitRingModelBudget,
    /// When `true`, the target molecule is re-perceived with
    /// `chematic_perception::apply_aromaticity_rdkit_parity_experimental`
    /// before matching (addresses the bridgehead-N ring-fusion
    /// over-aromatization residual named "SMARTS-A0" in
    /// `docs/rdkit_compat.md`). **Default `false`** and deliberately kept
    /// as a separate flag from the ring-count model above: conflating the
    /// two would make any mismatch unattributable to either mechanism. On
    /// failure (a known limitation of that engine on a small class of
    /// bridgehead-heteroatom-fused rings), the whole call returns
    /// `Err(RdkitParityError::Aromaticity(..))` — never a silent fallback
    /// to the default Hückel engine's flags.
    pub use_rdkit_parity_aromaticity: bool,
    /// Use perception's alternate bounded symmetrized-SSSR selector for
    /// `[RN]` queries. This is an experimental comparison lane; the default
    /// remains the SMARTS-specific selector because the two models differ on
    /// bridged-cage fixtures.
    pub use_shared_symmetrized_sssr: bool,
    /// Which ring list `[R<n>]` counts rings in. The default is RDKit
    /// 2026.03's symmetrized SSSR (exact, order-dependent ring list where
    /// it depends on atom order; `ring_model_ambiguous` only where that
    /// port declines);
    /// [`RdkitRingCountModel::RelevantCycles`] is RDKit 2026.09.1's.
    pub ring_count_model: RdkitRingCountModel,
}

/// The ring list behind `[R<n>]` in [`find_matches_rdkit_parity`].
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub enum RdkitRingCountModel {
    /// RDKit 2026.03: its symmetrized SSSR. Where that list depends on atom
    /// order (two or more aromatic cations with replacement rings) the
    /// rings are counted over the exact port of RDKit's order-dependent
    /// ring list (`chematic_perception::rdkit_sssr_ring_order`) for the
    /// molecule in its given atom order, as RDKit does; only where that
    /// port declines does the call refuse with
    /// [`RdkitParityError::RingModelAmbiguous`].
    #[default]
    SymmetrizedSssr,
    /// RDKit 2026.09.1: every relevant cycle (the union of all minimum cycle
    /// bases, `chematic_perception::relevant_cycles`). Independent of atom
    /// order, so nothing is refused as ambiguous; more relevant cycles than
    /// [`RdkitRingModelBudget::max_candidates`] is
    /// [`RdkitParityError::RingModelBudgetExceeded`].
    RelevantCycles,
}

/// Find all non-overlapping (injective) embeddings of `query` in `mol` using
/// the opt-in RDKit-parity ring models for `[RN]` and `[kN]`.
///
/// Returns `(matches, budget_exhausted)` exactly like
/// [`crate::find_matches_with_rings_and_config_checked`] — `budget_exhausted`
/// is the VF2 state-space search budget (`config.base.max_visit_budget`),
/// never conflated with the separate ring-model budget below (that one
/// surfaces as `Err`, not as a flag on a successful result).
pub fn find_matches_rdkit_parity(
    query: &QueryMolecule,
    mol: &Molecule,
    config: &RdkitParityConfig,
) -> Result<(Vec<FxHashMap<usize, AtomIdx>>, bool), RdkitParityError> {
    let mut results: Vec<FxHashMap<usize, AtomIdx>> = Vec::new();
    let budget_exhausted = run_rdkit_parity(query, mol, config, &mut results)?;
    if config.base.uniquify {
        let mut seen = FxHashSet::default();
        results.retain(|m| {
            let mut key: Vec<u32> = m.values().map(|idx| idx.0).collect();
            key.sort_unstable();
            seen.insert(key)
        });
    }
    Ok((results, budget_exhausted))
}

/// The distinct target atom sets of [`find_matches_rdkit_parity`]'s
/// matches: each set sorted ascending, the sets sorted and deduplicated.
/// Same search, budget and errors; it skips building a map per match.
pub fn find_match_atom_sets_rdkit_parity(
    query: &QueryMolecule,
    mol: &Molecule,
    config: &RdkitParityConfig,
) -> Result<(Vec<Vec<u32>>, bool), RdkitParityError> {
    let mut sink = AtomSetSink {
        stride: query.atoms.len(),
        data: Vec::new(),
        count: 0,
    };
    let budget_exhausted = run_rdkit_parity(query, mol, config, &mut sink)?;
    let mut sets: Vec<&[u32]> = if sink.stride == 0 {
        Vec::new()
    } else {
        sink.data.chunks_exact(sink.stride).collect()
    };
    sets.sort_unstable();
    sets.dedup();
    Ok((
        sets.into_iter().map(<[u32]>::to_vec).collect(),
        budget_exhausted,
    ))
}

/// Where the search reports each complete mapping (`map[q]` = target atom).
trait MatchSink {
    fn count(&self) -> usize;
    fn push(&mut self, map: &[u32]);
}

impl MatchSink for Vec<FxHashMap<usize, AtomIdx>> {
    fn count(&self) -> usize {
        self.len()
    }

    fn push(&mut self, map: &[u32]) {
        Vec::push(
            self,
            map.iter()
                .enumerate()
                .map(|(q, &t)| (q, AtomIdx(t)))
                .collect(),
        );
    }
}

/// Each match's target atoms, sorted, back to back.
struct AtomSetSink {
    stride: usize,
    data: Vec<u32>,
    count: usize,
}

impl MatchSink for AtomSetSink {
    fn count(&self) -> usize {
        self.count
    }

    fn push(&mut self, map: &[u32]) {
        let start = self.data.len();
        self.data.extend_from_slice(map);
        self.data[start..].sort_unstable();
        self.count += 1;
    }
}

/// The RDKit-parity search; reports matches to `sink` and returns whether
/// the visit budget ran out.
fn run_rdkit_parity<S: MatchSink>(
    query: &QueryMolecule,
    mol: &Molecule,
    config: &RdkitParityConfig,
    sink: &mut S,
) -> Result<bool, RdkitParityError> {
    if query.atoms.is_empty() {
        return Ok(false);
    }
    if query.atoms.len() > mol.atom_count() {
        return Ok(false);
    }

    with_parity_target(mol, config.use_rdkit_parity_aromaticity, |target| {
        run_on_parity_target(query, target, config, sink)
    })
}

fn with_parity_target<R>(
    mol: &Molecule,
    use_rdkit_aromaticity: bool,
    run: impl FnOnce(&Molecule) -> Result<R, RdkitParityError>,
) -> Result<R, RdkitParityError> {
    let view;
    let mol_ref: &Molecule = if use_rdkit_aromaticity {
        view = chematic_perception::apply_aromaticity_rdkit_parity_shared(mol);
        view.as_ref()
            .as_ref()
            .map_err(|e| RdkitParityError::Aromaticity(e.clone()))?
    } else {
        mol
    };

    // RDKit sanitization converts a hypervalent carbanion--metal single
    // bond into a dative bond before ring perception. Keep this narrowly
    // established Fe case inside the opt-in matcher: the caller's molecule,
    // native SMARTS, and the general SMILES parser remain unchanged.
    let organometallic_view = rdkit_parity_iron_carbanion_view(mol_ref);
    let mol_ref = organometallic_view.as_ref().unwrap_or(mol_ref);

    run(mol_ref)
}

fn run_on_parity_target<S: MatchSink>(
    query: &QueryMolecule,
    mol_ref: &Molecule,
    config: &RdkitParityConfig,
    sink: &mut S,
) -> Result<bool, RdkitParityError> {
    let cache = mol_ref.derived(
        chematic_core::DerivedSlot::RdkitParityMatch,
        TargetCache::default,
    );
    let rings = chematic_perception::find_sssr_shared(mol_ref);
    let rings: &RingSet = &rings;
    let budget = &config.ring_model_budget;
    let uses_ring_size = query_uses_ring_size(query);
    // Every model below depends only on the target and the budget, so it is
    // computed once per target and shared by all queries run on it.
    // How many of its bonds the SSSR ring sharing the most bonds with other
    // SSSR rings shares, when every bounded ring search below provably stays
    // under the candidate cap; `None` otherwise.
    let shared = || {
        *cache
            .max_shared_bonds
            .get_or_init(|| max_shared_bonds(mol_ref, rings))
    };
    let shortcut_bounded = || rings_shortcut_bounded(mol_ref, rings, budget.max_candidates);
    let mut symmetrized_local = None;
    let symmetrized_rings: Option<&RingSet> = if uses_ring_size {
        let cap = budget.max_candidates;
        match keyed(&cache.symmetrized, cap, &mut symmetrized_local, || {
            if shared() == 0 && shortcut_bounded() {
                // Bond-disjoint SSSR rings: they are the graph's only simple
                // cycles, so the symmetrized set adds nothing to them.
                return Ok(None);
            }
            let result = chematic_perception::find_symmetrized_sssr_with_diagnostics_bounded(
                mol_ref,
                Some(cap),
            );
            if result.status() == SymmetrizedSssrStatus::CapExhausted {
                Err(RdkitParityError::RingModelBudgetExceeded {
                    candidates_examined: result.candidates_examined(),
                    cap,
                })
            } else {
                Ok(Some(result.into_ring_set()))
            }
        }) {
            Ok(set) => set.as_ref(),
            Err(e) => return Err(e.clone()),
        }
    } else {
        None
    };
    let uses_ring_count = query_uses_ring_count(query);
    let needs_parity_model = uses_ring_size
        || (uses_ring_count
            && config.ring_count_model == RdkitRingCountModel::SymmetrizedSssr
            && !config.use_shared_symmetrized_sssr);
    let mut parity_local = None;
    let parity_model = if needs_parity_model {
        match keyed(&cache.parity_model, *budget, &mut parity_local, || {
            if shared() <= 1 && shortcut_bounded() {
                // No SSSR ring shares two or more bonds, so no candidate can
                // replace one (see `max_shared_bonds`): the model is the SSSR.
                return Ok(sssr_ring_model(mol_ref, rings));
            }
            build_rdkit_parity_ring_model(mol_ref, rings, budget)
        }) {
            Ok(model) => Some(model),
            Err(e) => return Err(e.clone()),
        }
    } else {
        None
    };
    let size_model = if uses_ring_size { parity_model } else { None };
    let mut owned_ring_model = None;
    let ring_model = if uses_ring_count {
        Some(resolve_ring_count_model(
            mol_ref,
            rings,
            config,
            &cache,
            parity_model,
            &mut owned_ring_model,
        )?)
    } else {
        None
    };

    let bond_ring_counts = if query_uses_bond_ring_count(query) {
        Some(rdkit_bond_ring_counts(mol_ref, config)?)
    } else {
        None
    };

    let ctx = EvalCtx {
        mol: mol_ref,
        rings,
        symmetrized_rings,
        size_model,
        ring_model,
        bond_ring_counts: bond_ring_counts.as_deref(),
        config: &config.base,
        visit_budget: std::cell::Cell::new(config.base.max_visit_budget.unwrap_or(u64::MAX)),
        budget_exhausted: std::cell::Cell::new(false),
        cache: &cache,
        state_pool: std::cell::RefCell::new(Vec::new()),
    };
    let mut state = MatchState::new(query.atoms.len());
    match_recursive(query, &ctx, &mut state, sink, config.base.max_matches);
    Ok(ctx.budget_exhausted.get())
}

fn resolve_ring_count_model<'a>(
    target: &Molecule,
    rings: &RingSet,
    config: &RdkitParityConfig,
    cache: &TargetCache,
    parity_model: Option<&'a RdkitParityRingModel>,
    owned: &'a mut Option<RdkitParityRingModel>,
) -> Result<&'a RdkitParityRingModel, RdkitParityError> {
    if config.ring_count_model == RdkitRingCountModel::RelevantCycles {
        let cap = config.ring_model_budget.max_candidates;
        let mut local = None;
        let counts = cached_relevant_counts(target, cache, cap, &mut local)?;
        return Ok(owned.insert(RdkitParityRingModel::from_counts(counts)));
    }
    let shared_model = if config.use_shared_symmetrized_sssr {
        Some(build_shared_symmetrized_ring_model(
            target,
            rings,
            &config.ring_model_budget,
        )?)
    } else {
        None
    };
    let model = shared_model
        .as_ref()
        .or(parity_model)
        .expect("built when the ring count needs it");
    let aromatic_cations = target
        .atoms()
        .filter(|(_, atom)| atom.aromatic && atom.charge > 0)
        .count();
    if aromatic_cations >= 2 && model.extra_ring_count() > 0 {
        // In this case the older RDKit ring basis depends on atom order.
        let exact = cache.exact_counts.get_or_init(|| {
            chematic_perception::rdkit_sssr_ring_order(target).map(|exact| {
                let mut counts = vec![0usize; target.atom_count()];
                for ring in &exact {
                    for a in ring {
                        counts[a.0 as usize] += 1;
                    }
                }
                counts
            })
        });
        let Some(counts) = exact else {
            return Err(RdkitParityError::RingModelAmbiguous {
                aromatic_cations,
                extra_rings: model.extra_ring_count(),
            });
        };
        return Ok(owned.insert(RdkitParityRingModel::from_counts(counts)));
    }
    if let Some(model) = shared_model {
        Ok(owned.insert(model))
    } else {
        Ok(parity_model.expect("built when the ring count needs it"))
    }
}

/// Presence of each RDKit 2026.09 relevant ring count on the matching
/// target, packed as four words indexed by the u8 SMARTS ring count.
/// The caller supplies RDKit's hydrogen-suppressed graph when required.
pub fn rdkit_relevant_ring_count_presence(
    mol: &Molecule,
    config: &RdkitParityConfig,
) -> Result<[u64; 4], RdkitParityError> {
    with_parity_target(mol, config.use_rdkit_parity_aromaticity, |target| {
        let cache = target.derived(
            chematic_core::DerivedSlot::RdkitParityMatch,
            TargetCache::default,
        );
        let mut local = None;
        let counts = cached_relevant_counts(
            target,
            &cache,
            config.ring_model_budget.max_candidates,
            &mut local,
        )?;
        let mut present = [0; 4];
        for &count in counts {
            let count = count.min(u8::MAX as usize);
            present[count / 64] |= 1 << (count % 64);
        }
        Ok(present)
    })
}

fn cached_relevant_counts<'a>(
    mol: &Molecule,
    cache: &'a TargetCache,
    cap: usize,
    local: &'a mut Option<Option<Vec<usize>>>,
) -> Result<&'a [usize], RdkitParityError> {
    keyed(&cache.relevant_counts, cap, local, || {
        chematic_perception::relevant_cycle_counts(mol, cap).ok()
    })
    .as_deref()
    .ok_or(RdkitParityError::RingModelBudgetExceeded {
        candidates_examined: cap.saturating_add(1),
        cap,
    })
}

/// The largest number of bonds any SSSR ring shares with other SSSR rings.
///
/// It bounds what RDKit's symmetrization (and its port in
/// [`build_rdkit_parity_ring_model`]) can add. A candidate ring `C` replaces
/// a basis ring `X` of its own size only if it contains every bond of `X`
/// that no other basis ring has and is not `X` itself:
///
/// - `0`: the SSSR rings are bond-disjoint, so they are the graph's only
///   simple cycles (a sum of two or more bond-disjoint cycles is not a
///   simple cycle) and nothing can be added;
/// - `1`: the unshared bonds of `X` form a path through all of its atoms;
///   a cycle with as many atoms that contains that path is closed by the
///   one bond between the path's ends, so it is `X`.
fn max_shared_bonds(mol: &Molecule, rings: &RingSet) -> usize {
    let mut ring_bonds: Vec<Vec<BondIdx>> = Vec::with_capacity(rings.ring_count());
    let mut count = vec![0u32; mol.bond_count()];
    for ring in rings.rings() {
        let n = ring.len();
        let bonds: Vec<BondIdx> = (0..n)
            .filter_map(|i| mol.bond_between(ring[i], ring[(i + 1) % n]).map(|(b, _)| b))
            .collect();
        for b in &bonds {
            count[b.0 as usize] += 1;
        }
        ring_bonds.push(bonds);
    }
    ring_bonds
        .iter()
        .map(|bonds| bonds.iter().filter(|b| count[b.0 as usize] > 1).count())
        .max()
        .unwrap_or(0)
}

/// Whether the ring searches skipped by the shortcuts above stay within
/// `cap` candidates: they make at most `atoms + 2 * bonds` searches per
/// candidate group, each yielding cycles of a graph with at most `2^rings`
/// of them (counted with a margin for repeats).
fn rings_shortcut_bounded(mol: &Molecule, rings: &RingSet, cap: usize) -> bool {
    let r = rings.ring_count();
    if r > 12 {
        return false;
    }
    let searches = (mol.atom_count() + 2 * mol.bond_count() + 1) * (r + 2);
    searches.saturating_mul(1usize << r).saturating_mul(8) <= cap
}

/// [`build_rdkit_parity_ring_model`]'s result when it accepts no extra ring.
fn sssr_ring_model(mol: &Molecule, rings: &RingSet) -> RdkitParityRingModel {
    let mut counts = vec![0usize; mol.atom_count()];
    for ring in rings.rings() {
        for a in ring {
            counts[a.0 as usize] += 1;
        }
    }
    RdkitParityRingModel::from_counts(&counts)
}

/// Reproduce the verified Fe--[C-] valence-four cleanup case without
/// pretending to implement RDKit's full organometallic sanitizer. RDKit
/// 2026.03.6 converts this single bond to dative before its ring search.
/// We only change a uniquely identified Fe bond; multiple metal choices
/// require canonical ranking and are deliberately left for separate work.
fn rdkit_parity_iron_carbanion_view(mol: &Molecule) -> Option<Molecule> {
    let mut convert: Vec<BondIdx> = Vec::new();
    for (idx, atom) in mol.atoms() {
        if atom.element != Element::C
            || atom.charge != -1
            || atom.aromatic
            || atom.hydrogen_count != Some(0)
        {
            continue;
        }
        // Keep this narrow: four explicit single bonds, no H, and exactly
        // one of those singles to Fe. Other valence/metal combinations need
        // their own oracle adjudication before changing the private view.
        let bonds: Vec<_> = mol.neighbors(idx).collect();
        if bonds.len() != 4
            || bonds
                .iter()
                .any(|(_, bond)| mol.bond(*bond).order != BondOrder::Single)
        {
            continue;
        }
        let metal_bonds: Vec<_> = bonds
            .iter()
            .filter(|(neighbor, _)| mol.atom(*neighbor).element == Element::FE)
            .map(|(_, bond)| bond)
            .collect();
        if metal_bonds.len() == 1 {
            convert.push(*metal_bonds[0]);
        }
    }
    if convert.is_empty() {
        return None;
    }
    let mut view = mol.clone();
    for bond in convert {
        view.set_bond_order(bond, BondOrder::Dative);
    }
    Some(view)
}

/// Existence-only search, mirroring [`crate::has_match_bounded`]'s 3-way
/// [`MatchOutcome`] contract on top of the RDKit-parity ring-count model.
pub fn has_match_rdkit_parity_bounded(
    query: &QueryMolecule,
    mol: &Molecule,
    config: &RdkitParityConfig,
) -> Result<MatchOutcome, RdkitParityError> {
    let mut one_match_cfg = config.clone();
    one_match_cfg.base.max_matches = Some(1);
    let mut found = FirstMatch(false);
    let budget_exhausted = run_rdkit_parity(query, mol, &one_match_cfg, &mut found)?;
    Ok(if found.0 {
        MatchOutcome::Found
    } else if budget_exhausted {
        MatchOutcome::BudgetExhausted
    } else {
        MatchOutcome::NotFound
    })
}

struct FirstMatch(bool);

impl MatchSink for FirstMatch {
    fn count(&self) -> usize {
        usize::from(self.0)
    }

    fn push(&mut self, _map: &[u32]) {
        self.0 = true;
    }
}

/// Scan a query (including nested recursive `$(...)` sub-queries) for any
/// use of `AtomPrimitive::RingCount` (`[RN]`) — the only predicate this
/// mode's ring model actually changes. Used to skip building the model
/// entirely (and its candidate-search budget) for queries that don't need
/// it, matching this crate's existing "don't pay for what you don't use"
/// precedent (`EvalCtx::min_ring_size_by_atom` in `match_vf2.rs`).
fn query_uses_ring_count(query: &QueryMolecule) -> bool {
    query
        .atoms
        .iter()
        .any(|a| atom_query_uses_ring_count(&a.query))
}

fn atom_query_uses_ring_count(q: &AtomQuery) -> bool {
    match q {
        // `[R0]` is ring-membership negation, not an exact positive ring
        // count. It is invariant under adding RDKit's extra SSSR rings and
        // must not trigger the ambiguity gate by itself.
        AtomQuery::Primitive(AtomPrimitive::RingCount(n)) => *n > 0,
        AtomQuery::Primitive(AtomPrimitive::Recursive(sub)) => query_uses_ring_count(sub),
        AtomQuery::Primitive(_) => false,
        AtomQuery::And(a, b) | AtomQuery::Or(a, b) => {
            atom_query_uses_ring_count(a) || atom_query_uses_ring_count(b)
        }
        AtomQuery::Not(a) => atom_query_uses_ring_count(a),
    }
}

fn query_uses_ring_size(query: &QueryMolecule) -> bool {
    query
        .atoms
        .iter()
        .any(|atom| atom_query_uses_ring_size(&atom.query))
}

/// Whether `query` (or a recursive SMARTS inside it) uses `@{n}`.
fn query_uses_bond_ring_count(query: &QueryMolecule) -> bool {
    fn bond_uses(q: &BondQuery) -> bool {
        match q {
            BondQuery::Primitive(BondPrimitive::RingCount(_)) => true,
            BondQuery::Primitive(_) | BondQuery::Any => false,
            BondQuery::And(a, b) | BondQuery::Or(a, b) => bond_uses(a) || bond_uses(b),
            BondQuery::Not(a) => bond_uses(a),
        }
    }
    fn atom_uses(q: &AtomQuery) -> bool {
        match q {
            AtomQuery::Primitive(AtomPrimitive::Recursive(sub)) => query_uses_bond_ring_count(sub),
            AtomQuery::Primitive(_) => false,
            AtomQuery::And(a, b) | AtomQuery::Or(a, b) => atom_uses(a) || atom_uses(b),
            AtomQuery::Not(a) => atom_uses(a),
        }
    }
    query.bonds.iter().any(|b| bond_uses(&b.query))
        || query.atoms.iter().any(|a| atom_uses(&a.query))
}

/// Per bond, how many rings of the profile's ring list contain it: RDKit's
/// `RingInfo::numBondRings`, which `@{n}` queries. RDKit 2026.09's list is
/// every relevant cycle; 2026.03's is its symmetrized SSSR.
fn rdkit_bond_ring_counts(
    mol: &Molecule,
    config: &RdkitParityConfig,
) -> Result<Vec<u8>, RdkitParityError> {
    let cap = config.ring_model_budget.max_candidates;
    let exceeded = |examined: usize| RdkitParityError::RingModelBudgetExceeded {
        candidates_examined: examined,
        cap,
    };
    let rings: Vec<Vec<AtomIdx>> = match config.ring_count_model {
        RdkitRingCountModel::RelevantCycles => chematic_perception::relevant_cycles(mol, cap)
            .map_err(|_| exceeded(cap.saturating_add(1)))?,
        RdkitRingCountModel::SymmetrizedSssr => {
            let result =
                chematic_perception::find_symmetrized_sssr_with_diagnostics_bounded(mol, Some(cap));
            if result.status() == SymmetrizedSssrStatus::CapExhausted {
                return Err(exceeded(result.candidates_examined()));
            }
            result.into_ring_set().rings().to_vec()
        }
    };
    let mut counts = vec![0u8; mol.bond_count()];
    for ring in &rings {
        let n = ring.len();
        for i in 0..n {
            if let Some((bond, entry)) = mol.bond_between(ring[i], ring[(i + 1) % n])
                && entry.order != BondOrder::Dative
            {
                let slot = &mut counts[bond.0 as usize];
                *slot = slot.saturating_add(1);
            }
        }
    }
    Ok(counts)
}

fn atom_query_uses_ring_size(q: &AtomQuery) -> bool {
    match q {
        AtomQuery::Primitive(AtomPrimitive::RingSize(_)) => true,
        AtomQuery::Primitive(AtomPrimitive::Recursive(sub)) => query_uses_ring_size(sub),
        AtomQuery::Primitive(_) => false,
        AtomQuery::And(a, b) | AtomQuery::Or(a, b) => {
            atom_query_uses_ring_size(a) || atom_query_uses_ring_size(b)
        }
        AtomQuery::Not(a) => atom_query_uses_ring_size(a),
    }
}

// ---------------------------------------------------------------------------
// Evaluation context -- same shape as match_vf2::EvalCtx, plus the ring model.
// ---------------------------------------------------------------------------

/// Per-target state shared by every RDKit-parity query run on one target
/// (memoized on the target as `DerivedSlot::RdkitParityMatch`). Values
/// computed under a budget remember it; another budget recomputes them.
#[derive(Default)]
struct TargetCache {
    /// Target E/Z geometry, derived once for stereo-aware queries.
    ez_facts: OnceLock<Option<(Vec<chematic_core::ez_markers::EzFact>, bool)>>,
    /// [`build_rdkit_parity_ring_model`] on the SSSR.
    parity_model: OnceLock<(
        RdkitRingModelBudget,
        Result<RdkitParityRingModel, RdkitParityError>,
    )>,
    /// The bounded symmetrized SSSR (`[kN]`), keyed by its candidate cap;
    /// `None` when it is the SSSR itself.
    symmetrized: OnceLock<(usize, Result<Option<RingSet>, RdkitParityError>)>,
    /// See [`max_shared_bonds`].
    max_shared_bonds: OnceLock<usize>,
    /// Relevant-cycle counts per atom (`[RN]`, 2026.09.1), keyed by cap.
    relevant_counts: OnceLock<(usize, Option<Vec<usize>>)>,
    /// Ring counts per atom over RDKit's order-dependent ring list.
    exact_counts: OnceLock<Option<Vec<usize>>>,
    /// Per bond: some SSSR ring contains both of its atoms.
    ring_bond: OnceLock<Vec<bool>>,
    /// Smallest SSSR ring size per atom.
    min_ring_size: OnceLock<Vec<Option<u8>>>,
}

/// `cell`'s value when it was computed for `key`; otherwise computes it,
/// into `cell` if that is still empty, else into `local`.
fn keyed<'a, K: PartialEq + Copy, V>(
    cell: &'a OnceLock<(K, V)>,
    key: K,
    local: &'a mut Option<V>,
    compute: impl FnOnce() -> V,
) -> &'a V {
    let mut compute = Some(compute);
    let (cached_key, value) = cell.get_or_init(|| (key, (compute.take().expect("called once"))()));
    if *cached_key == key {
        return value;
    }
    local.insert((compute.take().expect("cell holds another key"))())
}

struct EvalCtx<'a> {
    mol: &'a Molecule,
    rings: &'a RingSet,
    symmetrized_rings: Option<&'a RingSet>,
    size_model: Option<&'a RdkitParityRingModel>,
    ring_model: Option<&'a RdkitParityRingModel>,
    /// Per bond, the number of rings of the profile's ring list it lies in
    /// (`@{n}`); built only when the query uses that primitive.
    bond_ring_counts: Option<&'a [u8]>,
    config: &'a MatchConfig,
    visit_budget: std::cell::Cell<u64>,
    budget_exhausted: std::cell::Cell<bool>,
    cache: &'a TargetCache,
    /// Spare states for recursive-SMARTS searches.
    state_pool: std::cell::RefCell<Vec<MatchState>>,
}

impl EvalCtx<'_> {
    fn min_ring_size(&self, idx: AtomIdx) -> Option<u8> {
        let table = self.cache.min_ring_size.get_or_init(|| {
            let mut table = vec![None; self.mol.atom_count()];
            for ring in self.rings.rings() {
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

    /// Whether some SSSR ring contains both atoms of `bond`.
    fn bond_atoms_share_ring(&self, bond: BondIdx) -> bool {
        let flags = self.cache.ring_bond.get_or_init(|| {
            let mut rings_of: Vec<Vec<u32>> = vec![Vec::new(); self.mol.atom_count()];
            for (r, ring) in self.rings.rings().iter().enumerate() {
                for atom in ring {
                    rings_of[atom.0 as usize].push(r as u32);
                }
            }
            self.mol
                .bonds()
                .map(|(_, entry)| {
                    let b_rings = &rings_of[entry.atom2.0 as usize];
                    rings_of[entry.atom1.0 as usize]
                        .iter()
                        .any(|r| b_rings.contains(r))
                })
                .collect()
        });
        flags[bond.0 as usize]
    }
}

const UNMAPPED: u32 = u32::MAX;

/// A partial query-to-target mapping: `map[q]` is query atom `q`'s target
/// atom, or [`UNMAPPED`].
struct MatchState {
    map: Vec<u32>,
    mapped: usize,
    /// Candidate buffers, one per search depth.
    buffers: Vec<Vec<u32>>,
}

impl MatchState {
    fn new(query_len: usize) -> Self {
        Self {
            map: vec![UNMAPPED; query_len],
            mapped: 0,
            buffers: Vec::new(),
        }
    }

    fn get(&self, q: usize) -> Option<AtomIdx> {
        let t = self.map[q];
        (t != UNMAPPED).then_some(AtomIdx(t))
    }

    fn uses(&self, t: AtomIdx) -> bool {
        self.map.contains(&t.0)
    }

    fn insert(&mut self, q: usize, t: AtomIdx) {
        self.map[q] = t.0;
        self.mapped += 1;
    }

    fn remove(&mut self, q: usize) {
        self.map[q] = UNMAPPED;
        self.mapped -= 1;
    }

    /// Reuse this state for a query of `query_len` atoms.
    fn reset(&mut self, query_len: usize) {
        self.map.clear();
        self.map.resize(query_len, UNMAPPED);
        self.mapped = 0;
    }

    /// The lowest unmapped query atom.
    fn next_unmapped(&self) -> usize {
        self.map.iter().position(|&t| t == UNMAPPED).unwrap()
    }

    /// The target atoms query atom `q` can map to, in ascending order:
    /// every atom, or (equivalently, since `bonds_compatible` requires a
    /// bond to the image of each mapped query neighbour) only the
    /// neighbours of one mapped query neighbour's image.
    fn candidates(&mut self, q: usize, query: &QueryMolecule, mol: &Molecule) -> Vec<u32> {
        let mut buffer = self.buffers.pop().unwrap_or_default();
        buffer.clear();
        let anchor = query.adj[q].iter().find_map(|&(_, q_nb)| self.get(q_nb));
        match anchor {
            Some(image) => {
                buffer.extend(mol.neighbors(image).map(|(nb, _)| nb.0));
                buffer.sort_unstable();
                buffer.dedup();
            }
            None => buffer.extend(0..mol.atom_count() as u32),
        }
        buffer
    }

    fn recycle(&mut self, buffer: Vec<u32>) {
        self.buffers.push(buffer);
    }
}

// ---------------------------------------------------------------------------
// Recursive VF2 search -- the control flow of match_vf2::match_recursive
// (same candidates in the same order, so the same visits and results).
// ---------------------------------------------------------------------------

fn match_recursive<S: MatchSink>(
    query: &QueryMolecule,
    ctx: &EvalCtx<'_>,
    state: &mut MatchState,
    results: &mut S,
    max: Option<usize>,
) {
    if max.is_some_and(|m| results.count() >= m) {
        return;
    }
    let remaining = ctx.visit_budget.get();
    if remaining == 0 {
        ctx.budget_exhausted.set(true);
        return;
    }
    ctx.visit_budget.set(remaining - 1);

    if state.mapped == query.atoms.len() {
        if mapped_chirality_compatible(query, state, ctx) {
            results.push(&state.map);
        }
        return;
    }

    let q_next = state.next_unmapped();
    let candidates = state.candidates(q_next, query, ctx.mol);
    for &t in &candidates {
        if max.is_some_and(|m| results.count() >= m) {
            break;
        }
        let t_idx = AtomIdx(t);
        if state.uses(t_idx) {
            continue;
        }
        if !eval_atom_query(&query.atoms[q_next].query, t_idx, ctx) {
            continue;
        }
        if !bonds_compatible(q_next, t_idx, state, query, ctx) {
            continue;
        }
        state.insert(q_next, t_idx);
        match_recursive(query, ctx, state, results, max);
        state.remove(q_next);
    }
    state.recycle(candidates);
}

fn bonds_compatible(
    q: usize,
    t: AtomIdx,
    state: &MatchState,
    query: &QueryMolecule,
    ctx: &EvalCtx<'_>,
) -> bool {
    for &(bond_idx, q_nb) in &query.adj[q] {
        if let Some(t_nb) = state.get(q_nb) {
            match ctx.mol.bond_between(t, t_nb) {
                None => return false,
                Some((bidx, bond_entry)) => {
                    let qbond = &query.bonds[bond_idx];
                    // Whether the target bond runs in the query bond's own
                    // atom1 -> atom2 direction (dative `->` / `<-`).
                    let image_of_atom1 = if qbond.atom1 == q { t } else { t_nb };
                    let forward = bond_entry.atom1 == image_of_atom1;
                    if !eval_bond_query(&qbond.query, bond_entry.order, bidx, forward, ctx) {
                        return false;
                    }
                }
            }
        }
    }
    true
}

// ---------------------------------------------------------------------------
// Atom query evaluation -- identical to match_vf2, except RingCount.
// ---------------------------------------------------------------------------

fn eval_atom_query(q: &AtomQuery, idx: AtomIdx, ctx: &EvalCtx<'_>) -> bool {
    if ctx.config.use_chirality {
        return eval_atom_query_candidate(q, idx, ctx).unwrap_or(true);
    }
    match q {
        AtomQuery::Primitive(p) => eval_atom_primitive(p, idx, ctx),
        AtomQuery::And(a, b) => eval_atom_query(a, idx, ctx) && eval_atom_query(b, idx, ctx),
        AtomQuery::Or(a, b) => eval_atom_query(a, idx, ctx) || eval_atom_query(b, idx, ctx),
        AtomQuery::Not(a) => !eval_atom_query(a, idx, ctx),
    }
}

fn eval_atom_query_candidate(q: &AtomQuery, idx: AtomIdx, ctx: &EvalCtx<'_>) -> Option<bool> {
    match q {
        AtomQuery::Primitive(AtomPrimitive::Chirality(_)) => None,
        AtomQuery::Primitive(p) => Some(eval_atom_primitive(p, idx, ctx)),
        AtomQuery::And(a, b) => match (
            eval_atom_query_candidate(a, idx, ctx),
            eval_atom_query_candidate(b, idx, ctx),
        ) {
            (Some(false), _) | (_, Some(false)) => Some(false),
            (Some(true), Some(true)) => Some(true),
            _ => None,
        },
        AtomQuery::Or(a, b) => match (
            eval_atom_query_candidate(a, idx, ctx),
            eval_atom_query_candidate(b, idx, ctx),
        ) {
            (Some(true), _) | (_, Some(true)) => Some(true),
            (Some(false), Some(false)) => Some(false),
            _ => None,
        },
        AtomQuery::Not(a) => eval_atom_query_candidate(a, idx, ctx).map(|value| !value),
    }
}

fn eval_atom_primitive(p: &AtomPrimitive, idx: AtomIdx, ctx: &EvalCtx<'_>) -> bool {
    let atom = ctx.mol.atom(idx);
    match p {
        // A target dummy atom (`*`, stored with a placeholder element) has
        // atomic number 0 in RDKit: it matches `[#0]` and no element symbol.
        AtomPrimitive::AtomicNum(n) => {
            if atom.wildcard {
                *n == 0
            } else {
                atom.element.atomic_number() == *n
            }
        }
        AtomPrimitive::Symbol(s) => !atom.wildcard && atom.element.symbol() == s.as_str(),
        AtomPrimitive::Aromatic(a) => atom.aromatic == *a,
        AtomPrimitive::Charge(c) => atom.charge == *c,
        AtomPrimitive::HCount(h) => eval_hcount(idx, ctx, *h),
        AtomPrimitive::ImplicitHCount(h) => implicit_hcount(ctx.mol, idx) == *h,
        AtomPrimitive::Degree(d) => ctx.mol.neighbors(idx).count() as u8 == *d,
        // [R]/[!R] -- provably invariant to which SSSR basis is used (see
        // `rdkit_ring_model`'s module doc comment) -- left on plain SSSR.
        AtomPrimitive::RingMembership(r) => ctx.rings.contains_atom(idx) == *r,
        // [kN] means membership in any selected ring of size N. RDKit's
        // default ring information is symmetrized; plain SSSR can miss a
        // symmetry-equivalent ring containing this atom. This opt-in lane
        // uses the bounded symmetrized set and refuses when it cannot be
        // computed completely.
        AtomPrimitive::RingSize(n) => {
            ctx.symmetrized_rings
                .unwrap_or(ctx.rings)
                .rings()
                .iter()
                .any(|ring| ring.len() == *n as usize && ring.contains(&idx))
                || ctx
                    .size_model
                    .is_some_and(|model| model.has_extra_ring_of_size(idx, *n as usize))
        }
        // [rN] -- same rationale as RingSize above.
        AtomPrimitive::MinRingSize(n) => ctx.min_ring_size(idx) == Some(*n),
        AtomPrimitive::Wildcard => true,
        AtomPrimitive::Recursive(sub_query) => has_match_anchored(sub_query, idx, ctx),
        AtomPrimitive::Valence(v) => eval_valence(idx, ctx, *v),
        // [xN] -- use the same ring basis, but never count a dative edge.
        AtomPrimitive::RingBondCount(x) => eval_ring_bond_count(idx, ctx, *x),
        AtomPrimitive::TotalConnectivity(x) => {
            ctx.mol.neighbors(idx).count() as u8 + implicit_hcount(ctx.mol, idx) == *x
        }
        // [RN], N >= 1 -- the one primitive this mode actually changes.
        // Falls back to the plain-SSSR count if the query somehow reaches
        // here without the model having been built (shouldn't happen:
        // `query_uses_ring_count` scans for this exact primitive before
        // the model is constructed) -- documented fallback, not a silent
        // divergence, since it's identical to the default matcher's own
        // formula in that (unreachable in practice) case.
        AtomPrimitive::RingCount(n) => match ctx.ring_model {
            Some(model) => model.ring_count(idx) == *n,
            None => {
                ctx.rings
                    .rings()
                    .iter()
                    .filter(|r| r.contains(&idx))
                    .count() as u8
                    == *n
            }
        },
        AtomPrimitive::Hybridization(h) => eval_hybridization(idx, ctx, *h),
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

fn eval_hcount(idx: AtomIdx, ctx: &EvalCtx<'_>, h: u8) -> bool {
    crate::match_vf2::smarts_total_hcount(ctx.mol, idx) == h
}

fn eval_valence(idx: AtomIdx, ctx: &EvalCtx<'_>, v: u8) -> bool {
    crate::match_vf2::smarts_total_valence(ctx.mol, idx) == v
}

fn eval_ring_bond_count(idx: AtomIdx, ctx: &EvalCtx<'_>, x: u8) -> bool {
    let count = ctx
        .mol
        .neighbors(idx)
        .filter(|&(_, bond)| {
            ctx.mol.bond(bond).order != BondOrder::Dative && ctx.bond_atoms_share_ring(bond)
        })
        .count() as u8;
    count == x
}

/// RDKit's hybridization (`^n`), see [`crate::hybridization`].
fn eval_hybridization(idx: AtomIdx, ctx: &EvalCtx<'_>, h: u8) -> bool {
    crate::hybridization::rdkit_hybridization(ctx.mol, idx) == Some(h)
}

fn eval_chirality(idx: AtomIdx, ctx: &EvalCtx<'_>, kind: u8) -> bool {
    if !ctx.config.use_chirality {
        return true;
    }
    use chematic_core::Chirality;
    let c = ctx.mol.atom(idx).chirality;
    let _ = kind;
    c != Chirality::None
}

fn eval_atom_query_mapped(
    atom_query: &AtomQuery,
    query_atom: usize,
    target_atom: AtomIdx,
    query: &QueryMolecule,
    state: &MatchState,
    ctx: &EvalCtx<'_>,
) -> bool {
    match atom_query {
        AtomQuery::Primitive(AtomPrimitive::Chirality(kind)) => {
            mapped_chirality_primitive_with_map(
                *kind,
                query_atom,
                target_atom,
                query,
                &state.map,
                ctx.mol,
                ctx.config.use_chirality,
            )
        }
        AtomQuery::Primitive(other) => eval_atom_primitive(other, target_atom, ctx),
        AtomQuery::And(a, b) => {
            eval_atom_query_mapped(a, query_atom, target_atom, query, state, ctx)
                && eval_atom_query_mapped(b, query_atom, target_atom, query, state, ctx)
        }
        AtomQuery::Or(a, b) => {
            eval_atom_query_mapped(a, query_atom, target_atom, query, state, ctx)
                || eval_atom_query_mapped(b, query_atom, target_atom, query, state, ctx)
        }
        AtomQuery::Not(inner) => {
            !eval_atom_query_mapped(inner, query_atom, target_atom, query, state, ctx)
        }
    }
}

fn mapped_chirality_compatible(
    query: &QueryMolecule,
    state: &MatchState,
    ctx: &EvalCtx<'_>,
) -> bool {
    if !ctx.config.use_chirality {
        return true;
    }
    query.atoms.iter().enumerate().all(|(q, atom)| {
        state
            .get(q)
            .is_some_and(|target| eval_atom_query_mapped(&atom.query, q, target, query, state, ctx))
    }) && crate::match_chirality::mapped_alkene_compatible(
        query,
        ctx.mol,
        &ctx.cache.ez_facts,
        |q| state.get(q),
    )
}

// ---------------------------------------------------------------------------
// Anchored match helpers (for recursive SMARTS) -- identical to match_vf2.
// ---------------------------------------------------------------------------

fn has_match_anchored(query: &QueryMolecule, anchor: AtomIdx, ctx: &EvalCtx<'_>) -> bool {
    if query.atoms.is_empty() {
        return false;
    }
    if query.atoms.len() > ctx.mol.atom_count() {
        return false;
    }
    if !eval_atom_query(&query.atoms[0].query, anchor, ctx) {
        return false;
    }
    if query.atoms.len() == 1 {
        return true;
    }
    let mut state = ctx
        .state_pool
        .borrow_mut()
        .pop()
        .unwrap_or_else(|| MatchState::new(0));
    state.reset(query.atoms.len());
    state.insert(0, anchor);
    let found = has_match_recursive(query, ctx, &mut state);
    ctx.state_pool.borrow_mut().push(state);
    found
}

fn has_match_recursive(query: &QueryMolecule, ctx: &EvalCtx<'_>, state: &mut MatchState) -> bool {
    let remaining = ctx.visit_budget.get();
    if remaining == 0 {
        ctx.budget_exhausted.set(true);
        return false;
    }
    ctx.visit_budget.set(remaining - 1);

    if state.mapped == query.atoms.len() {
        return mapped_chirality_compatible(query, state, ctx);
    }

    let q_next = state.next_unmapped();
    let candidates = state.candidates(q_next, query, ctx.mol);
    let mut found = false;
    for &t in &candidates {
        let t_idx = AtomIdx(t);
        if state.uses(t_idx) {
            continue;
        }
        if !eval_atom_query(&query.atoms[q_next].query, t_idx, ctx) {
            continue;
        }
        if !bonds_compatible(q_next, t_idx, state, query, ctx) {
            continue;
        }
        state.insert(q_next, t_idx);
        found = has_match_recursive(query, ctx, state);
        state.remove(q_next);
        if found {
            break;
        }
    }
    state.recycle(candidates);
    found
}

// ---------------------------------------------------------------------------
// Bond query evaluation -- identical to match_vf2.
// ---------------------------------------------------------------------------

fn eval_bond_query(
    q: &BondQuery,
    order: BondOrder,
    bond: BondIdx,
    forward: bool,
    ctx: &EvalCtx<'_>,
) -> bool {
    match q {
        BondQuery::Primitive(p) => eval_bond_primitive(p, order, bond, forward, ctx),
        BondQuery::And(x, y) => {
            eval_bond_query(x, order, bond, forward, ctx)
                && eval_bond_query(y, order, bond, forward, ctx)
        }
        BondQuery::Or(x, y) => {
            eval_bond_query(x, order, bond, forward, ctx)
                || eval_bond_query(y, order, bond, forward, ctx)
        }
        BondQuery::Not(x) => !eval_bond_query(x, order, bond, forward, ctx),
        // Unspecified SMARTS bond: single or aromatic (RDKit semantics).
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

fn eval_bond_primitive(
    p: &BondPrimitive,
    order: BondOrder,
    bond: BondIdx,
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
        // Dative bonds are excluded from the ring model, even when both
        // endpoints happen to lie in another ring of that model.
        BondPrimitive::Ring => order != BondOrder::Dative && ctx.bond_atoms_share_ring(bond),
        // `@{n}`: RDKit's `numBondRings` over the profile's ring list.
        BondPrimitive::RingCount(n) => ctx
            .bond_ring_counts
            .is_some_and(|counts| counts[bond.0 as usize] == *n),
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

#[cfg(test)]
#[path = "rdkit_parity_match_stereo_tests.rs"]
mod stereo_tests;

#[cfg(test)]
#[path = "rdkit_parity_match/tests.rs"]
mod tests;

#[cfg(test)]
#[path = "rdkit_parity_boundary_tests.rs"]
mod boundary_tests;
