//! Many reaction templates judged against many molecules at once.
//!
//! [`ReactionTemplateSet`] answers the screening question of template-based
//! reaction discovery and retrosynthesis pipelines: *which of these
//! templates can act on this molecule (or on this pool of molecules)?* It
//! compiles every reactant template of every reaction into one
//! [`SmartsSet`], so per-template work is done once and each molecule is
//! perceived and screened once for all templates.
//!
//! The answers are exact, not heuristics:
//!
//! - a reactant slot matches a molecule exactly when the slot's template has
//!   an embedding that [`PreparedReaction::find_matches`] would accept for
//!   that slot (the same query, match settings, aromaticity view and
//!   `@`/`@@` and `/`/`\` stereo checks, applied per slot as `find_matches`
//!   does);
//! - under [`TemplateProfile::Rdkit`] the slot check is RDKit's
//!   `ChemicalReaction::IsMoleculeReactant` / `isMoleculeReactantOfReaction`
//!   reading: reactant `@`/`@@` do not restrict matching, and ring queries
//!   on cage molecules use RDKit's ring model;
//! - a template whose atomic-number primitives expand into several
//!   SMILES-compatible variants (`[#7:1]` → `[N:1]` / `[n:1]`) matches a
//!   slot when any variant does, and is runnable on a pool when one variant
//!   has every slot filled — as `run_reactants` tries every variant.
//!
//! Match-count resource limits are not applied: a slot with more embeddings
//! than [`ReactionTransformLimits::max_matches`] still counts as matching.

use std::sync::Arc;

use chematic_smarts::SmartsSet;

use super::*;

/// Which reaction semantics a [`ReactionTemplateSet`] follows.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Hash)]
pub enum TemplateProfile {
    /// chematic's own reading, as [`PreparedReaction::find_matches`] and
    /// [`run_reactants`]: reactant `@`/`@@` must be satisfied.
    #[default]
    Native,
    /// RDKit's reading (`IsMoleculeReactant`, `RunReactants` matching):
    /// reactant `@`/`@@` do not restrict matching.
    Rdkit,
}

impl TemplateProfile {
    pub(super) fn profile(self) -> Profile {
        match self {
            Self::Native => Profile::Native,
            Self::Rdkit => Profile::Rdkit,
        }
    }
}

/// One reactant slot of one template.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct TemplateSlot {
    /// Template index, in construction order.
    pub template: usize,
    /// Reactant-template index within that template (RDKit's `which`).
    pub slot: usize,
}

/// A template that can run on a molecule pool, with the candidates per slot.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct TemplateApplicability {
    /// Template index, in construction order.
    pub template: usize,
    /// For every reactant slot, the ascending pool indices of the molecules
    /// that match it (taken over the template variants whose slots are all
    /// filled). Every list is non-empty.
    pub candidates: Vec<Vec<usize>>,
}

/// A template that failed to compile while building a [`ReactionTemplateSet`].
#[derive(Debug)]
pub struct TemplateSetError {
    /// Position of the template in the input sequence.
    pub index: usize,
    /// The compile error for that template.
    pub error: TransformError,
}

impl std::fmt::Display for TemplateSetError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "reaction template {}: {}", self.index, self.error)
    }
}

impl std::error::Error for TemplateSetError {}

/// The reactant queries of a [`ReactionTemplateSet`] that accept one
/// molecule (opaque; only meaningful for the set that produced it).
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct MoleculeHits(Vec<usize>);

impl MoleculeHits {
    /// Whether the molecule matched no reactant slot.
    pub fn is_empty(&self) -> bool {
        self.0.is_empty()
    }
}

/// One compiled reactant query: `(template, variant, slot)`.
#[derive(Clone, Copy, Debug)]
struct SlotEntry {
    template: u32,
    variant: u32,
    slot: u32,
    /// The SmartsSet answer is not final: the slot carries stereo that is
    /// checked on the full embedding.
    verify: bool,
    /// Under the RDKit profile, the query uses ring primitives whose answer
    /// on cage molecules comes from RDKit's ring model.
    ring_model: bool,
}

/// Reaction templates compiled once and judged against many molecules.
///
/// ```
/// use chematic_rxn::{ReactionTemplateSet, TemplateProfile, TemplateSlot};
///
/// let set = ReactionTemplateSet::from_smirks(
///     [
///         "[C:1](=[O:2])[OH].[N;H2:3]>>[C:1](=[O:2])[N:3]", // amide coupling
///         "[c:1][Br].[c:2]B(O)O>>[c:1][c:2]",               // Suzuki
///     ],
///     TemplateProfile::Native,
/// )
/// .unwrap();
/// let acid = chematic_smiles::parse("CC(=O)O").unwrap();
/// let amine = chematic_smiles::parse("CCN").unwrap();
/// assert_eq!(
///     set.reactant_slots(&acid),
///     vec![TemplateSlot { template: 0, slot: 0 }]
/// );
/// let runnable = set.applicable_to_pool(&[&acid, &amine]);
/// assert_eq!(runnable.len(), 1);
/// assert_eq!(runnable[0].template, 0);
/// assert_eq!(runnable[0].candidates, vec![vec![0], vec![1]]);
/// ```
#[derive(Clone)]
pub struct ReactionTemplateSet {
    templates: Vec<Arc<PreparedReaction>>,
    profile: TemplateProfile,
    /// Per template, per variant: the number of reactant slots.
    variant_slots: Vec<Vec<u32>>,
    entries: Vec<SlotEntry>,
    set: SmartsSet,
}

impl std::fmt::Debug for ReactionTemplateSet {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("ReactionTemplateSet")
            .field("templates", &self.templates.len())
            .field("reactant_queries", &self.entries.len())
            .field("profile", &self.profile)
            .finish()
    }
}

impl ReactionTemplateSet {
    /// Parse and compile SMIRKS templates. Fails on the first template that
    /// does not compile, reporting its position.
    pub fn from_smirks<I, S>(
        templates: I,
        profile: TemplateProfile,
    ) -> Result<Self, TemplateSetError>
    where
        I: IntoIterator<Item = S>,
        S: AsRef<str>,
    {
        let rdkit_reading = profile == TemplateProfile::Rdkit;
        let prepared = templates
            .into_iter()
            .enumerate()
            .map(|(index, s)| {
                PreparedReaction::new_with_reading(s.as_ref(), rdkit_reading)
                    .map(Arc::new)
                    .map_err(|error| TemplateSetError { index, error })
            })
            .collect::<Result<Vec<_>, _>>()?;
        Ok(Self::new(prepared, profile))
    }

    /// Compile already-prepared templates. Under [`TemplateProfile::Rdkit`],
    /// templates prepared with [`PreparedReaction::new`] keep chematic's
    /// reading of SMARTS-only `@`/`@@` (they must parse there); use
    /// [`Self::from_smirks`] to read them as RDKit does.
    pub fn new(templates: Vec<Arc<PreparedReaction>>, profile: TemplateProfile) -> Self {
        let mut entries = Vec::new();
        let mut queries = Vec::new();
        let mut variant_slots = Vec::with_capacity(templates.len());
        for (t, prepared) in templates.iter().enumerate() {
            let variants = variants_of(prepared);
            let mut slots = Vec::with_capacity(variants.len());
            for (v, variant) in variants.iter().enumerate() {
                let qs = slot_queries(variant, profile.profile());
                slots.push(qs.len() as u32);
                let chirality = variant.has_stereo && profile == TemplateProfile::Native;
                for (s, query) in qs.iter().enumerate() {
                    let template = &variant.rxn.reactants[s];
                    let verify = (chirality
                        && template
                            .atoms()
                            .any(|(_, a)| a.chirality != Chirality::None))
                        || (variant.has_ez_stereo
                            && profile == TemplateProfile::Native
                            && template
                                .bonds()
                                .any(|(_, b)| matches!(b.order, BondOrder::Up | BondOrder::Down)));
                    entries.push(SlotEntry {
                        template: t as u32,
                        variant: v as u32,
                        slot: s as u32,
                        verify,
                        ring_model: profile == TemplateProfile::Rdkit
                            && query_uses_ring_model(query),
                    });
                    queries.push(query.clone());
                }
            }
            variant_slots.push(slots);
        }
        let set = SmartsSet::new(queries).with_config(reaction_match_config());
        Self {
            templates,
            profile,
            variant_slots,
            entries,
            set,
        }
    }

    /// Number of templates.
    pub fn len(&self) -> usize {
        self.templates.len()
    }

    /// Whether the set holds no template.
    pub fn is_empty(&self) -> bool {
        self.templates.is_empty()
    }

    /// The semantics this set follows.
    pub fn profile(&self) -> TemplateProfile {
        self.profile
    }

    /// The compiled template at `index`.
    pub fn template(&self, index: usize) -> Option<&Arc<PreparedReaction>> {
        self.templates.get(index)
    }

    /// Number of reactant slots of template `index`.
    pub fn reactant_count(&self, index: usize) -> Option<usize> {
        self.variant_slots
            .get(index)
            .and_then(|v| v.first())
            .map(|&n| n as usize)
    }

    /// The reactant queries that accept `mol`, kept opaque so callers can
    /// compute them in parallel and then combine them with
    /// [`Self::slots_of`] or [`Self::applicable_from_hits`].
    pub fn hits(&self, mol: &Molecule) -> MoleculeHits {
        MoleculeHits(self.matching_entries(mol))
    }

    /// Every `(template, slot)` whose reactant template matches `mol`, in
    /// ascending order. For one template this is RDKit's
    /// `isMoleculeReactantOfReaction(rxn, mol, which)` list.
    pub fn reactant_slots(&self, mol: &Molecule) -> Vec<TemplateSlot> {
        self.slots_of(&self.hits(mol))
    }

    /// [`Self::reactant_slots`] from precomputed [`MoleculeHits`].
    pub fn slots_of(&self, hits: &MoleculeHits) -> Vec<TemplateSlot> {
        let mut out: Vec<TemplateSlot> = hits
            .0
            .iter()
            .map(|&e| {
                let e = self.entries[e];
                TemplateSlot {
                    template: e.template as usize,
                    slot: e.slot as usize,
                }
            })
            .collect();
        out.sort_unstable();
        out.dedup();
        out
    }

    /// Ascending indices of the templates `mol` is a reactant of (it matches
    /// at least one reactant slot): RDKit's `IsMoleculeReactant`.
    pub fn reactant_of(&self, mol: &Molecule) -> Vec<usize> {
        let mut out: Vec<usize> = self
            .reactant_slots(mol)
            .into_iter()
            .map(|s| s.template)
            .collect();
        out.dedup();
        out
    }

    /// Templates that can run on `pool`: some variant has every reactant
    /// slot matched by at least one pool molecule (a molecule may fill
    /// several slots, as when it is passed more than once to
    /// `run_reactants`). Ascending by template.
    pub fn applicable_to_pool(&self, pool: &[&Molecule]) -> Vec<TemplateApplicability> {
        let hits: Vec<MoleculeHits> = pool.iter().map(|m| self.hits(m)).collect();
        self.applicable_from_hits(&hits)
    }

    /// [`Self::applicable_to_pool`] from per-molecule [`MoleculeHits`]
    /// (pool index = position in `hits`).
    pub fn applicable_from_hits(&self, hits: &[MoleculeHits]) -> Vec<TemplateApplicability> {
        // Per template, per variant, per slot: matching pool indices.
        let mut by_slot: FxHashMap<(u32, u32, u32), Vec<usize>> = FxHashMap::default();
        for (m, entries) in hits.iter().enumerate() {
            for &e in &entries.0 {
                let e = self.entries[e];
                by_slot
                    .entry((e.template, e.variant, e.slot))
                    .or_default()
                    .push(m);
            }
        }
        let mut touched: Vec<u32> = by_slot.keys().map(|k| k.0).collect();
        touched.sort_unstable();
        touched.dedup();
        let mut out = Vec::new();
        for t in touched {
            let mut candidates: Option<Vec<Vec<usize>>> = None;
            for (v, &n) in self.variant_slots[t as usize].iter().enumerate() {
                let lists: Option<Vec<&Vec<usize>>> =
                    (0..n).map(|s| by_slot.get(&(t, v as u32, s))).collect();
                let Some(lists) = lists else { continue };
                let acc = candidates.get_or_insert_with(|| vec![Vec::new(); n as usize]);
                for (slot, list) in acc.iter_mut().zip(lists) {
                    slot.extend_from_slice(list);
                }
            }
            if let Some(mut candidates) = candidates {
                for slot in &mut candidates {
                    slot.sort_unstable();
                    slot.dedup();
                }
                out.push(TemplateApplicability {
                    template: t as usize,
                    candidates,
                });
            }
        }
        out
    }

    /// Indices into `entries` of the reactant queries that accept `mol`.
    fn matching_entries(&self, mol: &Molecule) -> Vec<usize> {
        let views = aromatic_views(&[mol]);
        let perceived = perceived_refs(&[mol], &views);
        let target = perceived[0];
        let profile = self.profile.profile();
        let cage = self.profile == TemplateProfile::Rdkit && !rdkit_ring_model_is_sssr(target);
        let mut out = Vec::new();
        let mut decided = vec![false; self.entries.len()];
        if cage {
            // Ring queries on a cage are answered by RDKit's ring model,
            // which the set's screens do not know: decide them directly.
            for (i, e) in self.entries.iter().enumerate() {
                if e.ring_model {
                    decided[i] = true;
                    if self.slot_accepts(e, target, profile) {
                        out.push(i);
                    }
                }
            }
        }
        self.set.for_each_match(target, |i| {
            if decided[i] {
                return;
            }
            let e = &self.entries[i];
            if !e.verify || self.slot_accepts(e, target, profile) {
                out.push(i);
            }
        });
        out.sort_unstable();
        out
    }

    /// The per-slot part of `find_matches`: some embedding of the slot's
    /// query passes the slot's stereo checks.
    fn slot_accepts(&self, e: &SlotEntry, target: &Molecule, profile: Profile) -> bool {
        let prepared = &self.templates[e.template as usize];
        let variant = variants_of(prepared)[e.variant as usize];
        let slot = e.slot as usize;
        let query = &slot_queries(variant, profile)[slot];
        let template = &variant.rxn.reactants[slot];
        let accepted = |m: &FxHashMap<usize, AtomIdx>| {
            (!variant.has_stereo
                || profile != Profile::Native
                || smirks_chirality_ok(template, target, m))
                // RDKit matches without the reactant template's `/` `\`.
                && (!variant.has_ez_stereo
                    || profile != Profile::Native
                    || smirks_ez_stereo_ok(template, target, m, true))
        };
        if e.ring_model && !rdkit_ring_model_is_sssr(target) {
            // RDKit's ring model on a cage: the parity matcher decides.
            return match_query(query, target, None, profile, &reaction_match_config())
                .is_some_and(|matches| matches.iter().any(accepted));
        }
        // Stop at the first embedding that passes the stereo checks instead
        // of enumerating every (non-uniquified) embedding first.
        let mut found = false;
        let mut map: FxHashMap<usize, AtomIdx> = FxHashMap::default();
        chematic_smarts::for_each_embedding_until(
            query,
            target,
            &reaction_match_config(),
            |mapping| {
                map.clear();
                map.extend(mapping.iter().enumerate().map(|(q, &t)| (q, AtomIdx(t))));
                found = accepted(&map);
                !found
            },
        );
        found
    }
}

pub(super) fn variants_of(prepared: &PreparedReaction) -> Vec<&PreparedReaction> {
    match &prepared.variants {
        Some(variants) => variants.iter().collect(),
        None => vec![prepared],
    }
}

fn slot_queries(prepared: &PreparedReaction, profile: Profile) -> &[QueryMolecule] {
    match (profile, &prepared.rdkit_queries) {
        (Profile::Rdkit, Some(rdkit)) => rdkit,
        _ => &prepared.queries,
    }
}

#[cfg(test)]
mod accessor_tests {
    use super::*;

    #[test]
    fn accessors_debug_and_compile_errors_render() {
        let set =
            ReactionTemplateSet::from_smirks(["[C:1][OH:2]>>[C:1][O:2]C"], TemplateProfile::Rdkit)
                .unwrap();
        assert!(!set.is_empty());
        assert_eq!(set.profile(), TemplateProfile::Rdkit);
        let debug = format!("{set:?}");
        assert!(debug.contains("ReactionTemplateSet") && debug.contains("templates: 1"));

        let empty = ReactionTemplateSet::new(Vec::new(), TemplateProfile::Native);
        assert!(empty.is_empty());
        assert_eq!(empty.profile(), TemplateProfile::Native);

        let error = ReactionTemplateSet::from_smirks(
            ["[C:1]>>[C:1]O", "not a reaction"],
            TemplateProfile::Native,
        )
        .unwrap_err();
        assert_eq!(error.index, 1);
        assert!(error.to_string().starts_with("reaction template 1: "));
    }
}
