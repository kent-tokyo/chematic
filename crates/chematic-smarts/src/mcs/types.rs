//! MCS configuration types.

use super::*;

// ---------------------------------------------------------------------------
// Public API types
// ---------------------------------------------------------------------------

/// Atom-level comparison mode for MCS search.
#[derive(Debug, Clone, PartialEq, Eq, Default)]
pub enum AtomCompare {
    /// Atoms match if they share the same atomic number, regardless of aromaticity
    /// (matches RDKit's `rdFMCS.AtomCompare.CompareElements` exactly -- confirmed
    /// against a live oracle, e.g. `[#6]` matches both aromatic and non-aromatic
    /// carbon; RDKit never encodes aromaticity as a per-atom constraint, only via
    /// bond-type queries). This is the default.
    #[default]
    Elements,
    /// Any heavy atom (atomic number > 1) matches any other heavy atom, regardless of
    /// element.  Useful for scaffold hopping across heterocycle series (C↔N, C↔O, etc.).
    AnyHeavyAtom,
    /// Any atom matches any other atom, including hydrogen.
    Any,
}

/// Bond-level comparison mode for MCS search.
#[derive(Debug, Clone, PartialEq, Eq, Default)]
pub enum BondCompare {
    /// Bonds match if they have the same order; a single and an aromatic bond
    /// also match each other. This is the default.
    ///
    /// RDKit's default, `rdFMCS.BondCompare.CompareOrder`. Up to 1.4 it was
    /// `CompareOrderExact`: see [`find_mcs_order_exact_checked`].
    #[default]
    OrderOrAromatic,
    /// Any bond order matches any other bond order.
    Any,
}

/// Atom comparison for [`find_mcs_with_comparison_checked`]: every
/// [`AtomCompare`] mode plus the RDKit FMCS modes that `AtomCompare` lacks.
#[non_exhaustive]
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum McsAtomComparison {
    /// [`AtomCompare::Elements`] (RDKit `CompareElements`).
    #[default]
    Elements,
    /// [`AtomCompare::AnyHeavyAtom`]: heavy atoms only.
    AnyHeavyAtom,
    /// RDKit `CompareAnyHeavyAtom`, as [`find_mcs_with_rdkit_any_heavy_checked`]:
    /// heavy atoms match each other, explicit H matches explicit H.
    RdkitAnyHeavyAtom,
    /// [`AtomCompare::Any`] (RDKit `CompareAny`).
    Any,
    /// RDKit `CompareIsotopes`: atoms match when their isotope labels are
    /// equal (no label counts as 0), whatever their element, as used for
    /// custom atom types written as isotope labels. Query atoms are `[N*]`.
    Isotopes,
}

impl From<&AtomCompare> for McsAtomComparison {
    fn from(compare: &AtomCompare) -> Self {
        match compare {
            AtomCompare::Elements => Self::Elements,
            AtomCompare::AnyHeavyAtom => Self::AnyHeavyAtom,
            AtomCompare::Any => Self::Any,
        }
    }
}

/// Bond comparison for [`find_mcs_with_comparison_checked`]: every
/// [`BondCompare`] mode plus RDKit's `CompareOrderExact`.
#[non_exhaustive]
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum McsBondComparison {
    /// Only equal orders match (RDKit `CompareOrderExact`).
    #[default]
    OrderExact,
    /// [`BondCompare::OrderOrAromatic`]: RDKit `CompareOrder` (its FMCS default): single and aromatic bonds
    /// may match each other; other orders must match exactly (aromatic never
    /// matches double). E.g. benzene and cyclohexane share their ring.
    Order,
    /// [`BondCompare::Any`] (RDKit `CompareAny`).
    Any,
}

impl From<&BondCompare> for McsBondComparison {
    fn from(compare: &BondCompare) -> Self {
        match compare {
            BondCompare::OrderOrAromatic => Self::Order,
            BondCompare::Any => Self::Any,
        }
    }
}

/// [`McsConfig`] with the comparison modes resolved for the search.
pub(crate) struct SearchConfig {
    base: McsConfig,
    pub(crate) atom: McsAtomComparison,
    pub(crate) bond: McsBondComparison,
    /// RDKit FMCS options acting inside the search ([`McsRdkitOptions`]).
    pub(crate) extras: Option<Box<options::Extras>>,
}

impl std::ops::Deref for SearchConfig {
    type Target = McsConfig;

    fn deref(&self) -> &McsConfig {
        &self.base
    }
}

impl SearchConfig {
    pub(crate) fn new(config: &McsConfig) -> Self {
        Self::with(
            config,
            (&config.atom_compare).into(),
            (&config.bond_compare).into(),
        )
    }

    pub(super) fn with(
        config: &McsConfig,
        atom: McsAtomComparison,
        bond: McsBondComparison,
    ) -> Self {
        Self {
            base: config.clone(),
            atom,
            bond,
            extras: None,
        }
    }

    pub(super) fn valences_match(&self, a0: AtomIdx, mi: usize, ai: AtomIdx) -> bool {
        self.extras
            .as_ref()
            .is_none_or(|e| e.valences_match(a0, mi, ai))
    }
}

/// Configuration options for MCS search.
#[derive(Debug, Clone)]
pub struct McsConfig {
    /// If `true`, bond orders must match between molecules. If `false`, any bond order is
    /// accepted (atom-only MCS).
    pub match_bonds: bool,
    /// Minimum number of atoms for a candidate when comparing two or more molecules.
    /// If none reaches `min_atoms`, return an empty `QueryMolecule`.
    pub min_atoms: usize,
    /// Optional time limit in milliseconds.  The search is aborted when the deadline is
    /// reached and the best result found so far is returned.
    pub timeout_ms: Option<u64>,
    /// Maximum number of search nodes. `None` disables this bound. Defaults to
    /// [`DEFAULT_MAX_SEARCH_NODES`].
    pub max_search_nodes: Option<usize>,
    /// Maximum atoms accepted from any input molecule.
    pub max_atoms_per_molecule: usize,
    /// Maximum bonds accepted from any input molecule.
    pub max_bonds_per_molecule: usize,
    /// If `true`, ring atoms can only be matched to ring atoms, and non-ring atoms only
    /// to non-ring atoms.  Prevents chemically meaningless matches across ring boundaries.
    pub ring_matches_ring_only: bool,
    /// If `true`, partial rings are rejected as in RDKit FMCS
    /// `CompleteRingsOnly`: on the input with the fewest bonds, every ring
    /// that a common-subgraph bond selects must be fully present (fusion bonds
    /// shared by two selected rings excepted), ring bonds match only ring
    /// bonds, and a lone ring atom is not a result. Atoms may still match
    /// across ring/chain unless `ring_matches_ring_only` is also set.
    pub complete_rings_only: bool,
    /// Atom-level comparison strategy.  Defaults to [`AtomCompare::Elements`].
    pub atom_compare: AtomCompare,
    /// Bond-level comparison strategy.  Defaults to [`BondCompare::OrderOrAromatic`].
    pub bond_compare: BondCompare,
    /// If `true`, tetrahedral centers with three or more common bonds must have
    /// the same stereochemistry after accounting for ligand order. Smaller
    /// frames require specified chirality. The default ignores chirality.
    pub match_chiral_tag: bool,
    /// If `true`, formal charge must match between atoms. If `false` (default), charge is
    /// ignored -- e.g. a carboxylate `[O-]` matches a neutral `O`. Mirrors `match_chiral_tag`.
    pub match_charge: bool,
    /// If `true`, isotope label must match between atoms (including "no label" only matching
    /// "no label"). If `false` (default), isotope is ignored -- e.g. `[13CH4]` matches `C`.
    /// Mirrors `match_chiral_tag`.
    pub match_isotope: bool,
    /// If `true`, when multiple MCS of the same atom count exist, prefer the one with more bonds.
    /// Defaults to `true` for the atom-first objective. Select
    /// [`McsObjective::BondCount`] to make bonds the primary objective.
    pub maximize_bonds: bool,
}

/// Default search-node bound of [`McsConfig`] (20 million). It is
/// deterministic, unlike a wall-clock limit, and lets pairs that RDKit
/// `FindMCS` (default timeout one hour) finishes in seconds finish too.
pub const DEFAULT_MAX_SEARCH_NODES: usize = 20_000_000;

impl Default for McsConfig {
    fn default() -> Self {
        Self {
            match_bonds: true,
            min_atoms: 1,
            timeout_ms: None,
            max_search_nodes: Some(DEFAULT_MAX_SEARCH_NODES),
            max_atoms_per_molecule: 100_000,
            max_bonds_per_molecule: 200_000,
            ring_matches_ring_only: false,
            complete_rings_only: false,
            atom_compare: AtomCompare::Elements,
            bond_compare: BondCompare::OrderOrAromatic,
            match_chiral_tag: false,
            match_charge: false,
            match_isotope: false,
            maximize_bonds: true,
        }
    }
}

impl McsConfig {
    /// Ring bonds match only ring bonds. Implied by `complete_rings_only`,
    /// as in RDKit FMCS (`BondCompareParameters.CompleteRingsOnly`).
    pub(crate) fn bond_ring_matches_ring_only(&self) -> bool {
        self.ring_matches_ring_only || self.complete_rings_only
    }
}

/// What the MCS search maximizes before resolving ties.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum McsObjective {
    /// Maximize atoms, using `McsConfig::maximize_bonds` for tied atom counts.
    AtomCount,
    /// Maximize bonds first, then prefer more atoms.
    BondCount,
}
