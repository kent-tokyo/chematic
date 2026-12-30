//! `chematic-smarts` — SMARTS query language and VF2 subgraph isomorphism.
//!
//! # Usage
//! ```
//! // (doc example omitted — requires chematic-smiles)
//! ```

#![forbid(unsafe_code)]

pub mod cache;
pub(crate) mod clock;
pub mod cx;
pub mod explain;
pub mod generic;
pub(crate) mod hybridization;
pub(crate) mod match_chirality;
pub mod match_vf2;
pub mod mcs;
pub mod mcs_smarts;
pub mod merge_hydrogens;
pub mod mol_query;
pub mod parser;
pub mod perceived;
pub mod query;
pub mod rdkit_parity_match;
pub mod rdkit_ring_model;
pub mod smarts_writer;

pub use cache::{SmartsCache, named_pattern};
pub use cx::{
    BondRingCount, CxQueryAtomProp, CxRingQuery, CxSmarts, JointRingConstraint, parse_cxsmarts,
    parse_cxsmarts_ring_query,
};
pub use explain::{
    AtomDiagnostic, Cause, Condition, ConditionKind, ConditionSite, ExplainConfig, ExplainStatus,
    ExplanationHighlight, LimitReason, Observation, RewriteConfig, RewriteExample, RewriteOutcome,
    SmartsRewrite, SmartsRewriteReport, SubstructureExplanation, TermCensus,
    compare_smarts_rewrite, explain_smarts, explain_substructure, explain_substructure_perceived,
};
pub use generic::{generic_label_query, query_from_molecule};
pub use hybridization::{rdkit_bond_is_conjugated, rdkit_hybridization};
pub use match_vf2::{
    AnchoredQuerySet, MatchConfig, MatchOutcome, SmartsSet, SmartsSetError, SmartsSetStats,
    find_matches, find_matches_with_config, find_matches_with_rings,
    find_matches_with_rings_and_config, find_matches_with_rings_and_config_checked,
    first_anchored_match_per_atom, for_each_embedding, for_each_embedding_until,
    for_each_embedding_until_pruned, has_match_bounded, has_match_with_config,
};
pub use mcs::{
    AtomCompare, BondCompare, DEFAULT_MAX_SEARCH_NODES, McsAtomComparison, McsBondComparison,
    McsConfig, McsObjective, McsOptionsError, McsOutcome, McsRdkitOptions, McsRingCompare,
    find_mcs, find_mcs_order_exact_checked, find_mcs_rdkit_checked, find_mcs_rdkit_default_checked,
    find_mcs_with_comparison_checked, find_mcs_with_config, find_mcs_with_config_checked,
    find_mcs_with_objective_checked, find_mcs_with_options_checked,
    find_mcs_with_rdkit_any_heavy_checked, find_mcs_with_rdkit_any_heavy_objective_checked,
    find_mcs_with_rdkit_view_checked,
};
pub use mcs_smarts::{McsSmartsError, mcs_query_to_smarts};
pub use merge_hydrogens::{QueryHydrogenError, merge_query_hydrogens};
pub use mol_query::{
    MolMatchOptions, MolStereo, has_substruct_mol, rdkit_query_from_molecule,
    rdkit_query_from_molecule_shared, substruct_matches_mol, substruct_matches_mol_chiral,
    substruct_matches_with_query, substruct_matches_with_query_chiral,
    substruct_matches_with_query_chiral_lazy,
};
pub use parser::{SmartsError, parse_smarts};
pub use perceived::{
    find_match_atom_sets_perceived, find_matches_perceived, has_match_perceived,
    with_perceived_target,
};
pub use query::{
    AtomPrimitive, AtomQuery, BondPrimitive, BondQuery, QueryAtom, QueryBond, QueryMolecule,
};
pub use rdkit_parity_match::{
    RdkitParityConfig, RdkitRingCountModel, find_match_atom_sets_rdkit_parity,
    find_matches_rdkit_parity, has_match_rdkit_parity_bounded,
};
pub use rdkit_ring_model::{
    RdkitParityError, RdkitParityRingModel, RdkitRingModelBudget, build_rdkit_parity_ring_model,
    build_shared_symmetrized_ring_model,
};
pub use smarts_writer::{
    SmartsWriteError, atom_query_to_smarts, bond_query_to_smarts, query_to_smarts,
};

#[cfg(test)]
mod tests;

#[cfg(test)]
mod matching_boundary_contract_tests;

/// Compiles the Rust examples in this crate's README as doctests.
#[cfg(doctest)]
#[doc = include_str!("../README.md")]
struct ReadmeDoctests;
