//! `chematic-chem` — molecular descriptors for chematic.
//!
//! Molecular descriptor functions take a `&Molecule` reference; descriptor-space
//! distance helpers accept caller-supplied numeric vectors.
//! Values are approximate; calibrated against RDKit defaults.

#![forbid(unsafe_code)]

pub mod abbreviations;
pub mod activity_cliff;
pub mod admet;
pub mod alerts;
pub mod atropisomer;
pub mod bond_fragment;
pub mod bottcher;
pub mod brics;
pub mod bridgeheads;
pub mod cache;
pub mod canonical;
pub mod checked_distance_matrix;
pub mod cip;
pub mod condensed;
pub mod core_replacement;
pub mod descriptor_distances;
pub mod descriptors;
pub mod diversity;
pub mod drug_score;
pub mod esol;
pub mod estate;
pub mod formula;
pub mod gasteiger;
pub mod genotox;
pub mod hash;
mod heavy_graph;
pub mod hydrogen;
pub mod ifg;
pub mod isotope_approx;
pub mod isotope_distribution;
mod isotope_formula;
mod isotope_grouped;
mod isotope_sort;
pub mod mordred;
pub mod rdkit_sa_score;
pub use bridgeheads::{Bridgehead, bridgehead_atoms, find_bridgeheads, num_bridgehead_atoms_v3};
pub use isotope_formula::calc_mol_formula_with_isotopes;
pub use rdkit_sa_score::{
    RdkitSaScoreError, SaScoreTable, rdkit_sa_score, rdkit_sa_score_with_table,
};
pub mod iupac_parse;
pub mod iupac_stereo;
pub mod logd;
pub mod meso_stereo_group;
pub mod mlp;
pub mod mmff94_bci;
pub mod mmp;
pub mod named_groups;
#[cfg(feature = "serde")]
pub mod nmr;
pub mod nmr_predict;
mod nmr_splitting;
pub mod parent;
pub mod pka;
pub mod qed;
pub mod rdkit_descriptor_list;
mod rdkit_graph;
pub mod recap;
pub mod resonance;
pub mod rgroup;
pub mod sa_score;
pub mod salt_remover;
pub mod scaffold;
pub mod scaffold_split;
pub mod screening;
pub mod smarts_stereo;
pub mod standardize;
pub mod stereo;
pub mod stereo_group_alternatives;
pub mod stereo_group_inversion;
pub mod substruct_edit;
pub mod substruct_library;
pub mod tautomer;
pub mod tetrahedral_cleanup;
pub mod topo_descriptors;
pub mod vsa;
pub mod workflow;
pub mod xlogp3;

pub use checked_distance_matrix::{
    MAX_NATIVE_DISTANCE_ATOMS, MAX_NATIVE_DISTANCE_BONDS, MAX_NATIVE_DISTANCE_ENTRIES,
    NativeDistanceMatrixError, NativeDistanceMatrixLimits, try_topological_distance_matrix,
    try_topological_distance_matrix_with_limits,
};
pub use cip::{
    AtropisomerCip, CipAssignment, CipMode, CipModeAssignment, CipModeError, CipUnresolvedReason,
    CumuleneEzAssignment, DoubleBondCip, EzCompleteness, assign_accurate_cip_with_bond_labels,
    assign_accurate_cip_with_double_bond_labels, assign_accurate_double_bond_cip,
    assign_atropisomer_cip, assign_cip, assign_cip_legacy, assign_cip_with_mode,
    assign_cumulene_ez, assign_ez_bonds, assign_ez_bonds_with_mode,
    cip_label_depends_on_kekule_spelling, cip_label_depends_on_smiles_spelling, ez_completeness,
    rdkit_canonical_atom_ranks, tetrahedral_stereo_neighbors,
};
pub use descriptors::{
    Bcut2D, CarbonTypes, DistanceDescriptorBundle, InformationContent, RingBundle,
    aromatic_ring_count, autocorr_2d, balaban_j, bcut2d, calc_mol_formula, carbon_types,
    cns_mpo_from_parts, cns_mpo_score, distance_descriptor_bundle, egan_passes, exact_mass,
    formal_charge_per_atom, formal_charge_sum, fraction_rotatable_bonds, fsp3, geary_autocorr,
    ghose_passes, hall_kier_alpha, hba_count, hba_count_lipinski, hbd_count, heavy_atom_count,
    hybridization_per_atom, implicit_hcount_per_atom, information_content, ipc, lead_like_passes,
    lipinski_passes, logp_and_mr, logp_crippen, logp_crippen_per_atom, mcf_passes, mde_carbon,
    mmff94_charges, molar_refractivity, molecular_weight, moran_autocorr, mqn, mr_per_atom,
    num_aliphatic_heterocycles, num_aliphatic_rings, num_amide_bonds, num_aromatic_heterocycles,
    num_bridgehead_atoms, num_bromines, num_carbons, num_chlorines, num_ester_bonds, num_fluorines,
    num_heteroatoms, num_hydrogens, num_iodines, num_nitrogens, num_oxygens, num_phosphorus,
    num_saturated_heterocycles, num_saturated_rings, num_spiro_atoms, num_stereocenters,
    num_sulfurs, num_unspecified_stereocenters, pfizer_3_75_passes, potential_stereocenter_indices,
    rdkit_aromatic_ring_count, rdkit_hba_count, rdkit_molecular_weight, rdkit_num_rings,
    rdkit_single_bond_radius, rdkit_tpsa, reos_passes, ring_bundle, ring_count, ring_system_count,
    ro3_passes, rotatable_bond_atom_pairs, rotatable_bond_count, tpsa, tpsa_including_s_and_p,
    tpsa_per_atom, try_balaban_j, try_ipc, usrcat, veber_passes,
};
pub use iupac_parse::{NameReading, name_to_mol, name_to_mol_report};
pub use iupac_stereo::iupac_name_stereo;
#[cfg(feature = "serde")]
pub use nmr::{NmrDiagnostic, NmrLimits, NmrPeak, NmrSpectrum, NmrValidation, validate_nmr_json};
pub use nmr_predict::{
    NMR_SHIFT_MAX_ATOMS, NMR_SHIFT_METHOD, NmrNucleus, NmrShiftReport, NmrTooLarge,
    ShiftPrediction, ShiftRefusal, UnsupportedShift, predict_nmr_shifts,
};
pub use nmr_splitting::{
    CouplingKind, H1Coupling, H1Signal, H1SplittingReport, NMR_SPLITTING_METHOD,
    predict_h1_splitting,
};
pub use screening::{ScreeningError, enrichment_factors};

pub use abbreviations::{abbreviations, expand_abbreviation};
pub use activity_cliff::{ActivityCliff, activity_cliffs};
pub use admet::{
    AdmetProfile, BoiledEggProfile, ClearanceClass, admet_profile, ames_alerts, ames_passes,
    ames_risk_score, bbb_passes, bbb_score, bbb_score_from_parts, boiled_egg, boiled_egg_from,
    caco2_permeability, caco2_precomputed, clearance_class, clearance_score,
    cyp3a4_inhibition_risk, cyp3a4_precomputed, herg_risk_precomputed, herg_risk_score,
    ppb_percent,
};
pub use alerts::{
    PainsFamily, brenk_matches, brenk_matches_checked, brenk_matches_detailed, brenk_passes,
    brenk_passes_and_matches, pains_family, pains_matches, pains_matches_checked,
    pains_matches_detailed, pains_matches_detailed_in, pains_passes, pains_passes_and_matches,
};
pub use atropisomer::{AtropisomerType, assign_atropisomer_chirality, detect_atropisomers};
pub use brics::{BricsConfig, brics_bonds, brics_fragments, brics_fragments_with_config};
pub use cache::{DescriptorCache, DescriptorEntry};
pub use canonical::{CanonicalMode, canonical_smiles_mode};
pub use condensed::{CondensedError, parse_condensed};
pub use diversity::{
    butina_cluster, butina_cluster_by, butina_cluster_distances, butina_cluster_neighbors,
    maxmin_picks, maxmin_picks_by, maxmin_picks_from_by,
};
pub use drug_score::drug_score;
pub use esol::esol_solubility;
pub use estate::{estate_all, estate_indices, max_estate, min_estate, sum_estate};
pub use formula::{FormulaParseError, parse_formula};
pub use gasteiger::{
    ChargeExtrema, GasteigerError, GasteigerOptions, GasteigerResult, MAX_GASTEIGER_ITERATIONS,
    gasteiger_charges, gasteiger_charges_with,
};
pub use genotox::{
    GenotoxApplicability, GenotoxConfidence, GenotoxFinding, GenotoxMotifKind,
    GenotoxReactivityReport, genotox_reactivity,
};
pub use hash::{are_identical, mol_hash, stable_are_identical};
pub use hydrogen::{
    add_hydrogens, add_stereocenter_hydrogens, atoms_kept_by_remove_hydrogens, remove_hydrogens,
};
pub use ifg::{FunctionalGroup, identify_functional_groups};
pub use isotope_approx::{
    ApproximateIsotopeDistribution, ApproximateIsotopeError, ApproximateIsotopeOptions,
    ApproximateIsotopePeak, isotope_distribution_approximate,
    isotope_distribution_approximate_with_mass_lookup,
    isotope_distribution_approximate_with_mass_lookups,
};
pub use isotope_distribution::{
    IsotopeDistributionError, isotope_distribution, isotope_distribution_checked,
    isotope_distribution_checked_with_mass_lookup, isotope_distribution_checked_with_mass_lookups,
};
pub use logd::{logd_from_logp, logd_profile, logd_simple};
pub use mlp::{MLP_SOLUBILITY_TRAINED, mlp_solubility};
pub use mmff94_bci::{
    LegacyMmff94ChargeError, MmffType, assign_mmff94_type, mmff94_charges_bci,
    mmff94_charges_typed, try_mmff94_charges_bci,
};
pub use mmp::{MmpPair, MmsMember, MmsSeries, find_mmp, find_mms};
pub use named_groups::{NamedGroup, detect_named_functional_groups};
pub use parent::{
    AbstainReason, InvalidInputReason, ParentAudit, ParentComputationStatus, ParentResult,
    super_parent,
};
pub use pka::{PkaSite, PkaSiteType, pka_acid, pka_base, pka_both, predict_pka};
pub use qed::{
    QED_WEIGHT_MAX, QED_WEIGHT_MEAN, QED_WEIGHT_NONE, QedProperties, qed, qed_desirabilities,
    qed_from_properties, qed_properties, qed_weighted, qed_with_bundle,
};
pub use rdkit_descriptor_list::{RDKIT_DESCRIPTOR_NAMES, rdkit_descriptor_map, rdkit_descriptors};
pub use rdkit_graph::{GraphDescriptorError, ipc_exact, ipc_exact_coefficients};
pub use recap::{recap_breakable_bond_count, recap_fragment};
pub use resonance::{
    LocalResonanceError, LocalResonanceLimits, LocalResonanceReport, LocalResonanceStatus,
    Resonance, ResonanceError, ResonanceOptions, ResonanceStatus, enumerate_local_cation_resonance,
    enumerate_resonance,
};
pub use rgroup::{
    LabeledRGroupResult, PreparedRGroupCore, RGroupError, RGroupResult, rgroup_decompose,
    rgroup_decompose_labeled,
};
pub use sa_score::{approximate_sa_score, approximate_sa_score_with_bundle};
pub use scaffold::{
    ScaffoldNetwork, generic_murcko_scaffold, murcko_scaffold, scaffold_network,
    scaffold_network_with_counts, schuffenhauer_parents,
};
pub use standardize::{
    CleanupError, FragmentDecision, FragmentPolicy, FragmentRecord, FragmentSnapshot,
    MoleculeSnapshot, PipelineStatus, RdkitParentError, StandardizationPipeline,
    StandardizationReport, StandardizationStep, StandardizationStepReport, StandardizationWarning,
    StandardizeOptions, TransformationRecord, ZwitterionHandling, charge_parent, cleanup,
    cleanup_checked, cleanup_unchecked, fragment_parent, has_zwitterion, isotope_parent,
    largest_fragment, native_charge_parent, native_fragment_parent, neutralize_charges,
    normalize_groups, normalize_zwitterion, prefer_organic, rdkit_charge_parent,
    rdkit_fragment_parent, rdkit_isotope_parent, rdkit_largest_fragment, rdkit_stereo_parent,
    rdkit_super_parent, rdkit_tautomer_parent, rdkit_uncharge, reionize, remove_isotopes,
    remove_stereo, select_fragment, standardize, stereo_parent, uncharge,
};
pub use stereo::{
    assign_complete_stereochemistry, enumerate_carbon_stereoisomers, enumerate_stereoisomers,
    invert_stereocenter,
};
pub use tautomer::{
    AppliedTransform, ScoreContribution, TautomerAuditRecord, TautomerConfig, TautomerLimits,
    TautomerRuleId, TautomerScoreTerm, canonical_tautomer, canonical_tautomer_checked,
    canonical_tautomer_with_config, enumerate_tautomers, enumerate_tautomers_with_config,
    native_canonical_tautomer, tautomer_parent,
};
pub use topo_descriptors::{
    TopologyBundle, bertz_ct, chi_all, chi0, chi0v, chi1, chi1v, chi2, chi2v, chi3, chi3v, chi4,
    chi4v, eccentric_connectivity_index, graph_diameter, graph_eccentricities, graph_radius,
    gravitational_index, gutman_mti, hosoya_index, kappa_all, kappa1, kappa2, kappa3, labute_asa,
    labute_asa_per_atom, num_valence_electrons, padmakar_ivan_index, petitjean_index, randic_index,
    rdkit_n_outer_elecs, schultz_mti, topological_distance_matrix, topology_bundle, vabc,
    wiener_index, zagreb_index_m1, zagreb_index_m2,
};
pub use vsa::{estate_vsa, peoe_vsa, slogp_vsa, smr_vsa};
pub use workflow::{
    CompareOptions, DescriptorDelta, DescriptorSummary, FilterSummary, FunctionalGroupSummary,
    MoleculeComparison, MoleculeReport, NamedGroupSummary, PairwiseComparison, ReportOptions,
    ScreenOptions, ScreeningRecord, ScreeningReport, SimilaritySummary, WorkflowError,
    WorkflowLimits, compare_molecules, compare_molecules_with_options, molecule_report,
    molecule_report_with_options, screen_smiles, screen_smiles_with_options,
};
pub use xlogp3::{xlogp3, xlogp3_per_atom};
#[cfg(test)]
mod descriptor_boundary_contract_tests;

#[cfg(all(test, feature = "serde"))]
mod interchange_boundary_contract_tests;

pub use stereo_group_inversion::{StereoGroupInversionError, invert_stereo_group};

pub use stereo_group_alternatives::{
    MAX_STEREO_GROUP_ALTERNATIVE_ATOMS, MAX_STEREO_GROUP_ALTERNATIVE_BONDS,
    MAX_STEREO_GROUP_ALTERNATIVES, StereoGroupAlternatives, StereoGroupAlternativesError,
    enumerate_stereo_group_alternatives,
};

pub use meso_stereo_group::{
    MAX_MESO_GROUP_ATOMS, MAX_MESO_GROUP_BONDS, MAX_MESO_GROUP_VISITS, MesoStereoGroupError,
    MesoStereoGroupReduction, MesoStereoWitness, reduce_meso_stereo_group,
};

pub use tetrahedral_cleanup::{
    TetrahedralCleanupError, TetrahedralStereoCleanup, remove_redundant_tetrahedral_stereo,
};

/// Compiles the Rust examples in this crate's README as doctests.
#[cfg(doctest)]
#[doc = include_str!("../README.md")]
struct ReadmeDoctests;
