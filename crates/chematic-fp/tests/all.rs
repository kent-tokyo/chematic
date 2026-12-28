//! All chematic-fp integration tests in one binary, so the crate and its
//! dependencies are linked once instead of once per file.

#[path = "atom_pair_invalid_config_contract.rs"]
mod atom_pair_invalid_config_contract;
#[path = "avalon_edge_order_contract.rs"]
mod avalon_edge_order_contract;
#[path = "chirality_error_display_contract.rs"]
mod chirality_error_display_contract;
#[path = "dynamic_index.rs"]
mod dynamic_index;
#[path = "dynamic_index_error_contract.rs"]
mod dynamic_index_error_contract;
#[path = "ecfp_special_graph_contract.rs"]
mod ecfp_special_graph_contract;
#[path = "empty_and_boundary_fingerprint_contract.rs"]
mod empty_and_boundary_fingerprint_contract;
#[path = "empty_and_invalid_config_guards_contract.rs"]
mod empty_and_invalid_config_guards_contract;
#[path = "erg_empty_similarity_contract.rs"]
mod erg_empty_similarity_contract;
#[path = "error_display_contract.rs"]
mod error_display_contract;
#[path = "feature_patterns.rs"]
mod feature_patterns;
#[path = "fingerprint_input_and_io_edge_contract.rs"]
mod fingerprint_input_and_io_edge_contract;
#[path = "fingerprint_versions.rs"]
mod fingerprint_versions;
#[path = "fold_density.rs"]
mod fold_density;
#[path = "fps_interchange_safety.rs"]
mod fps_interchange_safety;
#[path = "graph_features.rs"]
mod graph_features;
#[path = "layered_invalid_graph_contract.rs"]
mod layered_invalid_graph_contract;
#[path = "legacy_torsion_hydrogen_contract.rs"]
mod legacy_torsion_hydrogen_contract;
#[path = "lsh_lifecycle_contract.rs"]
mod lsh_lifecycle_contract;
#[path = "morgan_stereo_cache_contract.rs"]
mod morgan_stereo_cache_contract;
#[path = "openbabel_fps_contract.rs"]
mod openbabel_fps_contract;
#[path = "pubchem_exocyclic_donor_parity.rs"]
mod pubchem_exocyclic_donor_parity;
#[path = "public_api_stress.rs"]
mod public_api_stress;
#[path = "public_error_contract.rs"]
mod public_error_contract;
#[path = "rdk_configuration_limits_contract.rs"]
mod rdk_configuration_limits_contract;
#[path = "rdk_quadruple_bond_contract.rs"]
mod rdk_quadruple_bond_contract;
#[path = "rdkit_count_and_chiral_fps.rs"]
mod rdkit_count_and_chiral_fps;
#[path = "rdkit_fp_unusual_bond_order_contract.rs"]
mod rdkit_fp_unusual_bond_order_contract;
#[path = "rdkit_layered_config.rs"]
mod rdkit_layered_config;
#[path = "rdkit_macrocycle_fingerprints.rs"]
mod rdkit_macrocycle_fingerprints;
#[path = "rdkit_morgan_aromaticity_error_contract.rs"]
mod rdkit_morgan_aromaticity_error_contract;
#[path = "rdkit_morgan_stable_api_fixtures.rs"]
mod rdkit_morgan_stable_api_fixtures;
#[path = "rdkit_rdk_config.rs"]
mod rdkit_rdk_config;
#[path = "reaction_fp_ecfp4_alias_contract.rs"]
mod reaction_fp_ecfp4_alias_contract;
#[path = "real_corpus_topk.rs"]
mod real_corpus_topk;
#[path = "redundant_atom_ids_contract.rs"]
mod redundant_atom_ids_contract;
#[path = "search_batch.rs"]
mod search_batch;
#[cfg(feature = "snapshot")]
#[path = "segmented_manifest.rs"]
mod segmented_manifest;
#[cfg(feature = "snapshot")]
#[path = "segmented_scan.rs"]
mod segmented_scan;
#[cfg(feature = "snapshot")]
#[path = "snapshot_epoch_139.rs"]
mod snapshot_epoch_139;
#[cfg(feature = "snapshot")]
#[path = "snapshot_scan.rs"]
mod snapshot_scan;
#[path = "sparse_matrix.rs"]
mod sparse_matrix;
#[path = "torsion_diagnostic_boundary.rs"]
mod torsion_diagnostic_boundary;
#[path = "torsion_query_bond_contract.rs"]
mod torsion_query_bond_contract;
#[path = "support/upstream_diagnostics.rs"]
mod upstream_diagnostics;
#[cfg(feature = "snapshot")]
#[path = "verified_snapshot.rs"]
mod verified_snapshot;
