//! All chematic-chem integration tests in one binary, so the crate and its
//! dependencies are linked once instead of once per file.

#[path = "algebraic_round_trip_laws.rs"]
mod algebraic_round_trip_laws;
#[path = "bond_fragment_size_refusal_contract.rs"]
mod bond_fragment_size_refusal_contract;
#[path = "brics_default_contract.rs"]
mod brics_default_contract;
#[path = "cache_reput_mqn_ring_triple_contract.rs"]
mod cache_reput_mqn_ring_triple_contract;
#[path = "canonical_idempotency_corpus_standardized.rs"]
mod canonical_idempotency_corpus_standardized;
#[path = "canonical_stereo_d0_cip_multiset_invariance.rs"]
mod canonical_stereo_d0_cip_multiset_invariance;
#[path = "charge_and_crippen_typing_contract.rs"]
mod charge_and_crippen_typing_contract;
#[path = "cip_bond_labels_contract.rs"]
mod cip_bond_labels_contract;
#[path = "cip_dative_bonds.rs"]
mod cip_dative_bonds;
#[path = "cip_dative_position_regression.rs"]
mod cip_dative_position_regression;
#[path = "cip_isotope_sequence_rule_regression.rs"]
mod cip_isotope_sequence_rule_regression;
#[path = "cip_lone_pair_ring_centre_rdkit_reading.rs"]
mod cip_lone_pair_ring_centre_rdkit_reading;
#[path = "cip_phosphorus_hydrogen_and_pseudoasymmetric.rs"]
mod cip_phosphorus_hydrogen_and_pseudoasymmetric;
#[path = "cip_wildcard_regression.rs"]
mod cip_wildcard_regression;
#[path = "cleanup_direction_contract.rs"]
mod cleanup_direction_contract;
#[path = "cleanup_metal_hydrogen.rs"]
mod cleanup_metal_hydrogen;
#[path = "cleanup_public_contract.rs"]
mod cleanup_public_contract;
#[path = "cleanup_square_planar_cut_contract.rs"]
mod cleanup_square_planar_cut_contract;
#[path = "cns_mpo_boundary_contract.rs"]
mod cns_mpo_boundary_contract;
#[path = "condensed_functional_group_contract.rs"]
mod condensed_functional_group_contract;
#[path = "core_replacement_error_contract.rs"]
mod core_replacement_error_contract;
#[path = "cross_binding_contract.rs"]
mod cross_binding_contract;
#[path = "descriptor_cache_contract.rs"]
mod descriptor_cache_contract;
#[path = "descriptor_contract.rs"]
mod descriptor_contract;
#[path = "descriptor_distances.rs"]
mod descriptor_distances;
#[path = "diagnostic_boundary_contract.rs"]
mod diagnostic_boundary_contract;
#[path = "drug_score_pathological.rs"]
mod drug_score_pathological;
#[path = "empty_input_guards_contract.rs"]
mod empty_input_guards_contract;
#[path = "error_display_contract.rs"]
mod error_display_contract;
#[path = "formula_error_display_contract.rs"]
mod formula_error_display_contract;
#[path = "formula_overflow_contract.rs"]
mod formula_overflow_contract;
#[path = "gasteiger_inputs_contract.rs"]
mod gasteiger_inputs_contract;
#[path = "gasteiger_light_metal_parameters_contract.rs"]
mod gasteiger_light_metal_parameters_contract;
#[path = "generated_library_sweep.rs"]
mod generated_library_sweep;
#[path = "graph_descriptor_bond_type_contract.rs"]
mod graph_descriptor_bond_type_contract;
#[path = "hydrogen_count_contract.rs"]
mod hydrogen_count_contract;
#[path = "hydrogen_metadata_contract.rs"]
mod hydrogen_metadata_contract;
#[path = "hydrogen_stereo_group_remap.rs"]
mod hydrogen_stereo_group_remap;
#[path = "isotope_formula.rs"]
mod isotope_formula;
#[path = "issue415_fused_heteroaromatic_holdout.rs"]
mod issue415_fused_heteroaromatic_holdout;
#[path = "iupac_common_molecules.rs"]
mod iupac_common_molecules;
#[path = "local_cation_resonance.rs"]
mod local_cation_resonance;
#[path = "meso_stereo_group.rs"]
mod meso_stereo_group;
#[path = "metal_disconnect_bond_direction_contract.rs"]
mod metal_disconnect_bond_direction_contract;
#[path = "metal_disconnect_holdout.rs"]
mod metal_disconnect_holdout;
#[path = "mmp_cut_orientation_contract.rs"]
mod mmp_cut_orientation_contract;
#[path = "moran_atom_order_invariance.rs"]
mod moran_atom_order_invariance;
#[path = "name_to_mol.rs"]
mod name_to_mol;
#[path = "native_descriptor_fallback_contract.rs"]
mod native_descriptor_fallback_contract;
#[path = "native_distance_matrix.rs"]
mod native_distance_matrix;
#[path = "nmr_predict.rs"]
mod nmr_predict;
#[path = "nontetrahedral_inversion.rs"]
mod nontetrahedral_inversion;
#[path = "normalize_groups_followup.rs"]
mod normalize_groups_followup;
#[path = "normalize_sulfite_mapped_nitro.rs"]
mod normalize_sulfite_mapped_nitro;
#[path = "public_api_stress.rs"]
mod public_api_stress;
#[path = "rdkit_2026_09_graph_descriptor_contract.rs"]
mod rdkit_2026_09_graph_descriptor_contract;
#[path = "rdkit_2026_09_ring_list_contract.rs"]
mod rdkit_2026_09_ring_list_contract;
#[path = "rdkit_canonical_ranks_ez.rs"]
mod rdkit_canonical_ranks_ez;
#[path = "rdkit_reference.rs"]
mod rdkit_reference;
#[path = "rdkit_ring_version_contract.rs"]
mod rdkit_ring_version_contract;
#[path = "rdkit_tpsa_sign.rs"]
mod rdkit_tpsa_sign;
#[path = "renumber_stereo_contract.rs"]
mod renumber_stereo_contract;
#[path = "replace_substructs_error_display_contract.rs"]
mod replace_substructs_error_display_contract;
#[path = "resonance_general_contract.rs"]
mod resonance_general_contract;
#[path = "salt_catalog_contract.rs"]
mod salt_catalog_contract;
#[path = "scaffold_hetero_hydrogen.rs"]
mod scaffold_hetero_hydrogen;
#[path = "scaffold_split.rs"]
mod scaffold_split;
#[path = "screening_enrichment.rs"]
mod screening_enrichment;
#[path = "side_bond_replacement_and_tautomer_skeleton.rs"]
mod side_bond_replacement_and_tautomer_skeleton;
#[path = "standardize_salt_and_pipeline_contract.rs"]
mod standardize_salt_and_pipeline_contract;
#[path = "standardize_stereo_table_preservation.rs"]
mod standardize_stereo_table_preservation;
#[path = "stereo_candidate_budget.rs"]
mod stereo_candidate_budget;
#[path = "stereo_group_alternatives.rs"]
mod stereo_group_alternatives;
#[path = "stereo_group_inversion.rs"]
mod stereo_group_inversion;
#[path = "substruct_mol_query_chirality_contract.rs"]
mod substruct_mol_query_chirality_contract;
#[path = "tetrahedral_cleanup.rs"]
mod tetrahedral_cleanup;
#[path = "topology_disconnected_contract.rs"]
mod topology_disconnected_contract;
#[path = "support/upstream_diagnostics.rs"]
mod upstream_diagnostics;
