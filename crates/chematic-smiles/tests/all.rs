//! All chematic-smiles integration tests in one binary, so the crate and its
//! dependencies are linked once instead of once per file.

#[path = "added_hydrogen_projection_contract.rs"]
mod added_hydrogen_projection_contract;
#[path = "allene_rewrite.rs"]
mod allene_rewrite;
#[path = "allene_ring_order.rs"]
mod allene_ring_order;
#[path = "annotated_edit_invariance.rs"]
mod annotated_edit_invariance;
#[path = "aromatic_partial_hcount.rs"]
mod aromatic_partial_hcount;
#[path = "atom_order.rs"]
mod atom_order;
#[path = "atom_tag_cache.rs"]
mod atom_tag_cache;
#[path = "atom_tag_visit_order.rs"]
mod atom_tag_visit_order;
#[path = "canonical_budget_error_contract.rs"]
mod canonical_budget_error_contract;
#[path = "canonical_ez_planner_order.rs"]
mod canonical_ez_planner_order;
#[path = "canonical_ez_residual.rs"]
mod canonical_ez_residual;
#[path = "canonical_idempotency_corpus.rs"]
mod canonical_idempotency_corpus;
#[path = "canonical_robustness.rs"]
mod canonical_robustness;
#[path = "canonical_search_agreement.rs"]
mod canonical_search_agreement;
#[path = "canonical_upstream_issues.rs"]
mod canonical_upstream_issues;
#[path = "canonical_wildcard_charge_contract.rs"]
mod canonical_wildcard_charge_contract;
#[path = "canonicalization_invariant_display_contract.rs"]
mod canonicalization_invariant_display_contract;
#[path = "chembl_roundtrip.rs"]
mod chembl_roundtrip;
#[path = "chemistry_problem_contract.rs"]
mod chemistry_problem_contract;
#[path = "cleanup_unsanitized_fallback_contract.rs"]
mod cleanup_unsanitized_fallback_contract;
#[path = "conformer_rms_contract.rs"]
mod conformer_rms_contract;
#[path = "cross_binding_contract.rs"]
mod cross_binding_contract;
#[path = "cx_and_writer_edge_contract.rs"]
mod cx_and_writer_edge_contract;
#[path = "cx_atom_order.rs"]
mod cx_atom_order;
#[path = "cx_bond_order.rs"]
mod cx_bond_order;
#[path = "cx_checked_refusals.rs"]
mod cx_checked_refusals;
#[path = "cx_kekule_contract.rs"]
mod cx_kekule_contract;
#[path = "cx_multivalue_contract.rs"]
mod cx_multivalue_contract;
#[path = "cx_radicals_and_configurations.rs"]
mod cx_radicals_and_configurations;
#[path = "cx_tolerant_index_items_contract.rs"]
mod cx_tolerant_index_items_contract;
#[path = "cx_wavy_stereo.rs"]
mod cx_wavy_stereo;
#[path = "cx_wavy_write.rs"]
mod cx_wavy_write;
#[path = "dative_bond_direction.rs"]
mod dative_bond_direction;
#[path = "deep_graph_stack_safety.rs"]
mod deep_graph_stack_safety;
#[path = "error_display_contract.rs"]
mod error_display_contract;
#[path = "generated_library_sweep.rs"]
mod generated_library_sweep;
#[path = "hard_atom_limit_contract.rs"]
mod hard_atom_limit_contract;
#[path = "identity_index_unstable.rs"]
mod identity_index_unstable;
#[path = "issue455_explicit_h_valence.rs"]
mod issue455_explicit_h_valence;
#[path = "issue769_neutral_valence.rs"]
mod issue769_neutral_valence;
#[path = "kekule_s0_stereo_invariance.rs"]
mod kekule_s0_stereo_invariance;
#[path = "lone_pair_parity_and_ring_closure_order.rs"]
mod lone_pair_parity_and_ring_closure_order;
#[path = "lone_pair_readings.rs"]
mod lone_pair_readings;
#[path = "lone_pair_written_first.rs"]
mod lone_pair_written_first;
#[path = "macrocycle_exocyclic_ez.rs"]
mod macrocycle_exocyclic_ez;
#[path = "mol2_counts_triple_contract.rs"]
mod mol2_counts_triple_contract;
#[path = "molblock_partial_stereo_contract.rs"]
mod molblock_partial_stereo_contract;
#[path = "openchemlib_180_canonical.rs"]
mod openchemlib_180_canonical;
#[path = "parser_boundary_contract.rs"]
mod parser_boundary_contract;
#[path = "parser_security_corpus.rs"]
mod parser_security_corpus;
#[path = "pdb_asymmetric_conect_contract.rs"]
mod pdb_asymmetric_conect_contract;
#[path = "pdb_nontetrahedral_parity.rs"]
mod pdb_nontetrahedral_parity;
#[path = "potential_tetrahedral_indices.rs"]
mod potential_tetrahedral_indices;
#[path = "quadruple_sanitized_model_contract.rs"]
mod quadruple_sanitized_model_contract;
#[path = "rdkit_2026_09_canonical_tautomer_contract.rs"]
mod rdkit_2026_09_canonical_tautomer_contract;
#[path = "rdkit_2026_09_hash_fragment_contract.rs"]
mod rdkit_2026_09_hash_fragment_contract;
#[path = "rdkit_9797_permutations.rs"]
mod rdkit_9797_permutations;
#[path = "rdkit_atom_environment.rs"]
mod rdkit_atom_environment;
#[path = "rdkit_canonical_smiles.rs"]
mod rdkit_canonical_smiles;
#[path = "rdkit_fragment_view_contract.rs"]
mod rdkit_fragment_view_contract;
#[path = "rdkit_graph_queries.rs"]
mod rdkit_graph_queries;
#[path = "rdkit_issue9735_aromatic_valence.rs"]
mod rdkit_issue9735_aromatic_valence;
#[path = "rdkit_matrix_3d_checked.rs"]
mod rdkit_matrix_3d_checked;
#[path = "rdkit_matrix_limits.rs"]
mod rdkit_matrix_limits;
#[path = "rdkit_model_view_contract.rs"]
mod rdkit_model_view_contract;
#[path = "rdkit_mol2_cleanup_contract.rs"]
mod rdkit_mol2_cleanup_contract;
#[path = "rdkit_mol2_geometry_contract.rs"]
mod rdkit_mol2_geometry_contract;
#[path = "rdkit_num_atoms_approx_rings.rs"]
mod rdkit_num_atoms_approx_rings;
#[path = "rdkit_path_enumeration.rs"]
mod rdkit_path_enumeration;
#[path = "rdkit_polyene_parity.rs"]
mod rdkit_polyene_parity;
#[path = "rdkit_polyene_stereo_canonical.rs"]
mod rdkit_polyene_stereo_canonical;
#[path = "rdkit_public_api_stress.rs"]
mod rdkit_public_api_stress;
#[path = "rdkit_quadruple_bond_writers_contract.rs"]
mod rdkit_quadruple_bond_writers_contract;
#[path = "rdkit_reader_boundary_contract.rs"]
mod rdkit_reader_boundary_contract;
#[path = "rdkit_reader_edge_contract.rs"]
mod rdkit_reader_edge_contract;
#[path = "rdkit_rxn_smarts_parser_edge_contract.rs"]
mod rdkit_rxn_smarts_parser_edge_contract;
#[path = "rdkit_sanitize_cleanup_edge_contract.rs"]
mod rdkit_sanitize_cleanup_edge_contract;
#[path = "rdkit_smarts_conflicting_predicates.rs"]
mod rdkit_smarts_conflicting_predicates;
#[path = "rdkit_smarts_nesting_limits.rs"]
mod rdkit_smarts_nesting_limits;
#[path = "rdkit_smarts_quadruple_bond_contract.rs"]
mod rdkit_smarts_quadruple_bond_contract;
#[path = "rdkit_writer_argument_contract.rs"]
mod rdkit_writer_argument_contract;
#[path = "ring_closure_self_loop.rs"]
mod ring_closure_self_loop;
#[path = "ring_label_resource_limit_contract.rs"]
mod ring_label_resource_limit_contract;
#[path = "rooted_stereo.rs"]
mod rooted_stereo;
#[path = "search_stats_default_contract.rs"]
mod search_stats_default_contract;
#[path = "selenium_aromatic_input_contract.rs"]
mod selenium_aromatic_input_contract;
#[path = "smi_file_unnamed_record_contract.rs"]
mod smi_file_unnamed_record_contract;
#[path = "square_planar_stereo.rs"]
mod square_planar_stereo;
#[path = "stereoisomer_count_overflow_contract.rs"]
mod stereoisomer_count_overflow_contract;
#[path = "tautomer_pick.rs"]
mod tautomer_pick;
#[path = "tautomer_pick_candidate_error_display_contract.rs"]
mod tautomer_pick_candidate_error_display_contract;
#[path = "unnumbered_chirality_contract.rs"]
mod unnumbered_chirality_contract;
#[path = "unspecified_double_stereo.rs"]
mod unspecified_double_stereo;
#[path = "writer_atom_order.rs"]
mod writer_atom_order;
#[path = "writer_stereo_tokens.rs"]
mod writer_stereo_tokens;
