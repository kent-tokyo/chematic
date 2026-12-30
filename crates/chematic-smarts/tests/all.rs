//! All chematic-smarts integration tests in one binary, so the crate and its
//! dependencies are linked once instead of once per file.

#[path = "atom_label_screen_contract.rs"]
mod atom_label_screen_contract;
#[path = "cache_reset_contract.rs"]
mod cache_reset_contract;
#[path = "chiral_disjunction.rs"]
mod chiral_disjunction;
#[path = "chiral_logic_filter_contract.rs"]
mod chiral_logic_filter_contract;
#[path = "chiral_negation_contract.rs"]
mod chiral_negation_contract;
#[path = "chiral_omitted_ligand_contract.rs"]
mod chiral_omitted_ligand_contract;
#[path = "chirality_presence_contract.rs"]
mod chirality_presence_contract;
#[path = "cross_binding_contract.rs"]
mod cross_binding_contract;
#[path = "error_display_contract.rs"]
mod error_display_contract;
#[path = "hydrogen_charge_contract.rs"]
mod hydrogen_charge_contract;
#[path = "lowercase_symbol_primitives.rs"]
mod lowercase_symbol_primitives;
#[path = "mcs_bond_query_contract.rs"]
mod mcs_bond_query_contract;
#[path = "mcs_chiral_edge_cases.rs"]
mod mcs_chiral_edge_cases;
#[path = "mcs_cyclic_stereo_contract.rs"]
mod mcs_cyclic_stereo_contract;
#[path = "mcs_deadline_isotope_contract.rs"]
mod mcs_deadline_isotope_contract;
#[path = "mcs_input_order_contract.rs"]
mod mcs_input_order_contract;
#[path = "mcs_labeled_graph_oracle.rs"]
mod mcs_labeled_graph_oracle;
#[path = "mcs_large_source_reach_bound_contract.rs"]
mod mcs_large_source_reach_bound_contract;
#[path = "mcs_single_input_contract.rs"]
mod mcs_single_input_contract;
#[path = "mcs_small_graph_oracle.rs"]
mod mcs_small_graph_oracle;
#[path = "mcs_smarts_error_contract.rs"]
mod mcs_smarts_error_contract;
#[path = "mcs_smarts_roundtrip_contract.rs"]
mod mcs_smarts_roundtrip_contract;
#[path = "merge_query_hydrogens.rs"]
mod merge_query_hydrogens;
#[path = "named_smarts_patterns_contract.rs"]
mod named_smarts_patterns_contract;
#[path = "nesting_limits.rs"]
mod nesting_limits;
#[path = "omitted_ligand_table.rs"]
mod omitted_ligand_table;
#[path = "parser_security_corpus.rs"]
mod parser_security_corpus;
#[path = "public_api_stress.rs"]
mod public_api_stress;
#[path = "query_from_molecule_bond_orders_contract.rs"]
mod query_from_molecule_bond_orders_contract;
#[path = "rdkit_2026_09_1_ring_count.rs"]
mod rdkit_2026_09_1_ring_count;
#[path = "rdkit_9247_recursive_stereo.rs"]
mod rdkit_9247_recursive_stereo;
#[path = "rdkit_parity_aromaticity_display_contract.rs"]
mod rdkit_parity_aromaticity_display_contract;
#[path = "rdkit_query_from_molecule_contract.rs"]
mod rdkit_query_from_molecule_contract;
#[path = "rdkit_ring_model_ambiguous_display_contract.rs"]
mod rdkit_ring_model_ambiguous_display_contract;
#[path = "relevant_ring_presence.rs"]
mod relevant_ring_presence;
#[path = "smarts_set_differential.rs"]
mod smarts_set_differential;
#[path = "support/upstream_diagnostics.rs"]
mod upstream_diagnostics;
