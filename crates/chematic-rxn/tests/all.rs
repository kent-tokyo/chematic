//! All chematic-rxn integration tests in one binary, so the crate and its
//! dependencies are linked once instead of once per file.

#[path = "agent_pattern_matches_contract.rs"]
mod agent_pattern_matches_contract;
#[path = "carried_stereo_group_contract.rs"]
mod carried_stereo_group_contract;
#[path = "cross_binding_contract.rs"]
mod cross_binding_contract;
#[path = "cx_reaction_whitespace_refusal_contract.rs"]
mod cx_reaction_whitespace_refusal_contract;
#[path = "document_edit_contract.rs"]
mod document_edit_contract;
#[path = "enumeration_limit_contract.rs"]
mod enumeration_limit_contract;
#[path = "error_display_contract.rs"]
mod error_display_contract;
#[path = "expanded_variant_cache_contract.rs"]
mod expanded_variant_cache_contract;
#[path = "issue769_template_valence.rs"]
mod issue769_template_valence;
#[path = "product_query_atom_normalization_edge_contract.rs"]
mod product_query_atom_normalization_edge_contract;
#[path = "public_api_compat.rs"]
mod public_api_compat;
#[path = "public_api_stress.rs"]
mod public_api_stress;
#[path = "public_error_contract.rs"]
mod public_error_contract;
#[path = "reaction_cxsmiles.rs"]
mod reaction_cxsmiles;
#[path = "reaction_document_json_defaults_contract.rs"]
mod reaction_document_json_defaults_contract;
#[path = "retro_default_templates_contract.rs"]
mod retro_default_templates_contract;
#[path = "single_arrow_mapping_contract.rs"]
mod single_arrow_mapping_contract;
#[path = "smirks_direction_contract.rs"]
mod smirks_direction_contract;
#[path = "stereo_isotope_charge_contract.rs"]
mod stereo_isotope_charge_contract;
#[path = "template_component_edge_contract.rs"]
mod template_component_edge_contract;
#[path = "variant_product_total_limit_contract.rs"]
mod variant_product_total_limit_contract;
