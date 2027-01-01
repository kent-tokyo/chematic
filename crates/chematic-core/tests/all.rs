//! All chematic-core integration tests in one binary, so the crate and its
//! dependencies are linked once instead of once per file.

#[path = "annotated_edit_contract.rs"]
mod annotated_edit_contract;
#[path = "annotated_edit_errors_and_accessors_contract.rs"]
mod annotated_edit_errors_and_accessors_contract;
#[path = "checked_stereo_groups.rs"]
mod checked_stereo_groups;
#[path = "cumulene_boundary_contract.rs"]
mod cumulene_boundary_contract;
#[path = "error_display_contract.rs"]
mod error_display_contract;
#[path = "immutable_stereo_removal.rs"]
mod immutable_stereo_removal;
#[path = "isotope_formula_contract.rs"]
mod isotope_formula_contract;
#[path = "metadata_remap.rs"]
mod metadata_remap;
#[path = "nontetrahedral_bounds_contract.rs"]
mod nontetrahedral_bounds_contract;
#[path = "out_of_range_index_panic_contract.rs"]
mod out_of_range_index_panic_contract;
#[path = "query_labels.rs"]
mod query_labels;
#[path = "remove_bonds_contract.rs"]
mod remove_bonds_contract;
#[path = "silicon_anion_kekulization.rs"]
mod silicon_anion_kekulization;
#[path = "source_compat_v1_1_2.rs"]
mod source_compat_v1_1_2;
