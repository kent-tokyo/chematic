//! All chematic-depict integration tests in one binary, so the crate and its
//! dependencies are linked once instead of once per file.

#[path = "bridged_redraw_regressions.rs"]
mod bridged_redraw_regressions;
#[path = "cage_templates.rs"]
mod cage_templates;
#[path = "cross_platform_layout.rs"]
mod cross_platform_layout;
#[path = "eps_subscript_labels.rs"]
mod eps_subscript_labels;
#[path = "isolated_hydride_hill_label_contract.rs"]
mod isolated_hydride_hill_label_contract;
#[path = "issue1266.rs"]
mod issue1266;
#[path = "issue1280.rs"]
mod issue1280;
#[path = "issue1393.rs"]
mod issue1393;
#[path = "large_molecule_contract.rs"]
mod large_molecule_contract;
#[path = "macrocycle_refinement.rs"]
mod macrocycle_refinement;
#[path = "minimal_dependency_use.rs"]
mod minimal_dependency_use;
#[path = "pdf_contract.rs"]
mod pdf_contract;
#[path = "png_degenerate_layout_contract.rs"]
mod png_degenerate_layout_contract;
#[path = "public_api_stress.rs"]
mod public_api_stress;
#[path = "svg_highlight_out_of_range_contract.rs"]
mod svg_highlight_out_of_range_contract;
