//! All chematic-3d integration tests in one binary, so the crate and its
//! dependencies are linked once instead of once per file.

#[path = "alkene_path_stereo.rs"]
mod alkene_path_stereo;
#[path = "aromatic_geometry.rs"]
mod aromatic_geometry;
#[path = "bond_angle_coincident_center_contract.rs"]
mod bond_angle_coincident_center_contract;
#[path = "bond_constraint_lengths_contract.rs"]
mod bond_constraint_lengths_contract;
#[path = "boron_development_diagnostic.rs"]
mod boron_development_diagnostic;
#[path = "checked_ensemble_empty_input_contract.rs"]
mod checked_ensemble_empty_input_contract;
#[path = "cip_isotope_3d_oracle.rs"]
mod cip_isotope_3d_oracle;
#[path = "cip_multiple_bond_3d_oracle.rs"]
mod cip_multiple_bond_3d_oracle;
#[path = "conformer_mutation_contract.rs"]
mod conformer_mutation_contract;
#[path = "connectivity_ordered_crowded_center_contract.rs"]
mod connectivity_ordered_crowded_center_contract;
#[path = "connectivity_ordered_empty_contract.rs"]
mod connectivity_ordered_empty_contract;
#[path = "determine_bonds_triple_contract.rs"]
mod determine_bonds_triple_contract;
#[path = "ensemble_boundary_contract.rs"]
mod ensemble_boundary_contract;
#[path = "expanded_octet_geometry.rs"]
mod expanded_octet_geometry;
#[path = "explicit_h_tetrahedral_regularity_contract.rs"]
mod explicit_h_tetrahedral_regularity_contract;
#[path = "force_field_policy_names.rs"]
mod force_field_policy_names;
#[path = "fragment_constraint_contract.rs"]
mod fragment_constraint_contract;
#[path = "g1_regression_byte_identical.rs"]
mod g1_regression_byte_identical;
#[path = "geometry_check.rs"]
mod geometry_check;
#[path = "geometry_ensemble.rs"]
mod geometry_ensemble;
#[path = "hydrogen_chiral_plane_contract.rs"]
mod hydrogen_chiral_plane_contract;
#[path = "isotope_shape_oracle.rs"]
mod isotope_shape_oracle;
#[path = "issue1286.rs"]
mod issue1286;
#[path = "issue739_platform_stereo.rs"]
mod issue739_platform_stereo;
#[path = "legacy_minimizer_boundaries.rs"]
mod legacy_minimizer_boundaries;
#[path = "long_chain.rs"]
mod long_chain;
#[path = "md_bond_energy_contract.rs"]
mod md_bond_energy_contract;
#[path = "mmff_unsupported_element.rs"]
mod mmff_unsupported_element;
#[path = "o3a_and_descriptor_error_display_contract.rs"]
mod o3a_and_descriptor_error_display_contract;
#[path = "pdb_element_fallback_contract.rs"]
mod pdb_element_fallback_contract;
#[path = "public_api_stress.rs"]
mod public_api_stress;
#[path = "quality_seed_boundary.rs"]
mod quality_seed_boundary;
#[path = "radius_graph.rs"]
mod radius_graph;
#[path = "rdkit_embed.rs"]
mod rdkit_embed;
#[path = "rdkit_embed_points_api.rs"]
mod rdkit_embed_points_api;
#[path = "rdkit_g1_parity.rs"]
mod rdkit_g1_parity;
#[path = "rdkit_shape_single_atom_degenerate_contract.rs"]
mod rdkit_shape_single_atom_degenerate_contract;
#[path = "rdkit_usr_parity.rs"]
mod rdkit_usr_parity;
#[path = "ring_membership_predicates_contract.rs"]
mod ring_membership_predicates_contract;
#[path = "sasa_checked.rs"]
mod sasa_checked;
#[path = "sasa_input_error_display_contract.rs"]
mod sasa_input_error_display_contract;
#[path = "spatial_selection.rs"]
mod spatial_selection;
#[path = "square_planar_checked_success_contract.rs"]
mod square_planar_checked_success_contract;
#[path = "square_planar_embed_error_display_contract.rs"]
mod square_planar_embed_error_display_contract;
#[path = "square_planar_error_contract.rs"]
mod square_planar_error_contract;
#[path = "stereo_builder_order_contract.rs"]
mod stereo_builder_order_contract;
#[path = "stereo_coordinate_roundtrip.rs"]
mod stereo_coordinate_roundtrip;
#[path = "strict_input_errors.rs"]
mod strict_input_errors;
#[path = "torsion_empty_profile_contract.rs"]
mod torsion_empty_profile_contract;
#[path = "torsion_heuristic_contract.rs"]
mod torsion_heuristic_contract;
#[path = "torsion_knowledge_negative_controls.rs"]
mod torsion_knowledge_negative_controls;
#[path = "torsion_search_empty_request_contract.rs"]
mod torsion_search_empty_request_contract;
#[path = "triangle_smoothing_tolerance.rs"]
mod triangle_smoothing_tolerance;
#[path = "trigonal_boron.rs"]
mod trigonal_boron;
#[path = "uff_fallback_contract.rs"]
mod uff_fallback_contract;
#[path = "usr_error_contract.rs"]
mod usr_error_contract;
#[path = "xyz_count_line_length_contract.rs"]
mod xyz_count_line_length_contract;
#[path = "xyz_numeric_contract.rs"]
mod xyz_numeric_contract;
#[path = "zero_seed_ensemble.rs"]
mod zero_seed_ensemble;
