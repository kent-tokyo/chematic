//! All chematic-mol integration tests in one binary, so the crate and its
//! dependencies are linked once instead of once per file.

#[path = "adf_input_contract.rs"]
mod adf_input_contract;
#[path = "anion_valence_contract.rs"]
mod anion_valence_contract;
#[path = "annotated_io_edges.rs"]
mod annotated_io_edges;
#[path = "annotated_io_roundtrip.rs"]
mod annotated_io_roundtrip;
#[path = "ball_stick_contract.rs"]
mod ball_stick_contract;
#[path = "bgf_malformed_records_contract.rs"]
mod bgf_malformed_records_contract;
#[path = "bgf_preservation.rs"]
mod bgf_preservation;
#[path = "bigsmiles.rs"]
mod bigsmiles;
#[path = "bigsmiles_errors.rs"]
mod bigsmiles_errors;
#[path = "cacao_contract.rs"]
mod cacao_contract;
#[path = "caller_coordinates_unspecified_ez.rs"]
mod caller_coordinates_unspecified_ez;
#[path = "canonical_smiles_reaction_product_order.rs"]
mod canonical_smiles_reaction_product_order;
#[path = "ccd_contract.rs"]
mod ccd_contract;
#[path = "ccd_stereo_modes.rs"]
mod ccd_stereo_modes;
#[path = "ccd_token_and_element_refusal_contract.rs"]
mod ccd_token_and_element_refusal_contract;
#[path = "cdjson_contract.rs"]
mod cdjson_contract;
#[path = "cdxml_atom_properties.rs"]
mod cdxml_atom_properties;
#[path = "cdxml_bond_meaning.rs"]
mod cdxml_bond_meaning;
#[path = "cdxml_duplicate_bond_contract.rs"]
mod cdxml_duplicate_bond_contract;
#[path = "cdxml_object_classification.rs"]
mod cdxml_object_classification;
#[path = "cdxml_rdkit_corpus.rs"]
mod cdxml_rdkit_corpus;
#[path = "cdxml_stereo_semantics.rs"]
mod cdxml_stereo_semantics;
#[path = "checked_conversion_3d_ligands.rs"]
mod checked_conversion_3d_ligands;
#[path = "checked_input_stereo.rs"]
mod checked_input_stereo;
#[path = "checked_writer_error_display_contract.rs"]
mod checked_writer_error_display_contract;
#[path = "chemdraw_block_contract.rs"]
mod chemdraw_block_contract;
#[path = "chemdraw_cdxml_error_display_contract.rs"]
mod chemdraw_cdxml_error_display_contract;
#[path = "chemdraw_projected_xml_limit_contract.rs"]
mod chemdraw_projected_xml_limit_contract;
#[path = "cif_bond_writer.rs"]
mod cif_bond_writer;
#[path = "cif_checked_writer.rs"]
mod cif_checked_writer;
#[path = "cif_coordinate_contract.rs"]
mod cif_coordinate_contract;
#[path = "cipvs_2d_phosphine.rs"]
mod cipvs_2d_phosphine;
#[path = "cipvs_3d_alkene_stereo.rs"]
mod cipvs_3d_alkene_stereo;
#[path = "cipvs_3d_bridge_n.rs"]
mod cipvs_3d_bridge_n;
#[path = "cipvs_3d_coupled_stereo.rs"]
mod cipvs_3d_coupled_stereo;
#[path = "cipvs_3d_phosphine.rs"]
mod cipvs_3d_phosphine;
#[path = "cipvs_branch_ez.rs"]
mod cipvs_branch_ez;
#[path = "cipvs_ring_exocyclic_ez.rs"]
mod cipvs_ring_exocyclic_ez;
#[path = "cjson_checked.rs"]
mod cjson_checked;
#[path = "cjson_cml_projection.rs"]
mod cjson_cml_projection;
#[path = "cjson_coordinate_precision.rs"]
mod cjson_coordinate_precision;
#[path = "cjson_mol2_conversion.rs"]
mod cjson_mol2_conversion;
#[path = "cjson_mol2_triple_aromatic_orders_contract.rs"]
mod cjson_mol2_triple_aromatic_orders_contract;
#[path = "cjson_names.rs"]
mod cjson_names;
#[path = "cjson_output.rs"]
mod cjson_output;
#[path = "cjson_preservation.rs"]
mod cjson_preservation;
#[path = "cjson_smiles_boundary_contract.rs"]
mod cjson_smiles_boundary_contract;
#[path = "cml_3d.rs"]
mod cml_3d;
#[path = "cml_character_references.rs"]
mod cml_character_references;
#[path = "cml_cjson_projection.rs"]
mod cml_cjson_projection;
#[path = "cml_common_retention.rs"]
mod cml_common_retention;
#[path = "cml_coordinate_precision.rs"]
mod cml_coordinate_precision;
#[path = "cml_hydrogen_contract.rs"]
mod cml_hydrogen_contract;
#[path = "cml_lexical_meaning.rs"]
mod cml_lexical_meaning;
#[path = "cml_named.rs"]
mod cml_named;
#[path = "cml_namespace_projection.rs"]
mod cml_namespace_projection;
#[path = "cml_non_ascii_text.rs"]
mod cml_non_ascii_text;
#[path = "cml_reaction_contract.rs"]
mod cml_reaction_contract;
#[path = "cml_source_conversion.rs"]
mod cml_source_conversion;
#[path = "conformer_3d_io.rs"]
mod conformer_3d_io;
#[path = "conversion_report.rs"]
mod conversion_report;
#[path = "coverage_boundaries.rs"]
mod coverage_boundaries;
#[path = "crk_contract.rs"]
mod crk_contract;
#[path = "cross_binding_adversarial.rs"]
mod cross_binding_adversarial;
#[path = "dalton_input_contract.rs"]
mod dalton_input_contract;
#[path = "delphi_phi.rs"]
mod delphi_phi;
#[path = "dlpoly_config.rs"]
mod dlpoly_config;
#[path = "dlpoly_config_contract.rs"]
mod dlpoly_config_contract;
#[path = "dlpoly_history.rs"]
mod dlpoly_history;
#[path = "dmol3_contract.rs"]
mod dmol3_contract;
#[path = "drawing_inchi_contract.rs"]
mod drawing_inchi_contract;
#[path = "editable_records_validate_contract.rs"]
mod editable_records_validate_contract;
#[path = "edited_record_validation_contract.rs"]
mod edited_record_validation_contract;
#[path = "error_display_contract.rs"]
mod error_display_contract;
#[path = "explicit_hydrogen_3d_speed.rs"]
mod explicit_hydrogen_3d_speed;
#[path = "extxyz_output_integrity.rs"]
mod extxyz_output_integrity;
#[path = "extxyz_preflight_contract.rs"]
mod extxyz_preflight_contract;
#[path = "exyz_contract.rs"]
mod exyz_contract;
#[path = "feat_contract.rs"]
mod feat_contract;
#[path = "fhiaims_contract.rs"]
mod fhiaims_contract;
#[path = "fixed_column_and_cdjson_refusal_contract.rs"]
mod fixed_column_and_cdjson_refusal_contract;
#[path = "fixed_record_reader_field_errors_contract.rs"]
mod fixed_record_reader_field_errors_contract;
#[path = "format_binding_parity.rs"]
mod format_binding_parity;
#[path = "format_input_refusals.rs"]
mod format_input_refusals;
#[path = "format_roundtrip_stress.rs"]
mod format_roundtrip_stress;
#[path = "fract_contract.rs"]
mod fract_contract;
#[path = "fuzz_corpus_regression.rs"]
mod fuzz_corpus_regression;
#[path = "gamess_zmat_contract.rs"]
mod gamess_zmat_contract;
#[path = "gaussian_log_contract.rs"]
mod gaussian_log_contract;
#[path = "gaussian_unknown_atomic_number_contract.rs"]
mod gaussian_unknown_atomic_number_contract;
#[path = "gjf_cartesian.rs"]
mod gjf_cartesian;
#[path = "gjf_cartesian_write.rs"]
mod gjf_cartesian_write;
#[path = "gjf_document.rs"]
mod gjf_document;
#[path = "gjf_source_retention.rs"]
mod gjf_source_retention;
#[path = "gpr_contract.rs"]
mod gpr_contract;
#[path = "grid_reaction_and_error_text_contract.rs"]
mod grid_reaction_and_error_text_contract;
#[path = "gro_contract.rs"]
mod gro_contract;
#[path = "gro_lammps.rs"]
mod gro_lammps;
#[path = "gromos96_contract.rs"]
mod gromos96_contract;
#[path = "gzmat_precision.rs"]
mod gzmat_precision;
#[path = "hin_contract.rs"]
mod hin_contract;
#[path = "hin_record_json_bond_types_contract.rs"]
mod hin_record_json_bond_types_contract;
#[path = "hin_source_and_gro_lammps_units_contract.rs"]
mod hin_source_and_gro_lammps_units_contract;
#[path = "hub_atom_fidelity.rs"]
mod hub_atom_fidelity;
#[path = "hub_crystal_refusals.rs"]
mod hub_crystal_refusals;
#[path = "hub_damaged_inputs.rs"]
mod hub_damaged_inputs;
#[path = "hub_malformed_input.rs"]
mod hub_malformed_input;
#[path = "hub_mol2_3d_checked.rs"]
mod hub_mol2_3d_checked;
#[path = "hub_mol2_checked_convert.rs"]
mod hub_mol2_checked_convert;
#[path = "hub_mol2_report.rs"]
mod hub_mol2_report;
#[path = "hub_pdb_explicit_connectivity.rs"]
mod hub_pdb_explicit_connectivity;
#[path = "hub_pdb_formal_charge.rs"]
mod hub_pdb_formal_charge;
#[path = "json_limit_and_id_validation_contract.rs"]
mod json_limit_and_id_validation_contract;
#[path = "json_record_byte_limit_contract.rs"]
mod json_record_byte_limit_contract;
#[path = "ket_placeholder_and_quadruple_contract.rs"]
mod ket_placeholder_and_quadruple_contract;
#[path = "ket_stereo_3d_roundtrip_contract.rs"]
mod ket_stereo_3d_roundtrip_contract;
#[path = "lammps_other_style_and_cube_display_contract.rs"]
mod lammps_other_style_and_cube_display_contract;
#[path = "lpmd_contract.rs"]
mod lpmd_contract;
#[path = "macromodel_contract.rs"]
mod macromodel_contract;
#[path = "mdff_contract.rs"]
mod mdff_contract;
#[path = "mdff_labeled_contract.rs"]
mod mdff_labeled_contract;
#[path = "mmcif_deposited_connections.rs"]
mod mmcif_deposited_connections;
#[path = "mmcif_environment.rs"]
mod mmcif_environment;
#[path = "mmcif_export.rs"]
mod mmcif_export;
#[path = "mmcif_incomplete_cell_contract.rs"]
mod mmcif_incomplete_cell_contract;
#[path = "mmcif_ligand_output.rs"]
mod mmcif_ligand_output;
#[path = "mmcif_macromolecule_geometry.rs"]
mod mmcif_macromolecule_geometry;
#[path = "mmcif_macromolecule_sequences.rs"]
mod mmcif_macromolecule_sequences;
#[path = "mmcif_numeric_preservation.rs"]
mod mmcif_numeric_preservation;
#[path = "mmcif_pdb_checked.rs"]
mod mmcif_pdb_checked;
#[path = "mmcif_pqr_integration.rs"]
mod mmcif_pqr_integration;
#[path = "mmcif_residue_contract.rs"]
mod mmcif_residue_contract;
#[path = "mmcif_sasa.rs"]
mod mmcif_sasa;
#[path = "mmcif_secondary_structure.rs"]
mod mmcif_secondary_structure;
#[path = "mmcif_selection.rs"]
mod mmcif_selection;
#[path = "mmcif_structure_contract.rs"]
mod mmcif_structure_contract;
#[path = "mol2_3d_stereo.rs"]
mod mol2_3d_stereo;
#[path = "mol2_atom_index.rs"]
mod mol2_atom_index;
#[path = "mol2_audit.rs"]
mod mol2_audit;
#[path = "mol2_carboxylate.rs"]
mod mol2_carboxylate;
#[path = "mol2_cjson_common.rs"]
mod mol2_cjson_common;
#[path = "mol2_explicit_h_inventory.rs"]
mod mol2_explicit_h_inventory;
#[path = "mol2_fixed4_writer.rs"]
mod mol2_fixed4_writer;
#[path = "mol2_kekule_contract.rs"]
mod mol2_kekule_contract;
#[path = "mol2_kekule_refusal_contract.rs"]
mod mol2_kekule_refusal_contract;
#[path = "mol2_numeric_preservation.rs"]
mod mol2_numeric_preservation;
#[path = "mol2_preservation.rs"]
mod mol2_preservation;
#[path = "mol2_rmsd_error_display_contract.rs"]
mod mol2_rmsd_error_display_contract;
#[path = "mol2_section_order.rs"]
mod mol2_section_order;
#[path = "mol2_stream_parse_error_display_contract.rs"]
mod mol2_stream_parse_error_display_contract;
#[path = "mol2_stream_rmsd.rs"]
mod mol2_stream_rmsd;
#[path = "mol2_unity_charge.rs"]
mod mol2_unity_charge;
#[path = "mol_arsine_stereo.rs"]
mod mol_arsine_stereo;
#[path = "mol_title_width.rs"]
mod mol_title_width;
#[path = "molden.rs"]
mod molden;
#[path = "molden_invalid_sections_contract.rs"]
mod molden_invalid_sections_contract;
#[path = "molfile_ring_alkene_3d_correction_contract.rs"]
mod molfile_ring_alkene_3d_correction_contract;
#[path = "moljson_graph_input.rs"]
mod moljson_graph_input;
#[path = "moljson_hydrogens.rs"]
mod moljson_hydrogens;
#[path = "moljson_string_budget_contract.rs"]
mod moljson_string_budget_contract;
#[path = "moljson_wildcards.rs"]
mod moljson_wildcards;
#[path = "mopac_archive_contract.rs"]
mod mopac_archive_contract;
#[path = "mopac_cartesian_contract.rs"]
mod mopac_cartesian_contract;
#[path = "mopac_keyword_continuation.rs"]
mod mopac_keyword_continuation;
#[path = "mrc.rs"]
mod mrc;
#[path = "mrv_graph_validation_contract.rs"]
mod mrv_graph_validation_contract;
#[path = "mrv_radical_literal_contract.rs"]
mod mrv_radical_literal_contract;
#[path = "mrv_stereo_option_contract.rs"]
mod mrv_stereo_option_contract;
#[path = "nucleic_acid_contract.rs"]
mod nucleic_acid_contract;
#[path = "nucleic_acid_identity_contract.rs"]
mod nucleic_acid_identity_contract;
#[path = "nwchem_geometry.rs"]
mod nwchem_geometry;
#[path = "openbabel_3035_3036.rs"]
mod openbabel_3035_3036;
#[path = "openbabel_3d_wedge_conflict.rs"]
mod openbabel_3d_wedge_conflict;
#[path = "openbabel_v3000_radicals.rs"]
mod openbabel_v3000_radicals;
#[path = "orca_cartesian.rs"]
mod orca_cartesian;
#[path = "orca_checked.rs"]
mod orca_checked;
#[path = "orca_error_diagnostics.rs"]
mod orca_error_diagnostics;
#[path = "orca_frequency_scan_contract.rs"]
mod orca_frequency_scan_contract;
#[path = "orca_output_boundaries.rs"]
mod orca_output_boundaries;
#[path = "orca_whitespace_contract.rs"]
mod orca_whitespace_contract;
#[path = "output_error_messages.rs"]
mod output_error_messages;
#[path = "parser_security_corpus.rs"]
mod parser_security_corpus;
#[path = "pcmodel_contract.rs"]
mod pcmodel_contract;
#[path = "pdb_conect_contract.rs"]
mod pdb_conect_contract;
#[path = "pdb_conect_short_source_contract.rs"]
mod pdb_conect_short_source_contract;
#[path = "pdb_selection_contract.rs"]
mod pdb_selection_contract;
#[path = "pdb_selection_count_limit_contract.rs"]
mod pdb_selection_count_limit_contract;
#[path = "pdbqt_checked_contract.rs"]
mod pdbqt_checked_contract;
#[path = "pdbqt_isotope_contract.rs"]
mod pdbqt_isotope_contract;
#[path = "pos_contract.rs"]
mod pos_contract;
#[path = "pqr_checked.rs"]
mod pqr_checked;
#[path = "pqr_pdbqt_contract.rs"]
mod pqr_pdbqt_contract;
#[path = "pqs_contract.rs"]
mod pqs_contract;
#[path = "pseudoatom_roundtrip.rs"]
mod pseudoatom_roundtrip;
#[path = "pubchem_cml_edit_refusals.rs"]
mod pubchem_cml_edit_refusals;
#[path = "pubchem_json_write_contract.rs"]
mod pubchem_json_write_contract;
#[path = "pubchem_xml_contract.rs"]
mod pubchem_xml_contract;
#[path = "pubchem_xml_write_contract.rs"]
mod pubchem_xml_write_contract;
#[path = "public_api_compat_v1_1_3.rs"]
mod public_api_compat_v1_1_3;
#[path = "public_api_stress.rs"]
mod public_api_stress;
#[path = "public_error_contract.rs"]
mod public_error_contract;
#[path = "qchem_input_contract.rs"]
mod qchem_input_contract;
#[path = "qcschema.rs"]
mod qcschema;
#[path = "qcschema_and_sdf_selection_display_contract.rs"]
mod qcschema_and_sdf_selection_display_contract;
#[path = "quantum_geometry_contract.rs"]
mod quantum_geometry_contract;
#[path = "rdfile_contract.rs"]
mod rdfile_contract;
#[path = "rdfile_history_final_continuation_contract.rs"]
mod rdfile_history_final_continuation_contract;
#[path = "rdkit_3d_stereo_perception.rs"]
mod rdkit_3d_stereo_perception;
#[path = "rdkit_descriptors_3d_parity.rs"]
mod rdkit_descriptors_3d_parity;
#[path = "rdkit_shape_align_parity.rs"]
mod rdkit_shape_align_parity;
#[path = "rdkit_shape_similarity_parity.rs"]
mod rdkit_shape_similarity_parity;
#[path = "rdkit_tfd_parity.rs"]
mod rdkit_tfd_parity;
#[path = "rdkit_tolerant_reads.rs"]
mod rdkit_tolerant_reads;
#[path = "reaction_cdxml.rs"]
mod reaction_cdxml;
#[path = "reader_edge_records_contract.rs"]
mod reader_edge_records_contract;
#[path = "reader_error_display_contract.rs"]
mod reader_error_display_contract;
#[path = "refusal_paths.rs"]
mod refusal_paths;
#[path = "ring_lone_pair_molblock.rs"]
mod ring_lone_pair_molblock;
#[path = "rxn_document_invalid_write_contract.rs"]
mod rxn_document_invalid_write_contract;
#[path = "sdf_compression.rs"]
mod sdf_compression;
#[path = "sdf_data_item_framing.rs"]
mod sdf_data_item_framing;
#[path = "sdf_overlapping_flat_neighbors.rs"]
mod sdf_overlapping_flat_neighbors;
#[path = "sdf_selections.rs"]
mod sdf_selections;
#[path = "sdf_source_document.rs"]
mod sdf_source_document;
#[path = "sdf_unspecified_double_stereo.rs"]
mod sdf_unspecified_double_stereo;
#[path = "sdf_v3000_recognition.rs"]
mod sdf_v3000_recognition;
#[path = "semantic_linkage_contract.rs"]
mod semantic_linkage_contract;
#[path = "semantic_missing_alternative_contract.rs"]
mod semantic_missing_alternative_contract;
#[path = "side_record_and_graph_refusal.rs"]
mod side_record_and_graph_refusal;
#[path = "smiles_table_writer_contract.rs"]
mod smiles_table_writer_contract;
#[path = "source_wedge_contract.rs"]
mod source_wedge_contract;
#[path = "space_group_hall_symbols.rs"]
mod space_group_hall_symbols;
#[path = "square_planar_mol_io.rs"]
mod square_planar_mol_io;
#[path = "stereo2d_ez_reader_integration.rs"]
mod stereo2d_ez_reader_integration;
#[path = "stereo_reader_integration.rs"]
mod stereo_reader_integration;
#[path = "sulfoxide_wedge_rdkit.rs"]
mod sulfoxide_wedge_rdkit;
#[path = "tdt_unterminated_coordinate_tag_contract.rs"]
mod tdt_unterminated_coordinate_tag_contract;
#[path = "tinker_validation_limits_contract.rs"]
mod tinker_validation_limits_contract;
#[path = "tinker_xyz.rs"]
mod tinker_xyz;
#[path = "turbomole_contract.rs"]
mod turbomole_contract;
#[path = "twisted_alkene_3d.rs"]
mod twisted_alkene_3d;
#[path = "unixyz_contract.rs"]
mod unixyz_contract;
#[path = "unmarked_3d_stereo.rs"]
mod unmarked_3d_stereo;
#[path = "support/upstream_diagnostics.rs"]
mod upstream_diagnostics;
#[path = "upstream_io_round_trips.rs"]
mod upstream_io_round_trips;
#[path = "v2000_coordinate_projection.rs"]
mod v2000_coordinate_projection;
#[path = "v2000_isotope_output.rs"]
mod v2000_isotope_output;
#[path = "v2000_property_precedence.rs"]
mod v2000_property_precedence;
#[path = "v2000_radicals.rs"]
mod v2000_radicals;
#[path = "v2000_unknown_double_stereo.rs"]
mod v2000_unknown_double_stereo;
#[path = "v2000_wildcard_hydrogens.rs"]
mod v2000_wildcard_hydrogens;
#[path = "v3000_3d_numeric.rs"]
mod v3000_3d_numeric;
#[path = "v3000_atom_scalars.rs"]
mod v3000_atom_scalars;
#[path = "v3000_bracket_valence.rs"]
mod v3000_bracket_valence;
#[path = "v3000_collection_validation_contract.rs"]
mod v3000_collection_validation_contract;
#[path = "v3000_coordinate_projection.rs"]
mod v3000_coordinate_projection;
#[path = "v3000_dimension_mismatch_contract.rs"]
mod v3000_dimension_mismatch_contract;
#[path = "v3000_either_single.rs"]
mod v3000_either_single;
#[path = "v3000_lookup_contract.rs"]
mod v3000_lookup_contract;
#[path = "v3000_semantic_interop.rs"]
mod v3000_semantic_interop;
#[path = "v3000_sgroup_input_contract.rs"]
mod v3000_sgroup_input_contract;
#[path = "v3000_source_roundtrip.rs"]
mod v3000_source_roundtrip;
#[path = "v3000_wildcard_valence_multiple_bonds_contract.rs"]
mod v3000_wildcard_valence_multiple_bonds_contract;
#[path = "viewmol_contract.rs"]
mod viewmol_contract;
#[path = "wedge_beside_double_bond.rs"]
mod wedge_beside_double_bond;
#[path = "widen_stereo_regression.rs"]
mod widen_stereo_regression;
#[path = "wiggly_bond_round_trip.rs"]
mod wiggly_bond_round_trip;
#[path = "xsf_grid.rs"]
mod xsf_grid;
#[path = "xyz_frame_budget_contract.rs"]
mod xyz_frame_budget_contract;
#[path = "xyz_n_oxide.rs"]
mod xyz_n_oxide;
#[path = "xyz_numeric_contract.rs"]
mod xyz_numeric_contract;
#[path = "xyz_precision.rs"]
mod xyz_precision;
#[path = "xyz_symbol_case.rs"]
mod xyz_symbol_case;
