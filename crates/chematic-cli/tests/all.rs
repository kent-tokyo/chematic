//! All chematic-cli integration tests in one binary, so the crate and its
//! dependencies are linked once instead of once per file.

#[path = "ghs.rs"]
mod ghs;

#[path = "regulatory.rs"]
mod regulatory;

#[path = "bgf.rs"]
mod bgf;
#[path = "cdxml_bond_meaning.rs"]
mod cdxml_bond_meaning;
#[path = "cjson_checked.rs"]
mod cjson_checked;
#[path = "cjson_cml_projection.rs"]
mod cjson_cml_projection;
#[path = "cjson_output.rs"]
mod cjson_output;
#[path = "cli_contracts.rs"]
mod cli_contracts;
#[path = "cml_cjson_projection.rs"]
mod cml_cjson_projection;
#[path = "cml_common_retention.rs"]
mod cml_common_retention;
#[path = "cml_lexical_meaning.rs"]
mod cml_lexical_meaning;
#[path = "conformer_batch_cli.rs"]
mod conformer_batch_cli;
#[path = "conversion_report.rs"]
mod conversion_report;
#[path = "convert_checked_options.rs"]
mod convert_checked_options;
#[path = "convert_checked_whole_file.rs"]
mod convert_checked_whole_file;
#[path = "dlpoly_config.rs"]
mod dlpoly_config;
#[path = "dlpoly_history.rs"]
mod dlpoly_history;
#[path = "element.rs"]
mod element;
#[path = "format_record.rs"]
mod format_record;
#[path = "fract_contract.rs"]
mod fract_contract;
#[path = "gjf_document_contract.rs"]
mod gjf_document_contract;
#[path = "gpr_contract.rs"]
mod gpr_contract;
#[path = "gromos96_contract.rs"]
mod gromos96_contract;
#[path = "hub_convert.rs"]
mod hub_convert;
#[path = "lpmd_contract.rs"]
mod lpmd_contract;
#[path = "molden.rs"]
mod molden;
#[path = "moljson_graph_input.rs"]
mod moljson_graph_input;
#[path = "normalize_table.rs"]
mod normalize_table;
#[path = "nwchem_geometry.rs"]
mod nwchem_geometry;
#[path = "smarts_diff.rs"]
mod smarts_diff;
#[path = "standardize_warning_json_contract.rs"]
mod standardize_warning_json_contract;
#[path = "tinker_xyz.rs"]
mod tinker_xyz;
#[path = "trajectory_convert.rs"]
mod trajectory_convert;
#[path = "unixyz_contract.rs"]
mod unixyz_contract;
#[path = "v2000_isotope_output.rs"]
mod v2000_isotope_output;
#[path = "v2000_property_precedence.rs"]
mod v2000_property_precedence;
#[path = "v3000_atom_scalars.rs"]
mod v3000_atom_scalars;
#[path = "v3000_roundtrip_atom_limit_contract.rs"]
mod v3000_roundtrip_atom_limit_contract;
#[path = "validate_exit_status.rs"]
mod validate_exit_status;
#[path = "viewmol_contract.rs"]
mod viewmol_contract;
#[path = "xtc_extxyz.rs"]
mod xtc_extxyz;

#[path = "sds.rs"]
mod sds;

#[path = "mixture.rs"]
mod mixture;

#[path = "international.rs"]
mod international;
