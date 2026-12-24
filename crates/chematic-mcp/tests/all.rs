//! All chematic-mcp integration tests in one binary, so the crate and its
//! dependencies are linked once instead of once per file.

#[path = "built_binary_search_tools.rs"]
mod built_binary_search_tools;
#[path = "http_resources_read_name_header_contract.rs"]
mod http_resources_read_name_header_contract;
#[path = "mcs_args_and_context_pack_alerts_contract.rs"]
mod mcs_args_and_context_pack_alerts_contract;
#[path = "parse_iupac_name.rs"]
mod parse_iupac_name;
#[path = "schema_conformance.rs"]
mod schema_conformance;
#[path = "server_error_contract.rs"]
mod server_error_contract;
#[path = "smarts_resource_boundary.rs"]
mod smarts_resource_boundary;
#[path = "streamable_http.rs"]
mod streamable_http;
