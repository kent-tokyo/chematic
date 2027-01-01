//! All chematic-iupac integration tests in one binary, so the crate and its
//! dependencies are linked once instead of once per file.

#[path = "benzoyloxy_contract.rs"]
mod benzoyloxy_contract;
#[path = "error_message_contract.rs"]
mod error_message_contract;
#[path = "generated_sweep.rs"]
mod generated_sweep;
#[path = "opsin_readings.rs"]
mod opsin_readings;
#[path = "parse_name.rs"]
mod parse_name;
#[path = "phenone_locants.rs"]
mod phenone_locants;
#[path = "public_api_stress.rs"]
mod public_api_stress;
#[path = "systematic_names.rs"]
mod systematic_names;
