//! All chematic-crystal integration tests in one binary, so the crate and its
//! dependencies are linked once instead of once per file.

#[path = "extreme_cutoff_contract.rs"]
mod extreme_cutoff_contract;
#[path = "fingerprint_species_limit_contract.rs"]
mod fingerprint_species_limit_contract;
#[path = "handedness.rs"]
mod handedness;
#[path = "lattice_extreme_validation_contract.rs"]
mod lattice_extreme_validation_contract;
#[path = "neighbor.rs"]
mod neighbor;
#[path = "neighbor_bounded_fallback_contract.rs"]
mod neighbor_bounded_fallback_contract;
#[path = "periodicity.rs"]
mod periodicity;
#[path = "poscar_error_display_contract.rs"]
mod poscar_error_display_contract;
#[path = "poscar_unwritable_display_contract.rs"]
mod poscar_unwritable_display_contract;
