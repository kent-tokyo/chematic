//! All chematic-ff integration tests in one binary, so the crate and its
//! dependencies are linked once instead of once per file.

#[path = "charges_3d_and_empty_uff_contract.rs"]
mod charges_3d_and_empty_uff_contract;
#[path = "mmff94_angle_stretch_bend.rs"]
mod mmff94_angle_stretch_bend;
#[path = "mmff94_batch_properties_default_contract.rs"]
mod mmff94_batch_properties_default_contract;
#[path = "mmff94_cation_water.rs"]
mod mmff94_cation_water;
#[path = "mmff94_fused_anion_ring_order.rs"]
mod mmff94_fused_anion_ring_order;
#[path = "mmff94_near_linear_torsion.rs"]
mod mmff94_near_linear_torsion;
#[path = "mmff94_oop_parameters.rs"]
mod mmff94_oop_parameters;
#[path = "mmff94_optimizer_recovery.rs"]
mod mmff94_optimizer_recovery;
#[path = "mmff94_oxygen_h_vdw.rs"]
mod mmff94_oxygen_h_vdw;
#[path = "mmff94_rdkit_bfgs_trajectory.rs"]
mod mmff94_rdkit_bfgs_trajectory;
#[path = "mmff94_rdkit_per_term_energy.rs"]
mod mmff94_rdkit_per_term_energy;
#[path = "mmff94_rdkit_residuals_734.rs"]
mod mmff94_rdkit_residuals_734;
#[path = "mmff94_relevant_cage_angles.rs"]
mod mmff94_relevant_cage_angles;
#[path = "mmff94_silicon_anion_regression.rs"]
mod mmff94_silicon_anion_regression;
#[path = "mmff_aromatic_torsion.rs"]
mod mmff_aromatic_torsion;
#[path = "mmff_dielectric.rs"]
mod mmff_dielectric;
#[path = "mmff_distance_dielectric.rs"]
mod mmff_distance_dielectric;
#[path = "mmff_hetero_torsion_contract.rs"]
mod mmff_hetero_torsion_contract;
#[path = "mmff_minimize_contract.rs"]
mod mmff_minimize_contract;
#[path = "mmff_n_oxide_hydrogen_contract.rs"]
mod mmff_n_oxide_hydrogen_contract;
#[path = "mmff_nontetrahedral.rs"]
mod mmff_nontetrahedral;
#[path = "mmff_partial_charges.rs"]
mod mmff_partial_charges;
#[path = "mmff_relevant_rings.rs"]
mod mmff_relevant_rings;
#[path = "mmff_sp_ring.rs"]
mod mmff_sp_ring;
#[path = "mmff_type_census.rs"]
mod mmff_type_census;
#[path = "mmff_wrapped_error_display_contract.rs"]
mod mmff_wrapped_error_display_contract;
#[path = "public_api_stress.rs"]
mod public_api_stress;
#[path = "rdkit_mmff_empty_field_interruptible_contract.rs"]
mod rdkit_mmff_empty_field_interruptible_contract;
#[path = "uff_element_coverage.rs"]
mod uff_element_coverage;
#[path = "uff_macrocycle_aromatic.rs"]
mod uff_macrocycle_aromatic;
#[path = "uff_nontetrahedral.rs"]
mod uff_nontetrahedral;
