//! All chematic-perception integration tests in one binary, so the crate and its
//! dependencies are linked once instead of once per file.

#[path = "aromatic_identity_edits.rs"]
mod aromatic_identity_edits;
#[path = "aromaticity_edge_gate.rs"]
mod aromaticity_edge_gate;
#[path = "authoritative_aromaticity_experimental_contract.rs"]
mod authoritative_aromaticity_experimental_contract;
#[path = "cdk_1353_oxide.rs"]
mod cdk_1353_oxide;
#[path = "ctab_overlap_contract.rs"]
mod ctab_overlap_contract;
#[path = "envelope_rings_across_fragments.rs"]
mod envelope_rings_across_fragments;
#[path = "halogen_oxide_cleanup_bond_orders_contract.rs"]
mod halogen_oxide_cleanup_bond_orders_contract;
#[path = "organometallic_choice_contract.rs"]
mod organometallic_choice_contract;
#[path = "pubchem_exocyclic_donor_parity.rs"]
mod pubchem_exocyclic_donor_parity;
#[path = "rdkit_parity_exocyclic_heteroatom_contract.rs"]
mod rdkit_parity_exocyclic_heteroatom_contract;
#[path = "rdkit_parity_heteroatom_contract.rs"]
mod rdkit_parity_heteroatom_contract;
#[path = "relevant_cycles_too_many_display_contract.rs"]
mod relevant_cycles_too_many_display_contract;
#[path = "stereo_bond_order_contract.rs"]
mod stereo_bond_order_contract;
#[path = "trimmed_ring_search_contract.rs"]
mod trimmed_ring_search_contract;
