//! All chematic-inchi integration tests in one binary, so the crate and its
//! dependencies are linked once instead of once per file.

#[path = "accurate_cip_preflight.rs"]
mod accurate_cip_preflight;
#[path = "aromatic_explicit_ring_double.rs"]
mod aromatic_explicit_ring_double;
#[path = "aromatic_nitrogen_kekule.rs"]
mod aromatic_nitrogen_kekule;
#[path = "aromatic_recovery.rs"]
mod aromatic_recovery;
#[path = "aromatic_stereo_recovery.rs"]
mod aromatic_stereo_recovery;
#[path = "boron_hydride_kekule.rs"]
mod boron_hydride_kekule;
#[path = "common_molecules_standard_inchi.rs"]
mod common_molecules_standard_inchi;
#[path = "cross_binding_contract.rs"]
mod cross_binding_contract;
#[path = "dedup_fixtures.rs"]
mod dedup_fixtures;
#[path = "explicit_h_stereo.rs"]
mod explicit_h_stereo;
#[path = "ez_stash_stereo0d.rs"]
mod ez_stash_stereo0d;
#[path = "halogen_oxo_rdkit_contract.rs"]
mod halogen_oxo_rdkit_contract;
#[path = "inchi_charge_layer_malformed_contract.rs"]
mod inchi_charge_layer_malformed_contract;
#[path = "inchi_isotope_layer_rdkit_contract.rs"]
mod inchi_isotope_layer_rdkit_contract;
#[path = "inchi_key_layer_shape_contract.rs"]
mod inchi_key_layer_shape_contract;
#[path = "inchi_read_restore_contract.rs"]
mod inchi_read_restore_contract;
#[path = "inchi_read_roundtrip_contract.rs"]
mod inchi_read_roundtrip_contract;
#[path = "inchi_read_upstream_issues.rs"]
mod inchi_read_upstream_issues;
#[path = "indexed_graph_relation.rs"]
mod indexed_graph_relation;
#[path = "invert_stereocenter_p0_stereo_invariance.rs"]
mod invert_stereocenter_p0_stereo_invariance;
#[path = "kekule_s0_stereo_invariance.rs"]
mod kekule_s0_stereo_invariance;
#[path = "native_inchi_atom_limit_contract.rs"]
mod native_inchi_atom_limit_contract;
#[path = "pure_inchi_isotope_layer_contract.rs"]
mod pure_inchi_isotope_layer_contract;
#[path = "pure_inchi_layer_edge_contract.rs"]
mod pure_inchi_layer_edge_contract;
#[path = "rdkit_hydrogen_inchi.rs"]
mod rdkit_hydrogen_inchi;
#[path = "rdkit_inchi_read.rs"]
mod rdkit_inchi_read;
#[path = "rdkit_smiles_inchi.rs"]
mod rdkit_smiles_inchi;
#[path = "rdkit_symmetric_cage_stereo.rs"]
mod rdkit_symmetric_cage_stereo;
#[path = "restore_limits.rs"]
mod restore_limits;
#[path = "ring_lone_pair_rdkit_reading.rs"]
mod ring_lone_pair_rdkit_reading;
#[path = "standard_inchi.rs"]
mod standard_inchi;
#[path = "string_parser_layer_edge_contract.rs"]
mod string_parser_layer_edge_contract;
#[path = "three_coordinate_stereo_rdkit_contract.rs"]
mod three_coordinate_stereo_rdkit_contract;
