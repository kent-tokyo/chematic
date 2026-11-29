//! Boundary contracts for fingerprint containers and empty or oversized
//! molecules.

use chematic_fp::{
    BitVec2048, BitVecN, MhfpConfig, TopoPathConfig, erg, mhfp_with_config, rdkit_rdk_fp,
    tanimoto_topo_path, topo_path,
};

fn mol(smiles: &str) -> chematic_core::Molecule {
    chematic_smiles::parse(smiles).unwrap()
}

fn empty() -> chematic_core::Molecule {
    chematic_core::MoleculeBuilder::new().build()
}

#[test]
fn empty_bit_vectors_are_identical_under_dice_and_tanimoto() {
    assert_eq!(BitVec2048::new().dice(&BitVec2048::new()), 1.0);
    assert_eq!(BitVecN::new(512).tanimoto(&BitVecN::new(512)), 1.0);
}

#[test]
fn bitvecn_converts_to_2048_only_at_that_width() {
    assert!(BitVecN::new(1024).to_bitvec2048().is_none());
    let mut wide = BitVecN::new(2048);
    wide.set(7);
    let narrow = wide.to_bitvec2048().unwrap();
    assert!(narrow.get(7));
}

#[test]
#[should_panic(expected = "out of range for BitVecN (max 63)")]
fn bitvecn_set_rejects_an_out_of_range_bit() {
    BitVecN::new(64).set(64);
}

#[test]
#[should_panic(expected = "out of range for BitVecN (max 63)")]
fn bitvecn_get_rejects_an_out_of_range_bit() {
    let _ = BitVecN::new(64).get(64);
}

#[test]
fn path_fingerprints_of_empty_and_identical_molecules() {
    assert_eq!(
        topo_path(&empty(), &TopoPathConfig::default()).popcount(),
        0
    );
    let ethanol = mol("CCO");
    assert_eq!(tanimoto_topo_path(&ethanol, &ethanol), 1.0);
    let rdk = rdkit_rdk_fp(&ethanol);
    assert_eq!(chematic_fp::rdkit_rdk::tanimoto_rdkit_rdk(&rdk, &rdk), 1.0);
}

#[test]
fn mhfp_of_an_empty_molecule_fills_every_lane() {
    let config = MhfpConfig {
        num_hashes: 16,
        ..MhfpConfig::default()
    };
    let fp = mhfp_with_config(&empty(), &config);
    assert_eq!(fp.num_hashes, 16);
    assert!(fp.hashes.iter().all(|&h| h == u64::MAX));

    let no_lanes = MhfpConfig {
        num_hashes: 0,
        ..MhfpConfig::default()
    };
    let zero = mhfp_with_config(&mol("CCO"), &no_lanes);
    assert_eq!(zero.tanimoto(&zero), 1.0);
}

#[test]
fn erg_handles_empty_and_many_node_molecules() {
    assert_eq!(
        chematic_fp::erg::ErgNodeType::default(),
        chematic_fp::erg::ErgNodeType::new()
    );
    let _ = erg(&empty());
    let long = "NCCC".repeat(140);
    let fp = erg(&mol(&long));
    assert_eq!(fp.tanimoto(&fp), 1.0);
}
