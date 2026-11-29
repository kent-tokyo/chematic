//! Native InChI size limits: the C library refuses molecules above its
//! default input atom cap, and the Rust guard refuses atom counts that would
//! wrap the library's 16-bit counters, both as typed errors.
#![cfg(feature = "native-inchi")]

use chematic_inchi::{InchiError, standard_inchi};

fn carbon_chain(n: usize) -> chematic_core::Molecule {
    chematic_smiles::parse(&"C".repeat(n)).expect("linear alkane parses")
}

#[test]
fn chain_above_library_cap_is_a_library_error() {
    let err = standard_inchi(&carbon_chain(1100)).expect_err("above the default 1024-atom cap");
    assert!(matches!(err, InchiError::LibError(_)), "{err}");
    assert!(err.to_string().starts_with("InChI library error"));
}

#[test]
fn chain_above_i16_range_is_rejected_before_the_library() {
    let err = standard_inchi(&carbon_chain(32_800)).expect_err("above the i16 atom-count range");
    let InchiError::InvalidInput(message) = &err else {
        panic!("expected InvalidInput, got {err}");
    };
    assert!(message.contains("32800 heavy atoms"), "{message}");
}

#[test]
fn error_messages_name_their_cause() {
    assert_eq!(
        InchiError::NullOutput.to_string(),
        "InChI library returned null output"
    );
    assert_eq!(
        InchiError::InvalidInput("x".into()).to_string(),
        "invalid InChI input: x"
    );
    assert_eq!(
        InchiError::KekulizationFailed("y".into()).to_string(),
        "Kekulization failed: y"
    );
}

#[test]
fn oversized_molecule_is_reported_as_verification_unavailable() {
    use chematic_inchi::dedup::{
        DedupRelation, IdentityPolicy, compare_molecules_with_accurate_cip_preflight,
        deduplicate_verified, deduplicate_verified_with_accurate_cip_preflight,
    };
    let mols = vec![carbon_chain(1100), chematic_smiles::parse("CCO").unwrap()];
    for policy in [
        IdentityPolicy::StandardInchiString,
        IdentityPolicy::StereoIgnored,
        IdentityPolicy::IsotopeIgnored,
    ] {
        let plain = deduplicate_verified(&mols, policy);
        assert_eq!(plain.verification_unavailable, vec![0]);
        let preflight = deduplicate_verified_with_accurate_cip_preflight(&mols, policy);
        assert_eq!(preflight.verification_unavailable, vec![0]);
        assert_eq!(
            compare_molecules_with_accurate_cip_preflight(&mols[0], &mols[1], policy),
            DedupRelation::VerificationUnavailable
        );
    }
}

#[test]
fn isotopic_dihydro_stereocentre_is_reported_as_verification_unavailable() {
    use chematic_inchi::dedup::{IdentityPolicy, deduplicate_verified_with_accurate_cip_preflight};
    let mols = vec![chematic_smiles::parse("[2H][C@]([3H])(C)O").unwrap()];
    let report = deduplicate_verified_with_accurate_cip_preflight(
        &mols,
        IdentityPolicy::StandardInchiString,
    );
    assert_eq!(report.verification_unavailable, vec![0]);
}
