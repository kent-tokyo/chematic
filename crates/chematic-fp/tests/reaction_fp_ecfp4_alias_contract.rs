//! `reaction_fp_ecfp4` is the default-configuration reaction fingerprint.
use chematic_fp::{reaction_fp, reaction_fp_ecfp4};

#[test]
fn ecfp4_reaction_fingerprint_matches_the_default() {
    let rxn = chematic_rxn::parse_reaction("CCO>>CC=O").unwrap();
    assert_eq!(
        format!("{:?}", reaction_fp_ecfp4(&rxn)),
        format!("{:?}", reaction_fp(&rxn))
    );
}
