//! The internal-invariant canonicalization error carries its detail.

use chematic_smiles::CanonicalizationError;

#[test]
fn invalid_internal_mapping_message_includes_detail() {
    let err = CanonicalizationError::InvalidInternalMapping {
        detail: "rank collision".into(),
    };
    assert_eq!(
        err.to_string(),
        "internal canonicalization invariant violated: rank collision"
    );
}
