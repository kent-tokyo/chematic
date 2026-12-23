//! Error text and emptiness of the dynamic fingerprint index.

use chematic_fp::search::FpType;
use chematic_fp::search::{DynamicFingerprintIndex, DynamicIndexError};

#[test]
fn an_empty_index_and_its_exhaustion_error() {
    let index = DynamicFingerprintIndex::new(FpType::Ecfp4);
    assert!(index.is_empty());
    assert_eq!(index.len(), 0);
    assert_eq!(
        DynamicIndexError::IdExhausted.to_string(),
        "stable ID space exhausted"
    );
}
