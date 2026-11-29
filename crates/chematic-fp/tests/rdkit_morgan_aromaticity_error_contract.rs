//! RDKit-parity aromaticity failures convert into the Morgan error type and
//! keep their reason.

use chematic_fp::RdkitMorganError;
use chematic_perception::AromaticityError;

#[test]
fn aromaticity_failure_converts_and_keeps_reason() {
    let err = RdkitMorganError::from(AromaticityError::KekulizationFailed {
        reason: "odd ring".into(),
    });
    assert!(matches!(err, RdkitMorganError::Aromaticity(_)));
    assert!(err.to_string().contains("odd ring"), "{err}");
}
