//! RDKit-parity ring-model errors from aromaticity preprocessing name the
//! underlying failure.

use chematic_perception::AromaticityError;
use chematic_smarts::RdkitParityError;

#[test]
fn aromaticity_preprocessing_failure_message_includes_cause() {
    let err = RdkitParityError::Aromaticity(AromaticityError::KekulizationFailed {
        reason: "odd ring".into(),
    });
    let text = err.to_string();
    assert!(
        text.starts_with("RDKit-parity aromaticity preprocessing failed"),
        "{text}"
    );
    assert!(text.contains("odd ring"), "{text}");
}
