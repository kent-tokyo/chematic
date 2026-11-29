//! The ambiguous RDKit-parity ring model error names both counts.

use chematic_smarts::RdkitParityError;

#[test]
fn ambiguous_ring_model_message_names_cations_and_rings() {
    let err = RdkitParityError::RingModelAmbiguous {
        aromatic_cations: 2,
        extra_rings: 3,
    };
    let text = err.to_string();
    assert!(text.contains("ambiguous for 2 aromatic cations"), "{text}");
    assert!(text.contains("3 replacement rings"), "{text}");
}
