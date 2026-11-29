//! A tautomer-pick candidate failure names the candidate and its error.

use chematic_smiles::{RdkitSmilesError, RdkitTautomerPickError};

#[test]
fn candidate_failure_message_names_index_and_cause() {
    let err = RdkitTautomerPickError::Candidate {
        index: 3,
        error: RdkitSmilesError::Unsupported("ring finder".into()),
    };
    let text = err.to_string();
    assert!(text.starts_with("candidate 3: "), "{text}");
    assert!(text.contains("ring finder"), "{text}");
}
