//! Reader and writer errors without a dedicated fixture still render a
//! readable message.
use chematic_mol::{CdxmlError, CubeError, HinError, NucleicAcidError, ReactionCdxmlError};

#[test]
fn error_variants_render_readable_messages() {
    assert_eq!(
        CdxmlError::AmbiguousPageId("p1".into()).to_string(),
        "ambiguous page id: p1"
    );
    assert_eq!(
        HinError::ResourceLimit.to_string(),
        "HIN resource limit exceeded"
    );
    assert!(
        NucleicAcidError::InvalidJson {
            message: "eof".into()
        }
        .to_string()
        .contains("eof")
    );
    assert_eq!(
        ReactionCdxmlError::Allocation.to_string(),
        "reaction CDXML allocation failed"
    );
    assert!(
        CubeError::TooManyAtoms { limit: 9 }
            .to_string()
            .contains("9-atom limit")
    );
}
