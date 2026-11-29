//! Writing an invalid reaction document as RXN reports the document error.
use chematic_mol::{RxnDocumentError, write_rxn_document};
use chematic_rxn::ReactionDocument;

#[test]
fn invalid_documents_are_refused_before_writing() {
    let doc = ReactionDocument {
        id: String::new(),
        steps: Vec::new(),
        provenance: Vec::new(),
    };
    assert!(matches!(
        write_rxn_document(&doc),
        Err(RxnDocumentError::Document(_))
    ));
}
