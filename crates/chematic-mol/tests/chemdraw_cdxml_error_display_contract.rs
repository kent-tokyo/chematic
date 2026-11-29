//! A ChemDraw error wrapping a CDXML failure shows the CDXML message.

use chematic_mol::{CdxmlError, ChemDrawError};

#[test]
fn wrapped_cdxml_error_shows_its_own_message() {
    let inner = CdxmlError::UnknownAtomicNumber(250);
    let expected = inner.to_string();
    assert_eq!(ChemDrawError::Cdxml(inner).to_string(), expected);
}
