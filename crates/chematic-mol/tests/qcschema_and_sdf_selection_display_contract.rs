//! Error messages for non-finite QCSchema fields and SDF selection I/O
//! failures name the field and the underlying error.

use chematic_mol::{MolParseError, QcSchemaError, SdfSelectionError};

#[test]
fn non_finite_qcschema_field_is_named() {
    let err = QcSchemaError::NonFinite {
        field: "geometry".into(),
    };
    assert_eq!(
        err.to_string(),
        "QCSchema: field 'geometry' is NaN or Infinity, which is not allowed"
    );
}

#[test]
fn sdf_selection_read_error_shows_the_io_failure() {
    let err = SdfSelectionError::Read(MolParseError::Io("disk gone".into()));
    assert_eq!(err.to_string(), "IO error: disk gone");
}
