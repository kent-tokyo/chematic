//! A POSCAR write refusal explains what could not be written.

use chematic_crystal::PoscarError;

#[test]
fn unwritable_message_includes_detail() {
    let err = PoscarError::Unwritable {
        detail: "species name contains whitespace".into(),
    };
    assert_eq!(
        err.to_string(),
        "cannot write POSCAR: species name contains whitespace"
    );
}
