//! Checked-writer errors render their location and detail.
use chematic_mol::{OrcaWriteError, PqrWriteError};

#[test]
fn checked_writer_errors_render_their_detail() {
    let orca = OrcaWriteError("atom budget".into());
    assert_eq!(orca.to_string(), "ORCA checked output: atom budget");
    let pqr = PqrWriteError {
        atom: Some(2),
        detail: "radius".into(),
    };
    assert_eq!(pqr.to_string(), "PQR output Some(2): radius");
}
