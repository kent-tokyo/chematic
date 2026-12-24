//! Reading a 3D record with explicit hydrogens must not slow down with the
//! number of CH2 and CH3 groups.

use std::time::Duration;

/// An NCI manganese complex embedded by RDKit. Every CH2 and CH3 used to double the
/// work of the stereo check, so this record did not finish in 20 seconds.
#[test]
fn symmetric_groups_with_explicit_hydrogens_are_read_promptly() {
    let block = include_str!("fixtures/explicit-h-3d-symmetric-ch2.mol");
    let (send, receive) = std::sync::mpsc::channel();
    std::thread::spawn(move || {
        let _ = send.send(chematic_mol::parse_mol(block).map(|(mol, _)| mol));
    });
    let mol = receive
        .recv_timeout(Duration::from_secs(20))
        .expect("the record is read in time")
        .unwrap();
    assert!(mol.atoms().any(|(_, a)| a.element.symbol() == "H"));
}
