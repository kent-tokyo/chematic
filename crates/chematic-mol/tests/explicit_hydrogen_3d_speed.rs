//! Reading a 3D record with explicit hydrogens must not slow down with the
//! number of CH2 and CH3 groups.
//!
//! Each CH2 and CH3 used to double the work of the stereo check, so some of
//! these records did not finish in 20 seconds. The limit is far above what
//! they need, so that a slow machine does not fail the test.

use std::time::Duration;

fn read_promptly(name: &str, block: &'static str) {
    let (send, receive) = std::sync::mpsc::channel();
    std::thread::spawn(move || {
        let _ = send.send(chematic_mol::parse_mol(block).map(|(mol, _)| mol));
    });
    let mol = receive
        .recv_timeout(Duration::from_secs(20))
        .unwrap_or_else(|_| panic!("{name} is not read in time"))
        .unwrap();
    assert!(
        mol.atoms().any(|(_, a)| a.element.symbol() == "H"),
        "{name}"
    );
}

macro_rules! record {
    ($name:literal) => {
        (
            $name,
            include_str!(concat!("fixtures/explicit-h-3d-", $name, ".mol")),
        )
    };
}

/// An NCI manganese complex, an NCI tert-butyl ketal, an aziridine
/// phosphazene, a cage amine and an octapeptide, embedded by RDKit.
#[test]
fn records_with_explicit_hydrogens_are_read_promptly() {
    for (name, block) in [
        record!("symmetric-ch2"),
        record!("tert-butyl-dioxane"),
        record!("aziridine-phosphazene"),
        record!("cage-amine"),
        record!("octapeptide"),
    ] {
        read_promptly(name, block);
    }
}
