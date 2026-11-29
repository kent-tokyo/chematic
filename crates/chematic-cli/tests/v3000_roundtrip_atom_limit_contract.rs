//! `chematic convert` V3000 -> V3000 keeps the CLI's 10,000-atom molecule limit.
use std::io::Write;
use std::process::{Command, Stdio};

#[test]
fn v3000_roundtrip_refuses_molecules_beyond_the_cli_atom_limit() {
    let mut builder = chematic_core::MoleculeBuilder::new();
    for _ in 0..10_001 {
        builder.add_atom(chematic_core::Atom::new(chematic_core::Element::HE));
    }
    let mol = builder.build();
    let coords: Vec<(f64, f64)> = (0..10_001).map(|i| (i as f64, 0.0)).collect();
    let block = chematic_mol::write_mol_v3000(
        &mol,
        &chematic_mol::mol2000::MolMetadata::default(),
        &coords,
    );
    let mut child = Command::new(env!("CARGO_BIN_EXE_chematic"))
        .args([
            "convert",
            "--input-format",
            "v3000",
            "--output-format",
            "v3000",
        ])
        .stdin(Stdio::piped())
        .stdout(Stdio::piped())
        .stderr(Stdio::piped())
        .spawn()
        .unwrap();
    child
        .stdin
        .take()
        .unwrap()
        .write_all(block.as_bytes())
        .unwrap();
    let output = child.wait_with_output().unwrap();
    assert!(!output.status.success());
    let stderr = String::from_utf8_lossy(&output.stderr);
    assert!(
        stderr.contains("molecule exceeds maximum atom count (10000)"),
        "{stderr}"
    );
}
