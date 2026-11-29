//! `chematic standardize` reports pipeline warnings in its JSON output.
use serde_json::Value;
use std::process::Command;

fn standardize(args: &[&str]) -> Value {
    let output = Command::new(env!("CARGO_BIN_EXE_chematic"))
        .arg("standardize")
        .args(args)
        .output()
        .unwrap();
    assert!(output.status.success(), "{output:?}");
    serde_json::from_slice(&output.stdout).unwrap()
}

#[test]
fn valence_warnings_are_listed_with_codes() {
    let report = standardize(&["CC(C)(C)(C)(C)C"]);
    assert_eq!(report["status"], "unchanged");
    let warnings = report["warnings"].as_array().unwrap();
    assert_eq!(warnings[0]["code"], "input_valence_validation_failed");
    assert!(warnings.iter().all(|w| w["message"].is_string()));
}

#[test]
fn a_changed_structure_with_warnings_completes_with_warnings() {
    let report = standardize(&["CC(C)(C)(C)(C)C.O", "--largest-fragment-only"]);
    assert_eq!(report["status"], "completed_with_warnings");
    assert!(!report["warnings"].as_array().unwrap().is_empty());
}
