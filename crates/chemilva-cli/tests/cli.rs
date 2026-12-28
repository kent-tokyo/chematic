//! Exit statuses of the `chemilva` binary. Output equivalence with the legacy
//! CLI is checked by `scripts/checks/check_chemilva_parity.py`.
use std::{
    io::Write,
    process::{Command, Output, Stdio},
};

fn run(args: &[&str], stdin: &str) -> Output {
    let mut child = Command::new(env!("CARGO_BIN_EXE_chemilva"))
        .args(args)
        .current_dir(concat!(
            env!("CARGO_MANIFEST_DIR"),
            "/../../tests/chemilva/inputs"
        ))
        .stdin(Stdio::piped())
        .stdout(Stdio::piped())
        .stderr(Stdio::piped())
        .spawn()
        .unwrap();
    // Argument errors exit before reading, so a broken pipe is expected there.
    let _ = child.stdin.take().unwrap().write_all(stdin.as_bytes());
    child.wait_with_output().unwrap()
}

fn status(args: &[&str], stdin: &str) -> i32 {
    run(args, stdin).status.code().unwrap()
}

#[test]
fn detailed_exit_statuses_are_distinct() {
    let doc = include_str!("../../../tests/chemilva/inputs/synthetic-sds.json");
    let mut claimed: serde_json::Value = serde_json::from_str(doc).unwrap();
    claimed["jurisdiction"] = "JP".into();
    claimed["regulations"] = serde_json::json!([{"law": "jp_prtr", "subject": {"kind": "product"},
        "as_of": "2026-12-27", "status": "applicable", "conditions_verified": true,
        "rationale": "synthetic", "references": [{"source_id": "qa", "locator": "x"}]}]);
    assert_eq!(status(&["sds", "-", "--detailed"], &claimed.to_string()), 0);
    claimed["composition"]["components"] = serde_json::json!([]);
    assert_eq!(status(&["sds", "-", "--detailed"], &claimed.to_string()), 1);
    assert_eq!(status(&["sds", "-", "--detailed"], "{"), 2);
    assert_eq!(status(&["sds", "no-such-file", "--detailed"], ""), 2);
    assert_eq!(status(&["sds", "-", "--detailed", "--roundtrip"], doc), 2);
    assert_eq!(status(&["sds", "synthetic-sds.json", "--detailed"], ""), 3);
}

#[test]
fn legacy_behaviour_is_kept_without_detailed() {
    assert_eq!(status(&["sds", "synthetic-sds.json"], ""), 0);
    assert_eq!(status(&["sds", "-"], "{"), 2);
}
