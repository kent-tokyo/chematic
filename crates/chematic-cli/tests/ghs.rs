use std::{
    io::Write,
    process::{Command, Stdio},
};

fn fixture() -> String {
    format!(
        "{}/../chematic-ghs/tests/fixtures/synthetic-catalog.json",
        env!("CARGO_MANIFEST_DIR")
    )
}

#[test]
fn ghs_queries_preserve_explicit_local_evidence_without_predictions() {
    let output = Command::new(env!("CARGO_BIN_EXE_chematic"))
        .args([
            "ghs",
            "--name",
            "Synthetic QA material",
            "--jurisdiction",
            "TEST",
            "--as-of",
            "2026-12-27",
            "--catalog",
            &fixture(),
        ])
        .output()
        .unwrap();
    assert!(
        output.status.success(),
        "{}",
        String::from_utf8_lossy(&output.stderr)
    );
    let r: serde_json::Value = serde_json::from_slice(&output.stdout).unwrap();
    assert_eq!(r["state"], "found");
    assert_eq!(
        r["matches"][0]["record"]["classifications"][0]["signal_words"],
        serde_json::json!(["危険", "警告"])
    );
}

#[test]
fn ghs_jsonl_retains_errors_and_requires_explicit_catalog() {
    let bin = env!("CARGO_BIN_EXE_chematic");
    assert!(
        !Command::new(bin)
            .args(["ghs", "--name", "anything", "--as-of", "2026-12-27"])
            .output()
            .unwrap()
            .status
            .success()
    );
    let mut p = Command::new(bin)
        .args([
            "ghs",
            "--input",
            "-",
            "--jurisdiction",
            "TEST",
            "--as-of",
            "2026-12-27",
            "--catalog",
            &fixture(),
        ])
        .stdin(Stdio::piped())
        .stdout(Stdio::piped())
        .stderr(Stdio::piped())
        .spawn()
        .unwrap();
    p.stdin
        .take()
        .unwrap()
        .write_all(b"{\"name\":\"Synthetic QA material\"}\n{\"cas\":\"bad\"}\n")
        .unwrap();
    let out = p.wait_with_output().unwrap();
    assert!(out.status.success());
    let r: Vec<serde_json::Value> = String::from_utf8(out.stdout)
        .unwrap()
        .lines()
        .map(|s| serde_json::from_str(s).unwrap())
        .collect();
    assert_eq!(r.len(), 2);
    assert_eq!(r[0]["result"]["state"], "found");
    assert!(r[1]["error"].is_string());
}
