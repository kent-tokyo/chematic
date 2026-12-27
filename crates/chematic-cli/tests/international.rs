use std::process::Command;
#[test]
fn source_code_cli_uses_explicit_namespace_and_caller_registry() {
    let file = format!(
        "{}/../chematic-regulatory/tests/fixtures/synthetic-international.json",
        env!("CARGO_MANIFEST_DIR")
    );
    let out = Command::new(env!("CARGO_BIN_EXE_chematic"))
        .args([
            "regulatory",
            "--registry",
            &file,
            "--law",
            "us_tsca",
            "--namespace",
            "accession_number",
            "--code",
            "QA-ACCESSION",
            "--as-of",
            "2026-12-27",
        ])
        .output()
        .unwrap();
    assert!(
        out.status.success(),
        "{}",
        String::from_utf8_lossy(&out.stderr)
    );
    let r: serde_json::Value = serde_json::from_slice(&out.stdout).unwrap();
    assert_eq!(r["status"], "needs_review");
    assert!(
        r["matches"][0]["entry"]["cas_numbers"]
            .as_array()
            .unwrap()
            .is_empty()
    );
}
