use std::process::Command;
#[test]
fn mixture_binding_preserves_exact_boundary_and_sources() {
    let path = format!(
        "{}/../chemilva-regulatory/tests/fixtures",
        env!("CARGO_MANIFEST_DIR")
    );
    let out = Command::new(env!("CARGO_BIN_EXE_chematic"))
        .args([
            "mixture",
            &format!("{path}/synthetic-mixture.json"),
            "--rules",
            &format!("{path}/synthetic-rules.json"),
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
    assert_eq!(r["assessments"][0]["status"], "applicable");
    assert_eq!(r["assessments"][0]["total"]["min"], "0.3");
    assert!(r["input_sources"].is_object());
}
