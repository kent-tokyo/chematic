use std::process::Command;
fn fixture() -> String {
    format!(
        "{}/../chematic-sds/tests/fixtures/synthetic-sds.json",
        env!("CARGO_MANIFEST_DIR")
    )
}
#[test]
fn sds_validation_and_roundtrip_report_without_generation() {
    let bin = env!("CARGO_BIN_EXE_chematic");
    let out = Command::new(bin)
        .args(["sds", &fixture()])
        .output()
        .unwrap();
    assert!(
        out.status.success(),
        "{}",
        String::from_utf8_lossy(&out.stderr)
    );
    let v: serde_json::Value = serde_json::from_slice(&out.stdout).unwrap();
    assert_eq!(v["consistent"], true);
    let round = Command::new(bin)
        .args(["sds", &fixture(), "--roundtrip"])
        .output()
        .unwrap();
    assert!(round.status.success());
    let d: serde_json::Value = serde_json::from_slice(&round.stdout).unwrap();
    assert_eq!(d["sections"].as_array().unwrap().len(), 16);
}
#[test]
fn inconsistent_sds_exits_unsuccessfully_with_structured_findings() {
    use std::{io::Write, process::Stdio};
    let mut d: serde_json::Value =
        serde_json::from_str(&std::fs::read_to_string(fixture()).unwrap()).unwrap();
    d["sections"][0]["text"] = "".into();
    let mut p = Command::new(env!("CARGO_BIN_EXE_chematic"))
        .args(["sds", "-"])
        .stdin(Stdio::piped())
        .stdout(Stdio::piped())
        .stderr(Stdio::piped())
        .spawn()
        .unwrap();
    p.stdin
        .take()
        .unwrap()
        .write_all(d.to_string().as_bytes())
        .unwrap();
    let out = p.wait_with_output().unwrap();
    assert!(!out.status.success());
    let r: serde_json::Value = serde_json::from_slice(&out.stdout).unwrap();
    assert_eq!(r["consistent"], false);
}

#[test]
fn compare_and_strict_modes_report_status() {
    let bin = env!("CARGO_BIN_EXE_chematic");
    let same = Command::new(bin)
        .args(["sds", &fixture(), "--compare", &fixture()])
        .output()
        .unwrap();
    assert!(same.status.success());
    let diff: serde_json::Value = serde_json::from_slice(&same.stdout).unwrap();
    assert_eq!(diff["requires_review"], false);
    assert_eq!(diff["changes"].as_array().unwrap().len(), 0);
    let strict = Command::new(bin)
        .args(["sds", &fixture(), "--strict"])
        .output()
        .unwrap();
    assert!(!strict.status.success());
    let review: serde_json::Value = serde_json::from_slice(&strict.stdout).unwrap();
    assert_eq!(review["status"], "needs_review");
}

#[test]
fn screen_and_impact_modes_emit_json() {
    let bin = env!("CARGO_BIN_EXE_chematic");
    let out = Command::new(bin)
        .args(["sds", &fixture(), "--screen", "--as-of", "2026-12-27"])
        .output()
        .unwrap();
    assert!(
        out.status.success(),
        "{}",
        String::from_utf8_lossy(&out.stderr)
    );
    let v: serde_json::Value = serde_json::from_slice(&out.stdout).unwrap();
    assert!(v["identity"].is_array());
    assert!(v["screening"]["hits"].is_array());
    let rules = format!(
        "{}/../chematic-regulatory/data/registry/jp-cscl.json",
        env!("CARGO_MANIFEST_DIR")
    );
    let dir = std::env::temp_dir().join(format!("chematic-sds-impact-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let list = dir.join("rules.json");
    let one = std::fs::read_to_string(rules).unwrap();
    std::fs::write(&list, format!("[{one}]")).unwrap();
    let lines = dir.join("documents.jsonl");
    let document: serde_json::Value =
        serde_json::from_str(&std::fs::read_to_string(fixture()).unwrap()).unwrap();
    std::fs::write(&lines, format!("{document}\n\nnot json\n")).unwrap();
    let list = list.to_str().unwrap();
    let out = Command::new(bin)
        .args(["sds", lines.to_str().unwrap(), "--impact", list, list])
        .output()
        .unwrap();
    std::fs::remove_dir_all(&dir).unwrap();
    assert!(!out.status.success());
    let text = String::from_utf8(out.stdout).unwrap();
    let mut rows = text.lines();
    assert!(rows.next().unwrap().contains("\"changes\":[]"));
    assert!(rows.next().unwrap().contains("\"line\":3"));
    assert!(rows.next().is_none());
}

#[test]
fn mhlw_conversion_runs_in_both_directions() {
    let bin = env!("CARGO_BIN_EXE_chematic");
    let out = Command::new(bin)
        .args(["sds", &fixture(), "--to-mhlw"])
        .output()
        .unwrap();
    assert!(out.status.success());
    assert!(String::from_utf8_lossy(&out.stderr).contains("not_written"));
    let dir = std::env::temp_dir().join(format!("chematic-sds-mhlw-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let path = dir.join("mhlw.json");
    std::fs::write(&path, &out.stdout).unwrap();
    let back = Command::new(bin)
        .args(["sds", path.to_str().unwrap(), "--from-mhlw"])
        .output()
        .unwrap();
    std::fs::remove_dir_all(&dir).unwrap();
    assert!(back.status.success());
    let d: serde_json::Value = serde_json::from_slice(&back.stdout).unwrap();
    assert_eq!(d["sections"].as_array().unwrap().len(), 16);
    assert!(String::from_utf8_lossy(&back.stderr).contains("text_only"));
}
