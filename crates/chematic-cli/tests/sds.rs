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
