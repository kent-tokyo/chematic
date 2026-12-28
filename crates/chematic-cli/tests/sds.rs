use std::process::Command;
fn fixture() -> String {
    format!(
        "{}/../../tests/chemilva/inputs/synthetic-sds.json",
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
    assert!(String::from_utf8_lossy(&out.stderr).contains("moved to `chemilva sds`"));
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
