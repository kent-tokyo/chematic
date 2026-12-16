//! `chematic validate` exit status: 0 all accepted, 1 some rejected,
//! 2 argument error, 3 I/O error.
use std::process::Command;

const GOOD: &str = "ethanol\n  test\n\n  3  2  0  0  0  0  0  0  0  0999 V2000\n    0.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n    1.5000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n    2.0000    1.0000    0.0000 O   0  0  0  0  0  0  0  0  0  0  0  0\n  1  2  1  0\n  2  3  1  0\nM  END\n$$$$\n";
const BROKEN: &str = "broken\n  test\n\n  2  1  0  0  0  0  0  0  0  0999 V2000\n    0.0000    0.0000    0.0000 C   0  0\nM  END\n$$$$\n";

fn validate(args: &[&str]) -> std::process::Output {
    Command::new(env!("CARGO_BIN_EXE_chematic"))
        .arg("validate")
        .args(args)
        .output()
        .unwrap()
}

#[test]
fn exit_status_follows_the_outcome() {
    let dir = tempfile::tempdir().unwrap();
    let good = dir.path().join("good.sdf");
    std::fs::write(&good, GOOD.repeat(2)).unwrap();
    let mixed = dir.path().join("mixed.sdf");
    std::fs::write(&mixed, [GOOD, BROKEN].concat()).unwrap();
    let good = good.display().to_string();
    let mixed = mixed.display().to_string();

    let out = validate(&[&good]);
    assert_eq!(out.status.code(), Some(0), "{out:?}");
    assert!(String::from_utf8_lossy(&out.stdout).contains("2"));

    let out = validate(&[&mixed, "--json"]);
    assert_eq!(out.status.code(), Some(1), "{out:?}");
    let report: serde_json::Value = serde_json::from_slice(&out.stdout).unwrap();
    assert_eq!(report["summary"]["rejected"], 1);

    let missing = dir.path().join("missing.sdf").display().to_string();
    let out = validate(&[&missing]);
    assert_eq!(out.status.code(), Some(3), "{out:?}");
    assert!(String::from_utf8_lossy(&out.stderr).contains("missing.sdf"));

    let out = validate(&[&good, "--resume"]);
    assert_ne!(out.status.code(), Some(0), "{out:?}");
}
