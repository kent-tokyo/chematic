//! `chematic convert --checked` on whole-file input (not SDF / SMILES) and
//! from stdin, and `chematic diff` between two files.
use std::io::Write;
use std::process::{Command, Stdio};

fn chematic(args: &[&str], stdin: &str) -> std::process::Output {
    let mut child = Command::new(env!("CARGO_BIN_EXE_chematic"))
        .args(args)
        .stdin(Stdio::piped())
        .stdout(Stdio::piped())
        .stderr(Stdio::piped())
        .spawn()
        .unwrap();
    child
        .stdin
        .take()
        .unwrap()
        .write_all(stdin.as_bytes())
        .unwrap();
    child.wait_with_output().unwrap()
}

/// Two records: a stereocentre (lost in plain MOL2) and ethanol.
fn cml_input(dir: &std::path::Path) -> String {
    let smi = dir.join("in.smi");
    std::fs::write(&smi, "C[C@H](N)O\tchiral\nCCO\tethanol\n").unwrap();
    let cml = dir.join("in.cml");
    let out = chematic(
        &[
            "convert",
            "--checked",
            "--input-format",
            "smi",
            "--output-format",
            "cml",
            "-i",
            &smi.display().to_string(),
            "-o",
            &cml.display().to_string(),
        ],
        "",
    );
    assert!(out.status.success(), "{out:?}");
    cml.display().to_string()
}

#[test]
fn whole_file_and_stdin_checked_conversion() {
    let dir = tempfile::tempdir().unwrap();
    let cml = cml_input(dir.path());
    let report = dir.path().join("report.jsonl").display().to_string();
    let rejected = dir.path().join("rejected.cml").display().to_string();
    let output = dir.path().join("out.sdf").display().to_string();

    // CML -> SDF keeps everything.
    let out = chematic(
        &[
            "convert",
            "--checked",
            "--input-format",
            "auto",
            "-i",
            &cml,
            "--output-format",
            "sdf",
            "-o",
            &output,
            "--report",
            &report,
        ],
        "",
    );
    assert_eq!(out.status.code(), Some(0), "{out:?}");
    assert_eq!(
        std::fs::read_to_string(&output)
            .unwrap()
            .matches("$$$$")
            .count(),
        2
    );

    // CML -> plain MOL2 loses the stereocentre: rejected, rewritten as CML.
    let out = chematic(
        &[
            "convert",
            "--checked",
            "--input-format",
            "auto",
            "-i",
            &cml,
            "--output-format",
            "mol2",
            "-o",
            &dir.path().join("out.mol2").display().to_string(),
            "--rejected",
            &rejected,
            "--on-error",
            "continue",
            "--report",
            &report,
        ],
        "",
    );
    assert_eq!(out.status.code(), Some(1), "{out:?}");
    assert!(std::fs::read_to_string(&rejected).unwrap().contains("cml"));

    // Whole-file input cannot checkpoint.
    let ck = dir.path().join("ck.json").display().to_string();
    let out = chematic(
        &[
            "convert",
            "--checked",
            "--input-format",
            "auto",
            "-i",
            &cml,
            "--output-format",
            "sdf",
            "--checkpoint",
            &ck,
        ],
        "",
    );
    assert_ne!(out.status.code(), Some(0), "{out:?}");

    // Standard input.
    let out = chematic(
        &[
            "convert",
            "--checked",
            "--input-format",
            "smi",
            "--output-format",
            "sdf",
        ],
        "CCO ethanol\nc1ccccc1 benzene\n",
    );
    assert_eq!(out.status.code(), Some(0), "{out:?}");
    assert_eq!(
        String::from_utf8_lossy(&out.stdout).matches("$$$$").count(),
        2
    );
    let out = chematic(
        &[
            "convert",
            "--checked",
            "--input-format",
            "smi",
            "--output-format",
            "sdf",
            "--checkpoint",
            &ck,
        ],
        "CCO\n",
    );
    assert_ne!(out.status.code(), Some(0), "{out:?}");
}

#[test]
fn diff_reports_differences_and_count_mismatch() {
    let dir = tempfile::tempdir().unwrap();
    let a = dir.path().join("a.smi");
    let b = dir.path().join("b.smi");
    let c = dir.path().join("c.smi");
    std::fs::write(&a, "C[C@H](N)O x\nCCO y\n").unwrap();
    std::fs::write(&b, "CC(N)O x\nCCO y\n").unwrap();
    std::fs::write(&c, "CC(N)O x\n").unwrap();
    let (a, b, c) = (
        a.display().to_string(),
        b.display().to_string(),
        c.display().to_string(),
    );

    let out = chematic(&["diff", &a, &a], "");
    assert_eq!(out.status.code(), Some(0), "{out:?}");
    let out = chematic(&["diff", &a, &b], "");
    assert_eq!(out.status.code(), Some(1), "{out:?}");
    assert!(String::from_utf8_lossy(&out.stdout).contains("record 0"));
    let out = chematic(&["diff", &a, &c, "--json", "--all"], "");
    assert_eq!(out.status.code(), Some(1), "{out:?}");
    let doc: serde_json::Value = serde_json::from_slice(&out.stdout).unwrap();
    assert_eq!(doc["record_count_differs"], true);
}

#[test]
fn streamed_checkpoint_and_resume() {
    let dir = tempfile::tempdir().unwrap();
    let smi = dir.path().join("in.smi");
    let text: String = (0..300).map(|i| format!("CCO\te{i}\n")).collect();
    std::fs::write(&smi, text).unwrap();
    let smi = smi.display().to_string();
    let ck = dir.path().join("ck.json").display().to_string();
    let out = dir.path().join("out.sdf").display().to_string();
    let report = dir.path().join("r.jsonl").display().to_string();
    let rejected = dir.path().join("rej.smi").display().to_string();
    let base = [
        "convert",
        "--checked",
        "--input-format",
        "smi",
        "--output-format",
        "sdf",
        "-i",
        &smi,
        "-o",
        &out,
        "--report",
        &report,
        "--rejected",
        &rejected,
        "--checkpoint",
        &ck,
    ];
    let first = chematic(&base, "");
    assert_eq!(first.status.code(), Some(0), "{first:?}");
    let doc: serde_json::Value =
        serde_json::from_str(&std::fs::read_to_string(&ck).unwrap()).unwrap();
    assert_eq!(doc["next_index"], 300);
    let mut resume = base.to_vec();
    resume.push("--resume");
    let again = chematic(&resume, "");
    assert_eq!(again.status.code(), Some(0), "{again:?}");
    assert_eq!(
        std::fs::read_to_string(&out)
            .unwrap()
            .matches("$$$$")
            .count(),
        300
    );

    std::fs::write(&ck, r#"{"schema":"other"}"#).unwrap();
    let bad = chematic(&resume, "");
    assert_ne!(bad.status.code(), Some(0), "{bad:?}");
    std::fs::write(&ck, "{").unwrap();
    let bad = chematic(&resume, "");
    assert_ne!(bad.status.code(), Some(0), "{bad:?}");
}
