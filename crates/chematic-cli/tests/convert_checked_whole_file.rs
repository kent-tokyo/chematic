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
    // A rejected option can end the process before it reads its input.
    if let Err(error) = child.stdin.take().unwrap().write_all(stdin.as_bytes()) {
        assert_eq!(error.kind(), std::io::ErrorKind::BrokenPipe, "{error}");
    }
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
    std::fs::write(&smi, &text).unwrap();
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
    assert_eq!(doc["policy"], "strict");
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

    // Same byte count, different content: do not touch saved output.
    let before_input_change = std::fs::read(&out).unwrap();
    let modified = text.replacen("CCO", "CCN", 1);
    assert_eq!(modified.len(), text.len());
    std::fs::write(&smi, &modified).unwrap();
    let bad = chematic(&resume, "");
    assert_ne!(bad.status.code(), Some(0), "{bad:?}");
    assert!(String::from_utf8_lossy(&bad.stderr).contains("input digest"));
    assert_eq!(std::fs::read(&out).unwrap(), before_input_change);
    std::fs::write(&smi, &text).unwrap();

    // Conversion settings cannot change midway through one output.
    let before_settings_change = std::fs::read(&out).unwrap();
    let mut changed_settings = resume.clone();
    changed_settings.push("--all-frames");
    let bad = chematic(&changed_settings, "");
    assert_ne!(bad.status.code(), Some(0), "{bad:?}");
    assert!(String::from_utf8_lossy(&bad.stderr).contains("checkpoint conversion configuration"));
    assert_eq!(std::fs::read(&out).unwrap(), before_settings_change);
    let mut changed_format = resume.clone();
    changed_format[5] = "smi";
    let bad = chematic(&changed_format, "");
    assert_ne!(bad.status.code(), Some(0), "{bad:?}");
    assert!(String::from_utf8_lossy(&bad.stderr).contains("checkpoint conversion configuration"));
    assert_eq!(std::fs::read(&out).unwrap(), before_settings_change);

    // Changing or omitting an output path must not truncate the new file.
    let alternate = dir.path().join("alternate.sdf");
    std::fs::write(&alternate, b"do not touch").unwrap();
    let alternate_s = alternate.to_str().unwrap();
    let mut wrong_output = resume.clone();
    wrong_output[9] = alternate_s;
    let bad = chematic(&wrong_output, "");
    assert_ne!(bad.status.code(), Some(0), "{bad:?}");
    assert!(String::from_utf8_lossy(&bad.stderr).contains("checkpoint destination paths"));
    assert_eq!(std::fs::read(&alternate).unwrap(), b"do not touch");
    let mut missing_report = resume.clone();
    missing_report.drain(10..12);
    let bad = chematic(&missing_report, "");
    assert_ne!(bad.status.code(), Some(0), "{bad:?}");
    assert!(String::from_utf8_lossy(&bad.stderr).contains("checkpoint destination paths"));

    let checkpoint_before = std::fs::read(&ck).unwrap();
    // A changed policy must be rejected before output files are opened or truncated.
    let before = std::fs::read(&out).unwrap();
    let mut changed = resume.clone();
    changed.extend_from_slice(&["--policy", "allow_loss"]);
    let bad = chematic(&changed, "");
    assert_ne!(bad.status.code(), Some(0), "{bad:?}");
    assert!(String::from_utf8_lossy(&bad.stderr).contains("checkpoint policy differs"));
    assert_eq!(std::fs::read(&out).unwrap(), before);
    let mut legacy = doc.clone();
    legacy.as_object_mut().unwrap().remove("policy");
    std::fs::write(&ck, legacy.to_string()).unwrap();
    let bad = chematic(&resume, "");
    assert_ne!(bad.status.code(), Some(0), "{bad:?}");
    assert!(String::from_utf8_lossy(&bad.stderr).contains("checkpoint has no policy"));
    assert_eq!(std::fs::read(&out).unwrap(), before);
    std::fs::write(&ck, checkpoint_before).unwrap();

    // No output may be truncated when another saved output is incomplete.
    use std::io::Write as _;
    std::fs::OpenOptions::new()
        .append(true)
        .open(&out)
        .unwrap()
        .write_all(b"sentinel")
        .unwrap();
    let before = std::fs::read(&out).unwrap();
    let checkpoint_before = std::fs::read(&ck).unwrap();
    for (key, value) in [
        ("byte_offset", serde_json::Value::Null),
        ("next_index", 299.into()),
        ("line", (-1).into()),
    ] {
        let mut invalid = doc.clone();
        invalid[key] = value;
        std::fs::write(&ck, invalid.to_string()).unwrap();
        assert_ne!(chematic(&resume, "").status.code(), Some(0), "{key}");
        assert_eq!(std::fs::read(&out).unwrap(), before);
    }
    let mut invalid = doc.clone();
    invalid["totals"]["accepted"] = 0.into();
    std::fs::write(&ck, invalid.to_string()).unwrap();
    assert_ne!(chematic(&resume, "").status.code(), Some(0));
    assert_eq!(std::fs::read(&out).unwrap(), before);
    let mut invalid = doc.clone();
    invalid["outputs"]["output"] = serde_json::Value::Null;
    std::fs::write(&ck, invalid.to_string()).unwrap();
    assert_ne!(chematic(&resume, "").status.code(), Some(0));
    assert_eq!(std::fs::read(&out).unwrap(), before);
    std::fs::write(&ck, checkpoint_before).unwrap();

    let input_before = std::fs::read(&smi).unwrap();
    std::fs::write(&smi, "CCO only-one-record\n").unwrap();
    use sha2::Digest as _;
    let shortened = std::fs::read(&smi).unwrap();
    let mut matching_digest = doc.clone();
    matching_digest["input_sha256"] = sha2::Sha256::digest(&shortened)
        .iter()
        .map(|byte| format!("{byte:02x}"))
        .collect::<String>()
        .into();
    std::fs::write(&ck, matching_digest.to_string()).unwrap();
    let bad = chematic(&resume, "");
    assert_ne!(bad.status.code(), Some(0), "{bad:?}");
    assert!(String::from_utf8_lossy(&bad.stderr).contains("input ended before checkpoint offset"));
    assert_eq!(std::fs::read(&out).unwrap(), before);
    std::fs::write(&smi, input_before).unwrap();
    std::fs::write(&ck, doc.to_string()).unwrap();
    std::fs::write(&report, b"short").unwrap();
    let bad = chematic(&resume, "");
    assert_ne!(bad.status.code(), Some(0), "{bad:?}");
    assert!(String::from_utf8_lossy(&bad.stderr).contains("shorter than its checkpoint size"));
    assert_eq!(std::fs::read(&out).unwrap(), before);

    std::fs::write(&ck, r#"{"schema":"other"}"#).unwrap();
    let bad = chematic(&resume, "");
    assert_ne!(bad.status.code(), Some(0), "{bad:?}");
    std::fs::write(&ck, "{").unwrap();
    let bad = chematic(&resume, "");
    assert_ne!(bad.status.code(), Some(0), "{bad:?}");
}

#[test]
fn substructure_explain_from_the_command_line() {
    let out = chematic(
        &[
            "substructure",
            "c1ccccc1",
            "[C]",
            "--explain",
            "--max-relaxed-conditions",
            "2",
        ],
        "",
    );
    assert!(out.status.success(), "{out:?}");
    let doc: serde_json::Value = serde_json::from_slice(&out.stdout).unwrap();
    assert!(doc.get("explanation").is_some(), "{doc}");
}

#[test]
fn unreadable_sdf_records_are_rejected_and_the_run_continues() {
    let dir = tempfile::tempdir().unwrap();
    let good = "ethanol\n  test\n\n  3  2  0  0  0  0  0  0  0  0999 V2000\n    0.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n    1.5000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n    2.0000    1.0000    0.0000 O   0  0  0  0  0  0  0  0  0  0  0  0\n  1  2  1  0\n  2  3  1  0\nM  END\n> <ID>\n1\n\n$$$$\n";
    let broken = "broken\n  test\n\n  2  1  0  0  0  0  0  0  0  0999 V2000\n    0.0000    0.0000    0.0000 C   0  0\nM  END\n$$$$\n";
    let sdf = dir.path().join("in.sdf");
    std::fs::write(&sdf, [good, broken, good].concat()).unwrap();
    let sdf = sdf.display().to_string();
    let report = dir.path().join("r.jsonl").display().to_string();
    let out = chematic(
        &[
            "convert",
            "--checked",
            "--input-format",
            "sdf",
            "--output-format",
            "smi",
            "-i",
            &sdf,
            "-o",
            &dir.path().join("out.smi").display().to_string(),
            "--report",
            &report,
            "--on-error",
            "continue",
            "--policy",
            "report_only",
        ],
        "",
    );
    let lines: Vec<serde_json::Value> = std::fs::read_to_string(&report)
        .unwrap()
        .lines()
        .map(|l| serde_json::from_str(l).unwrap())
        .collect();
    assert_eq!(lines.len(), 3, "{out:?}");
    assert!(
        lines[1]["error"].as_str().unwrap_or("").contains("read"),
        "{lines:?}"
    );
}

#[test]
fn truncated_gzip_input_is_an_io_error() {
    let dir = tempfile::tempdir().unwrap();
    let gz = dir.path().join("cut.smi.gz");
    let mut enc = flate2::write::GzEncoder::new(Vec::new(), flate2::Compression::default());
    let text: String = (0..2000).map(|i| format!("CCO\te{i}\n")).collect();
    enc.write_all(text.as_bytes()).unwrap();
    let bytes = enc.finish().unwrap();
    std::fs::write(&gz, &bytes[..bytes.len() / 2]).unwrap();
    let out = chematic(
        &[
            "convert",
            "--checked",
            "--input-format",
            "smi",
            "--output-format",
            "sdf",
            "-i",
            &gz.display().to_string(),
            "-o",
            &dir.path().join("out.sdf").display().to_string(),
        ],
        "",
    );
    assert_eq!(out.status.code(), Some(3), "{out:?}");
}

#[test]
fn diff_of_records_without_a_graph() {
    let dir = tempfile::tempdir().unwrap();
    let xyz = dir.path().join("w.xyz");
    std::fs::write(&xyz, "3\nwater\nO 0 0 0\nH 0.96 0 0\nH -0.24 0.93 0\n").unwrap();
    let xyz = xyz.display().to_string();
    let out = chematic(&["diff", &xyz, &xyz], "");
    assert_eq!(out.status.code(), Some(1), "{out:?}");
    assert!(String::from_utf8_lossy(&out.stdout).contains("no molecular graph"));
}

#[cfg(target_os = "linux")]
#[test]
fn checkpoint_resume_accepts_non_utf8_destination() {
    use std::ffi::OsString;
    use std::os::unix::ffi::OsStringExt;
    let dir = tempfile::tempdir().unwrap();
    let input = dir.path().join("input.smi");
    let output = dir
        .path()
        .join(OsString::from_vec(b"out-\xff.sdf".to_vec()));
    let checkpoint = dir.path().join("checkpoint.json");
    std::fs::write(&input, "CCO ethanol\n").unwrap();
    let run = |resume: bool| {
        let mut cmd = Command::new(env!("CARGO_BIN_EXE_chematic"));
        cmd.args([
            "convert",
            "--checked",
            "--input-format",
            "smi",
            "--output-format",
            "sdf",
            "-i",
        ])
        .arg(&input)
        .arg("-o")
        .arg(&output)
        .arg("--checkpoint")
        .arg(&checkpoint);
        if resume {
            cmd.arg("--resume");
        }
        cmd.output().unwrap()
    };
    let first = run(false);
    assert!(first.status.success(), "{first:?}");
    let before = std::fs::read(&output).unwrap();
    let second = run(true);
    assert!(second.status.success(), "{second:?}");
    assert_eq!(std::fs::read(&output).unwrap(), before);
}
