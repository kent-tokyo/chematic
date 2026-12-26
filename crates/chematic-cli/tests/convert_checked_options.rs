//! `chematic convert --checked`: input-format detection, size limits,
//! option errors and stopping at the first rejected record.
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

fn stderr(out: &std::process::Output) -> String {
    String::from_utf8_lossy(&out.stderr).into_owned()
}

#[test]
fn input_format_errors_and_detection() {
    let dir = tempfile::tempdir().unwrap();
    let smi = dir.path().join("in.smi");
    std::fs::write(&smi, "CCO\tethanol\n").unwrap();
    let smi = smi.display().to_string();
    let out = dir.path().join("out.sdf").display().to_string();

    let run = |input_format: &str, input: &str, extra: &[&str]| {
        let mut args = vec![
            "convert",
            "--checked",
            "--input-format",
            input_format,
            "--output-format",
            "sdf",
            "-i",
            input,
            "-o",
            &out,
        ];
        args.extend_from_slice(extra);
        chematic(&args, "")
    };

    let r = run("no-such-format", &smi, &[]);
    assert_ne!(r.status.code(), Some(0), "{r:?}");
    assert!(stderr(&r).contains("unknown format"), "{r:?}");

    let odd = dir.path().join("mystery.data");
    std::fs::write(&odd, "\u{1}\u{2}\u{3} nothing recognisable\n").unwrap();
    let r = run("auto", &odd.display().to_string(), &[]);
    assert_ne!(r.status.code(), Some(0), "{r:?}");
    assert!(stderr(&r).contains("could not detect"), "{r:?}");

    // A ChemDraw CDX header is recognised from its magic bytes.
    let cdx = dir.path().join("broken.bin");
    std::fs::write(&cdx, b"VjCD0100\x04\x03\x02\x01\x00\x00\x00\x00").unwrap();
    let r = run("auto", &cdx.display().to_string(), &[]);
    assert_ne!(r.status.code(), Some(0), "{r:?}");

    // Whole-file input larger than the limit is an input error.
    let cml = dir.path().join("in.cml");
    let made = chematic(
        &[
            "convert",
            "--checked",
            "--input-format",
            "smi",
            "--output-format",
            "cml",
            "-i",
            &smi,
            "-o",
            &cml.display().to_string(),
        ],
        "",
    );
    assert_eq!(made.status.code(), Some(0), "{made:?}");
    let r = run(
        "cml",
        &cml.display().to_string(),
        &["--max-input-bytes", "10"],
    );
    assert_eq!(r.status.code(), Some(3), "{r:?}");
    assert!(stderr(&r).contains("larger than"), "{r:?}");

    // --all-frames is accepted by the checked converter.
    let r = run("cml", &cml.display().to_string(), &["--all-frames"]);
    assert_eq!(r.status.code(), Some(0), "{r:?}");
}

#[test]
fn option_errors() {
    let dir = tempfile::tempdir().unwrap();
    let smi = dir.path().join("in.smi");
    std::fs::write(&smi, "CCO\tethanol\n").unwrap();
    let smi = smi.display().to_string();
    let ck = dir.path().join("ck.json").display().to_string();
    let base = [
        "convert",
        "--checked",
        "--input-format",
        "smi",
        "--output-format",
        "sdf",
    ];

    let mut args = base.to_vec();
    args.extend_from_slice(&["-i", &smi, "--checkpoint", &ck]);
    let r = chematic(&args, "");
    assert_ne!(r.status.code(), Some(0), "{r:?}");
    assert!(stderr(&r).contains("--checkpoint needs --output"), "{r:?}");

    let mut args = base.to_vec();
    args.extend_from_slice(&["-i", &smi, "--jobs", "0"]);
    let r = chematic(&args, "");
    assert_ne!(r.status.code(), Some(0), "{r:?}");
    assert!(stderr(&r).contains("--jobs"), "{r:?}");

    let out = dir.path().join("o.sdf").display().to_string();
    let mut args = base.to_vec();
    args.extend_from_slice(&["--checkpoint", &ck, "-o", &out]);
    let r = chematic(&args, "CCO\tethanol\n");
    assert_ne!(r.status.code(), Some(0), "{r:?}");
    assert!(stderr(&r).contains("--checkpoint needs --input"), "{r:?}");
}

#[test]
fn the_first_rejected_record_stops_the_run() {
    let dir = tempfile::tempdir().unwrap();
    let smi = dir.path().join("in.smi");
    std::fs::write(&smi, "C[C@H](N)O\tchiral\nCCO\tethanol\n").unwrap();
    let smi = smi.display().to_string();
    let report = dir.path().join("r.jsonl").display().to_string();

    // Streamed SMILES input: plain MOL2 drops the stereocentre.
    let mol2 = dir.path().join("o.mol2").display().to_string();
    let r = chematic(
        &[
            "convert",
            "--checked",
            "--input-format",
            "smi",
            "--output-format",
            "mol2",
            "--on-error",
            "stop",
            "--report",
            &report,
            "-i",
            &smi,
            "-o",
            &mol2,
        ],
        "",
    );
    assert_eq!(r.status.code(), Some(1), "{r:?}");
    let lines = std::fs::read_to_string(&report).unwrap();
    assert_eq!(lines.lines().count(), 1, "{lines}");

    // Whole-file CML input stops the same way.
    let cml = dir.path().join("in.cml").display().to_string();
    let made = chematic(
        &[
            "convert",
            "--checked",
            "--input-format",
            "smi",
            "--output-format",
            "cml",
            "-i",
            &smi,
            "-o",
            &cml,
        ],
        "",
    );
    assert_eq!(made.status.code(), Some(0), "{made:?}");
    let r = chematic(
        &[
            "convert",
            "--checked",
            "--input-format",
            "cml",
            "--output-format",
            "mol2",
            "--report",
            &report,
            "-i",
            &cml,
            "-o",
            &mol2,
        ],
        "",
    );
    assert_eq!(r.status.code(), Some(1), "{r:?}");
    let lines = std::fs::read_to_string(&report).unwrap();
    assert_eq!(lines.lines().count(), 1, "{lines}");
}

#[test]
fn text_diff_reports_different_record_counts() {
    let dir = tempfile::tempdir().unwrap();
    let a = dir.path().join("a.smi");
    let c = dir.path().join("c.smi");
    std::fs::write(&a, "CCO x\nCCN y\n").unwrap();
    std::fs::write(&c, "CCO x\n").unwrap();
    let r = chematic(
        &["diff", &a.display().to_string(), &c.display().to_string()],
        "",
    );
    assert_eq!(r.status.code(), Some(1), "{r:?}");
    let text = String::from_utf8_lossy(&r.stdout);
    assert!(text.contains("record counts 2 and 1"), "{text}");
}

#[test]
fn checked_conversion_rejects_colliding_paths_without_writing() {
    let dir = tempfile::tempdir().unwrap();
    let input = dir.path().join("input.smi");
    std::fs::write(&input, "CCO ethanol\n").unwrap();
    let input_s = input.to_str().unwrap();
    let output = dir.path().join("out.sdf");
    let output_s = output.to_str().unwrap();
    let base = [
        "convert",
        "--checked",
        "--input-format",
        "smi",
        "--output-format",
        "sdf",
        "-i",
        input_s,
    ];
    let run = |destination: &str, extra: &[&str]| {
        let mut args = base.to_vec();
        args.extend_from_slice(&["-o", destination]);
        args.extend_from_slice(extra);
        chematic(&args, "")
    };
    let same = run(input_s, &[]);
    assert_ne!(same.status.code(), Some(0));
    assert!(stderr(&same).contains("same file"));
    assert_eq!(std::fs::read_to_string(&input).unwrap(), "CCO ethanol\n");
    let report = run(output_s, &["--report", output_s]);
    assert_ne!(report.status.code(), Some(0));
    assert!(!output.exists());
    let checkpoint = run(output_s, &["--checkpoint", output_s]);
    assert_ne!(checkpoint.status.code(), Some(0));
    assert!(!output.exists());
    let checkpoint_name = dir.path().join("out.json");
    let temp_output = dir.path().join("out.tmp");
    assert_ne!(
        run(
            temp_output.to_str().unwrap(),
            &["--checkpoint", checkpoint_name.to_str().unwrap()]
        )
        .status
        .code(),
        Some(0)
    );
    assert!(!temp_output.exists());
    #[cfg(unix)]
    {
        let hard = dir.path().join("hardlink.smi");
        std::fs::hard_link(&input, &hard).unwrap();
        let alias = run(hard.to_str().unwrap(), &[]);
        assert_ne!(alias.status.code(), Some(0));
        assert_eq!(std::fs::read_to_string(&input).unwrap(), "CCO ethanol\n");
        let link = dir.path().join("symlink.smi");
        std::os::unix::fs::symlink(&input, &link).unwrap();
        assert_ne!(run(link.to_str().unwrap(), &[]).status.code(), Some(0));
        assert_eq!(std::fs::read_to_string(&input).unwrap(), "CCO ethanol\n");
    }
}

#[test]
fn required_sdf_properties_reject_data_loss() {
    let sdf = "methane\n  chematic          2D\n\n  1  0  0  0  0  0  0  0  0  0999 V2000\n    0.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\nM  END\n> <ID>\n123\n\n$$$$\n";
    let args = [
        "convert",
        "--checked",
        "--input-format",
        "sdf",
        "--output-format",
        "smi",
        "--policy",
    ];
    let mut legacy = args.to_vec();
    legacy.push("strict");
    assert_eq!(chematic(&legacy, sdf).status.code(), Some(0));
    let mut required = args.to_vec();
    required.push("strict+properties");
    let out = chematic(&required, sdf);
    assert_eq!(out.status.code(), Some(1), "{out:?}");
    assert!(out.stdout.is_empty());
}

#[test]
fn required_cell_rejects_vasp_to_xyz_loss() {
    let vasp = "carbon\n1.0\n10 0 0\n0 10 0\n0 0 10\nC\n1\nDirect\n0 0 0\n";
    let args = [
        "convert",
        "--checked",
        "--input-format",
        "vasp",
        "--output-format",
        "xyz",
        "--policy",
    ];
    let mut report = args.to_vec();
    report.push("report_only");
    let legacy = chematic(&report, vasp);
    assert_eq!(legacy.status.code(), Some(0), "{legacy:?}");
    let mut required = args.to_vec();
    required.push("report_only+cell");
    let rejected = chematic(&required, vasp);
    assert_eq!(rejected.status.code(), Some(1), "{rejected:?}");
    assert!(rejected.stdout.is_empty());
}

#[test]
fn an_indented_delimiter_in_a_data_value_does_not_split_a_record() {
    let dir = tempfile::tempdir().unwrap();
    let input = dir.path().join("in.sdf");
    std::fs::write(
        &input,
        "one\n\n\n  1  0  0  0  0  0  0  0  0  0999 V2000\n    0.0000    0.0000    0.0000 C   0  0\nM  END\n> <note>\nprice\n $$$$\n\n$$$$\r\n",
    )
    .unwrap();
    let report = dir.path().join("report.jsonl");
    let output = std::process::Command::new(env!("CARGO_BIN_EXE_chematic"))
        .args(["convert", "--checked", "--policy", "report_only"])
        .args([
            "--input-format",
            "sdf",
            "--output-format",
            "smiles",
            "--report",
        ])
        .arg(&report)
        .arg("-i")
        .arg(&input)
        .output()
        .unwrap();
    assert!(
        output.status.success(),
        "{}",
        String::from_utf8_lossy(&output.stderr)
    );
    assert_eq!(std::fs::read_to_string(&report).unwrap().lines().count(), 1);
}
