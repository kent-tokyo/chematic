use super::*;
use clap::Parser;

#[derive(Parser)]
struct Wrapper {
    #[command(flatten)]
    args: ValidateArgs,
}

const GOOD: &str = "ethanol\n  test\n\n  3  2  0  0  0  0  0  0  0  0999 V2000\n    0.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n    1.5000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n    2.0000    1.0000    0.0000 O   0  0  0  0  0  0  0  0  0  0  0  0\n  1  2  1  0\n  2  3  1  0\nM  END\n$$$$\n";
const BAD_VALENCE: &str = "pentavalent
  test

  6  5  0  0  0  0  0  0  0  0999 V2000
    0.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    1.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
   -1.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    0.0000    1.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    0.0000   -1.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    0.5000    0.5000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
  1  2  1  0
  1  3  1  0
  1  4  1  0
  1  5  1  0
  1  6  1  0
M  END
$$$$
";
const BROKEN: &str = "broken\n  test\n\n  2  1  0  0  0  0  0  0  0  0999 V2000\n    0.0000    0.0000    0.0000 C   0  0\nM  END\n$$$$\n";

fn args(dir: &Path, input: &Path, extra: &[&str]) -> ValidateArgs {
    let mut argv = vec!["validate".to_string(), input.display().to_string()];
    for (flag, name) in [
        ("--accepted", "ok.sdf"),
        ("--rejected", "bad.sdf"),
        ("--records", "records.jsonl"),
        ("--report", "report.json"),
    ] {
        if extra.contains(&flag) {
            continue;
        }
        argv.push(flag.to_string());
        argv.push(dir.join(name).display().to_string());
    }
    argv.extend(extra.iter().map(|s| s.to_string()));
    Wrapper::parse_from(argv).args
}

fn input(dir: &Path, records: &[&str]) -> PathBuf {
    let path = dir.join("in.sdf");
    std::fs::write(&path, records.concat()).unwrap();
    path
}

#[test]
fn splits_accepted_and_rejected_and_keeps_going() {
    let dir = tempfile::tempdir().unwrap();
    let path = input(dir.path(), &[GOOD, BROKEN, GOOD, BAD_VALENCE, GOOD]);
    let (_, summary) = run(&args(dir.path(), &path, &[])).unwrap();
    assert_eq!(summary.records, 5);
    assert_eq!(summary.accepted + summary.accepted_with_warnings, 3);
    assert_eq!(summary.rejected, 2);
    let ok = std::fs::read_to_string(dir.path().join("ok.sdf")).unwrap();
    let bad = std::fs::read_to_string(dir.path().join("bad.sdf")).unwrap();
    assert_eq!(ok, GOOD.repeat(3));
    assert_eq!(bad, [BROKEN, BAD_VALENCE].concat());
    let lines: Vec<serde_json::Value> = std::fs::read_to_string(dir.path().join("records.jsonl"))
        .unwrap()
        .lines()
        .map(|l| serde_json::from_str(l).unwrap())
        .collect();
    assert_eq!(lines.len(), 2);
    assert_eq!(lines[0]["index"], 1);
    assert_eq!(lines[1]["index"], 3);
    let report: serde_json::Value =
        serde_json::from_str(&std::fs::read_to_string(dir.path().join("report.json")).unwrap())
            .unwrap();
    assert_eq!(report["summary"]["rejected"], 2);
}

#[test]
fn resume_continues_without_duplicates() {
    let dir = tempfile::tempdir().unwrap();
    let records: Vec<&str> = (0..7).map(|i| if i == 4 { BROKEN } else { GOOD }).collect();
    let path = input(dir.path(), &records);
    let checkpoint = dir.path().join("ck.json").display().to_string();
    let full = run(&args(
        dir.path(),
        &path,
        &["--checkpoint", &checkpoint, "--checkpoint-every", "3"],
    ))
    .unwrap()
    .1;
    let expected_ok = std::fs::read_to_string(dir.path().join("ok.sdf")).unwrap();

    // Simulate an interrupted run: rewind the checkpoint to record 3 and
    // leave extra bytes in the outputs that resume must cut off.
    let mut ck: serde_json::Value =
        serde_json::from_str(&std::fs::read_to_string(&checkpoint).unwrap()).unwrap();
    let first = dir.path().join("first");
    std::fs::create_dir(&first).unwrap();
    let partial_input = input(&first, &records[..3]);
    let first_ck = first.join("ck.json").display().to_string();
    run(&args(&first, &partial_input, &["--checkpoint", &first_ck])).unwrap();
    let partial: serde_json::Value =
        serde_json::from_str(&std::fs::read_to_string(&first_ck).unwrap()).unwrap();
    for key in ["next_index", "byte_offset", "line", "summary", "outputs"] {
        ck[key] = partial[key].clone();
    }
    std::fs::write(&checkpoint, ck.to_string()).unwrap();
    let mut ok = std::fs::OpenOptions::new()
        .append(true)
        .open(dir.path().join("ok.sdf"))
        .unwrap();
    ok.write_all(b"garbage").unwrap();

    let resumed = run(&args(
        dir.path(),
        &path,
        &["--checkpoint", &checkpoint, "--resume"],
    ))
    .unwrap()
    .1;
    assert_eq!(resumed.records, full.records);
    assert_eq!(resumed.rejected, 1);
    assert_eq!(
        std::fs::read_to_string(dir.path().join("ok.sdf")).unwrap(),
        expected_ok
    );
}

#[test]
fn usage_errors_are_reported_before_reading() {
    let dir = tempfile::tempdir().unwrap();
    let path = input(dir.path(), &[GOOD]);
    assert!(usage_error(&args(dir.path(), &path, &["--resume"])).is_some());
    assert!(usage_error(&args(dir.path(), &path, &["--compression", "zip"])).is_some());
    assert!(usage_error(&args(dir.path(), &path, &[])).is_none());
}

#[test]
fn csv_records_and_json_summary() {
    let dir = tempfile::tempdir().unwrap();
    let path = input(dir.path(), &[GOOD, BROKEN]);
    let csv_path = dir.path().join("r.csv").display().to_string();
    let (text, _) = run(&args(
        dir.path(),
        &path,
        &["--records", &csv_path, "--all-records", "--json"],
    ))
    .unwrap();
    let json: serde_json::Value = serde_json::from_str(&text).unwrap();
    assert_eq!(json["summary"]["records"], 2);
    let csv_text = std::fs::read_to_string(&csv_path).unwrap();
    assert_eq!(csv_text.lines().count(), 3, "{csv_text}");
}

#[test]
fn gzip_and_plain_inputs_and_progress() {
    let dir = tempfile::tempdir().unwrap();
    let gz = dir.path().join("in.sdf.gz");
    let mut enc = flate2::write::GzEncoder::new(Vec::new(), flate2::Compression::default());
    enc.write_all([GOOD, BROKEN, GOOD].concat().as_bytes())
        .unwrap();
    std::fs::write(&gz, enc.finish().unwrap()).unwrap();
    let checkpoint = dir.path().join("ck.json").display().to_string();
    for compression in ["auto", "gzip"] {
        let (_, summary) = run(&args(
            dir.path(),
            &gz,
            &[
                "--compression",
                compression,
                "--progress",
                "--checkpoint",
                &checkpoint,
                "--checkpoint-every",
                "1",
            ],
        ))
        .unwrap();
        assert_eq!((summary.records, summary.rejected), (3, 1), "{compression}");
    }
    // Resume a gzip input from its last checkpoint: nothing left to read.
    let (_, resumed) = run(&args(
        dir.path(),
        &gz,
        &["--checkpoint", &checkpoint, "--resume"],
    ))
    .unwrap();
    assert_eq!(resumed.records, 3);
    let plain = input(dir.path(), &[GOOD]);
    let (_, summary) = run(&args(dir.path(), &plain, &["--compression", "plain"])).unwrap();
    assert_eq!(summary.accepted, 1);
}

#[test]
fn text_summary_lists_rejections_and_warnings() {
    let dir = tempfile::tempdir().unwrap();
    let unterminated = GOOD.trim_end_matches("$$$$\n");
    let path = input(dir.path(), &[BROKEN, BAD_VALENCE, unterminated]);
    let (text, summary) = run(&args(dir.path(), &path, &["--no-chemistry"])).unwrap();
    assert_eq!(summary.rejected, 1);
    assert_eq!(summary.warnings_by_code["missing_terminator"], 1);
    assert!(text.contains("Warnings"), "{text}");
    assert!(text.contains("missing_terminator"), "{text}");
    assert!(text.contains("malformed_record"), "{text}");
}

#[test]
fn csv_records_resume_without_a_second_header() {
    let dir = tempfile::tempdir().unwrap();
    let path = input(dir.path(), &[GOOD, BROKEN]);
    let csv_path = dir.path().join("r.csv").display().to_string();
    let checkpoint = dir.path().join("ck.json").display().to_string();
    let extra = [
        "--records",
        csv_path.as_str(),
        "--checkpoint",
        checkpoint.as_str(),
    ];
    run(&args(dir.path(), &path, &extra)).unwrap();
    let before = std::fs::read_to_string(&csv_path).unwrap();
    let mut resume = extra.to_vec();
    resume.push("--resume");
    run(&args(dir.path(), &path, &resume)).unwrap();
    assert_eq!(std::fs::read_to_string(&csv_path).unwrap(), before);
    assert_eq!(before.lines().count(), 2, "{before}");
}

#[test]
fn bad_inputs_checkpoints_and_outputs_are_errors() {
    let dir = tempfile::tempdir().unwrap();
    let path = input(dir.path(), &[GOOD]);
    let missing = dir.path().join("missing.sdf");
    assert!(run(&args(dir.path(), &missing, &[])).is_err());
    assert!(open_input(&path, "zip", 0).is_err());
    assert!(usage_error(&args(dir.path(), &path, &["--max-record-bytes", "0"])).is_some());
    assert!(run_command(&args(dir.path(), &path, &["--resume"])).is_err());

    let not_ck = dir.path().join("not.json");
    std::fs::write(&not_ck, r#"{"schema":"other"}"#).unwrap();
    let not_ck = not_ck.display().to_string();
    let error = run(&args(
        dir.path(),
        &path,
        &["--checkpoint", &not_ck, "--resume"],
    ))
    .unwrap_err();
    assert!(error.contains("not a validate checkpoint"), "{error}");
    std::fs::write(dir.path().join("not.json"), "{").unwrap();
    assert!(
        run(&args(
            dir.path(),
            &path,
            &["--checkpoint", &not_ck, "--resume"]
        ))
        .is_err()
    );
    let absent = dir.path().join("absent.json").display().to_string();
    assert!(
        run(&args(
            dir.path(),
            &path,
            &["--checkpoint", &absent, "--resume"]
        ))
        .is_err()
    );

    // Resuming needs the earlier outputs to exist.
    let checkpoint = dir.path().join("ck.json").display().to_string();
    run(&args(dir.path(), &path, &["--checkpoint", &checkpoint])).unwrap();
    std::fs::remove_file(dir.path().join("ok.sdf")).unwrap();
    assert!(
        run(&args(
            dir.path(),
            &path,
            &["--checkpoint", &checkpoint, "--resume"]
        ))
        .is_err()
    );

    // An output inside a missing directory cannot be created.
    let nowhere = dir.path().join("no/such/dir/ok.sdf").display().to_string();
    assert!(run(&args(dir.path(), &path, &["--accepted", &nowhere])).is_err());
}

#[test]
fn thousands_separators() {
    assert_eq!(thousands(0), "0");
    assert_eq!(thousands(999), "999");
    assert_eq!(thousands(1_000), "1,000");
    assert_eq!(thousands(1_234_567), "1,234,567");
}

#[test]
fn rejected_and_records_outputs_in_missing_directories_are_errors() {
    let dir = tempfile::tempdir().unwrap();
    let path = input(dir.path(), &[GOOD]);
    let nowhere = dir.path().join("no/such/dir");
    for flag in ["--rejected", "--records"] {
        let target = nowhere.join("out.txt").display().to_string();
        assert!(
            run(&args(dir.path(), &path, &[flag, &target])).is_err(),
            "{flag}"
        );
    }
}

#[test]
fn truncated_gzip_is_a_read_error() {
    let dir = tempfile::tempdir().unwrap();
    let gz = dir.path().join("cut.sdf.gz");
    let mut enc = flate2::write::GzEncoder::new(Vec::new(), flate2::Compression::default());
    enc.write_all(GOOD.repeat(200).as_bytes()).unwrap();
    let bytes = enc.finish().unwrap();
    std::fs::write(&gz, &bytes[..bytes.len() / 2]).unwrap();
    let error = run(&args(dir.path(), &gz, &[])).unwrap_err();
    assert!(error.contains("read error after record"), "{error}");
}

#[test]
fn resume_refuses_what_it_cannot_continue_and_leaves_outputs_alone() {
    let dir = tempfile::tempdir().unwrap();
    let path = input(dir.path(), &[GOOD, BROKEN, GOOD]);
    let checkpoint = dir.path().join("ck.json").display().to_string();
    let extra = ["--checkpoint", checkpoint.as_str()];
    run(&args(dir.path(), &path, &extra)).unwrap();
    let saved = std::fs::read_to_string(&checkpoint).unwrap();
    let ok = dir.path().join("ok.sdf");
    let written = std::fs::read(&ok).unwrap();
    let resume = |more: &[&str]| {
        let mut all = extra.to_vec();
        all.push("--resume");
        all.extend_from_slice(more);
        run(&args(dir.path(), &path, &all)).map(|_| ())
    };
    resume(&[]).unwrap();

    // Other options.
    let error = resume(&["--no-chemistry"]).unwrap_err();
    assert!(error.contains("options differ"), "{error}");

    // Another destination: the file there must not be cut.
    let other = dir.path().join("keep.txt");
    std::fs::write(&other, "x".repeat(10_000)).unwrap();
    let error = resume(&["--accepted", &other.display().to_string()]).unwrap_err();
    assert!(error.contains("output paths differ"), "{error}");
    assert_eq!(std::fs::read(&other).unwrap().len(), 10_000);

    // An output that lost bytes would be padded with zeros.
    std::fs::write(&ok, &written[..written.len() / 2]).unwrap();
    let error = resume(&[]).unwrap_err();
    assert!(
        error.contains("shorter than its checkpoint size"),
        "{error}"
    );
    assert_eq!(std::fs::read(&ok).unwrap(), written[..written.len() / 2]);
    std::fs::write(&ok, &written).unwrap();

    // A checkpoint without the identity of its run.
    std::fs::write(&checkpoint, saved.replace("checkpoint/2", "checkpoint/1")).unwrap();
    let error = resume(&[]).unwrap_err();
    assert!(error.contains("start a new run"), "{error}");
    std::fs::write(&checkpoint, &saved).unwrap();

    // Another input.
    std::fs::write(&path, [GOOD, GOOD, GOOD].concat()).unwrap();
    let error = resume(&[]).unwrap_err();
    assert!(error.contains("input changed"), "{error}");
    assert_eq!(std::fs::read(&ok).unwrap(), written);
}
