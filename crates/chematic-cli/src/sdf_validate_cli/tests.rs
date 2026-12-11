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
