use std::{
    io::Write,
    process::{Command, Stdio},
};

#[test]
fn regulatory_single_and_invalid_queries() {
    let bin = env!("CARGO_BIN_EXE_chematic");
    let r = Command::new(bin)
        .args(["regulatory", "--cas", "71-43-2", "--as-of", "2026-12-27"])
        .output()
        .unwrap();
    assert!(r.status.success(), "{}", String::from_utf8_lossy(&r.stderr));
    let r: serde_json::Value = serde_json::from_slice(&r.stdout).unwrap();
    assert_eq!(r["status"], "needs_review");
    assert_eq!(
        r["matches"][0]["designations"][0]["management_number"],
        "400"
    );
    for args in [
        vec!["--cas", "71-43-3", "--as-of", "2026-12-27"],
        vec!["--cas", "71-43-2"],
        vec![
            "--cas",
            "71-43-2",
            "--name",
            "ベンゼン",
            "--as-of",
            "2026-12-27",
        ],
    ] {
        assert!(
            !Command::new(bin)
                .arg("regulatory")
                .args(args)
                .output()
                .unwrap()
                .status
                .success()
        );
    }
}

#[test]
fn regulatory_jsonl_keeps_errors_and_physical_line_numbers() {
    let mut child = Command::new(env!("CARGO_BIN_EXE_chematic"))
        .args(["regulatory", "--input", "-", "--as-of", "2026-12-27"])
        .stdin(Stdio::piped())
        .stdout(Stdio::piped())
        .stderr(Stdio::piped())
        .spawn()
        .unwrap();
    child
        .stdin
        .take()
        .unwrap()
        .write_all(b"{\"cas\":\"71-43-2\"}\n\n{\"cas\":\"bad\"}\n{\"cas\":\"7732-18-5\"}\n")
        .unwrap();
    let out = child.wait_with_output().unwrap();
    assert!(
        out.status.success(),
        "{}",
        String::from_utf8_lossy(&out.stderr)
    );
    let lines: Vec<serde_json::Value> = String::from_utf8(out.stdout)
        .unwrap()
        .lines()
        .map(|s| serde_json::from_str(s).unwrap())
        .collect();
    assert_eq!(lines.len(), 4);
    assert_eq!(lines[0]["result"]["status"], "needs_review");
    assert_eq!(lines[1]["line"], 2);
    assert!(lines[1]["error"].is_string());
    assert!(lines[2]["error"].is_string());
    assert_eq!(lines[3]["result"]["status"], "insufficient_information");
}

#[test]
fn regulatory_law_selects_source_and_date_without_overriding_jurisdiction() {
    let bin = env!("CARGO_BIN_EXE_chematic");
    let r = Command::new(bin)
        .args([
            "regulatory",
            "--law",
            "jp_ishl",
            "--cas",
            "108-10-1",
            "--as-of",
            "2027-04-01",
        ])
        .output()
        .unwrap();
    assert!(r.status.success(), "{}", String::from_utf8_lossy(&r.stderr));
    let r: serde_json::Value = serde_json::from_slice(&r.stdout).unwrap();
    assert_eq!(
        r["matches"][0]["entry"]["codes"]["label_threshold_percent_raw"],
        "0.1"
    );
    assert!(
        !Command::new(bin)
            .args([
                "regulatory",
                "--law",
                "jp_ishl",
                "--jurisdiction",
                "EU",
                "--cas",
                "71-43-2",
                "--as-of",
                "2026-12-27"
            ])
            .output()
            .unwrap()
            .status
            .success()
    );
}
