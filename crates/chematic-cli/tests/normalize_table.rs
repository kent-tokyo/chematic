use std::process::Command;

#[test]
fn preserves_quoted_fields_and_records_errors() {
    let dir = tempfile::tempdir().unwrap();
    let input = dir.path().join("input.csv");
    let output = dir.path().join("output.csv");
    std::fs::write(
        &input,
        "name,smiles\n\"one, two\",CCO\n\"line\ntext\",invalid\n",
    )
    .unwrap();
    let result = Command::new(env!("CARGO_BIN_EXE_chematic"))
        .args([
            "normalize",
            input.to_str().unwrap(),
            "--output",
            output.to_str().unwrap(),
            "--fields",
            "canonical_smiles",
        ])
        .output()
        .unwrap();
    assert!(
        result.status.success(),
        "{}",
        String::from_utf8_lossy(&result.stderr)
    );
    let mut reader = csv::Reader::from_path(output).unwrap();
    assert_eq!(
        reader.headers().unwrap().iter().collect::<Vec<_>>(),
        [
            "name",
            "smiles",
            "canonical_smiles",
            "status",
            "diagnostics"
        ]
    );
    let rows: Vec<_> = reader.records().map(Result::unwrap).collect();
    assert_eq!(rows.len(), 2);
    assert_eq!(&rows[0][0], "one, two");
    assert_eq!(&rows[0][3], "ok");
    assert_eq!(&rows[1][0], "line\ntext");
    assert_eq!(&rows[1][3], "error");
    assert!(!rows[1][4].is_empty());
}

#[test]
fn malformed_input_does_not_replace_existing_output() {
    let dir = tempfile::tempdir().unwrap();
    let input = dir.path().join("bad.csv");
    let output = dir.path().join("output.csv");
    std::fs::write(&input, "smiles,id\nCC,1\nCCC\n").unwrap();
    std::fs::write(&output, "keep me").unwrap();
    let result = Command::new(env!("CARGO_BIN_EXE_chematic"))
        .args([
            "normalize",
            input.to_str().unwrap(),
            "--output",
            output.to_str().unwrap(),
        ])
        .output()
        .unwrap();
    assert!(!result.status.success());
    assert_eq!(std::fs::read_to_string(output).unwrap(), "keep me");
}

#[test]
fn smiles_lines_are_preserved_in_tsv() {
    let dir = tempfile::tempdir().unwrap();
    let input = dir.path().join("input.smi");
    let output = dir.path().join("output.tsv");
    std::fs::write(&input, "CCO ethanol sample\n\ninvalid bad\n").unwrap();
    let result = Command::new(env!("CARGO_BIN_EXE_chematic"))
        .args([
            "normalize",
            input.to_str().unwrap(),
            "--output",
            output.to_str().unwrap(),
            "--format",
            "smi",
            "--fields",
            "canonical_smiles",
        ])
        .output()
        .unwrap();
    assert!(
        result.status.success(),
        "{}",
        String::from_utf8_lossy(&result.stderr)
    );
    let mut reader = csv::ReaderBuilder::new()
        .delimiter(b'\t')
        .from_path(output)
        .unwrap();
    let rows: Vec<_> = reader.records().map(Result::unwrap).collect();
    assert_eq!(rows.len(), 3);
    assert_eq!(&rows[0][1], "CCO ethanol sample");
    assert_eq!(&rows[1][3], "error");
    assert_eq!(&rows[2][3], "error");
}

#[test]
fn tsv_handles_empty_fields_and_rejects_same_file() {
    let dir = tempfile::tempdir().unwrap();
    let input = dir.path().join("input.tsv");
    let output = dir.path().join("output.tsv");
    let original = "id\tsmiles\tnote\n1\tCCO\t\n2\t\ttext\n";
    std::fs::write(&input, original).unwrap();
    let command = |path: &std::path::Path| {
        Command::new(env!("CARGO_BIN_EXE_chematic"))
            .args([
                "normalize",
                input.to_str().unwrap(),
                "--output",
                path.to_str().unwrap(),
                "--format",
                "tsv",
                "--fields",
                "identity_key",
            ])
            .output()
            .unwrap()
    };
    assert!(!command(&input).status.success());
    assert_eq!(std::fs::read_to_string(&input).unwrap(), original);
    assert!(command(&output).status.success());
    let mut reader = csv::ReaderBuilder::new()
        .delimiter(b'\t')
        .from_path(output)
        .unwrap();
    let rows: Vec<_> = reader.records().map(Result::unwrap).collect();
    assert_eq!(rows.len(), 2);
    assert_eq!(&rows[0][2], "");
    assert_eq!(&rows[0][4], "ok");
    assert_eq!(&rows[1][4], "error");
}

fn normalize(args: &[&str], stdin: Option<&str>) -> std::process::Output {
    use std::io::Write;
    use std::process::Stdio;
    let mut child = Command::new(env!("CARGO_BIN_EXE_chematic"))
        .arg("normalize")
        .args(args)
        .stdin(Stdio::piped())
        .stdout(Stdio::piped())
        .stderr(Stdio::piped())
        .spawn()
        .unwrap();
    let mut pipe = child.stdin.take().unwrap();
    pipe.write_all(stdin.unwrap_or("").as_bytes()).unwrap();
    drop(pipe);
    child.wait_with_output().unwrap()
}

#[test]
fn stdin_table_streams_to_stdout() {
    let out = normalize(
        &["-", "--output", "-", "--fields", "canonical_smiles"],
        Some("smiles\nOCC\n"),
    );
    assert!(
        out.status.success(),
        "{}",
        String::from_utf8_lossy(&out.stderr)
    );
    let text = String::from_utf8(out.stdout).unwrap();
    assert!(
        text.starts_with("smiles,canonical_smiles,status,diagnostics\n"),
        "{text}"
    );
    assert!(text.contains("OCC,C(C)O,ok,"), "{text}");
}

#[test]
fn invalid_column_and_field_requests_are_refused() {
    let cases: [(&[&str], &str, &str); 5] = [
        (
            &["-", "--output", "-", "--smiles-column", "smi"],
            "smiles\nCC\n",
            "exactly one SMILES column",
        ),
        (
            &["-", "--output", "-"],
            "smiles,smiles\nCC,CC\n",
            "exactly one SMILES column",
        ),
        (
            &[
                "-",
                "--output",
                "-",
                "--fields",
                "canonical_smiles,canonical_smiles",
            ],
            "smiles\nCC\n",
            "duplicate output column",
        ),
        (
            &["-", "--output", "-"],
            "smiles,status\nCC,x\n",
            "already contains a requested output column",
        ),
        (
            &[
                "-",
                "--output",
                "-",
                "--format",
                "smi",
                "--smiles-column",
                "structure",
            ],
            "CC\n",
            "column name smiles",
        ),
    ];
    for (args, input, message) in cases {
        let out = normalize(args, Some(input));
        assert!(!out.status.success(), "{args:?}");
        let stderr = String::from_utf8_lossy(&out.stderr);
        assert!(stderr.contains(message), "{args:?}: {stderr}");
    }
}
