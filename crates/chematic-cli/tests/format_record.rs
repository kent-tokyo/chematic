use std::io::Write;
use std::process::{Command, Output, Stdio};

fn run(format: &str, text: &str, args: &[&str]) -> Output {
    let mut child = Command::new(env!("CARGO_BIN_EXE_chematic"))
        .args(["format-record", "--format", format])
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
        .write_all(text.as_bytes())
        .unwrap();
    child.wait_with_output().unwrap()
}
fn output_text(output: &Output) -> &str {
    std::str::from_utf8(&output.stdout).unwrap()
}

#[test]
fn formats_inspect_and_rewrite_through_the_actual_cli() {
    let cases = [
        (
            "qcin",
            include_str!("../../chematic-mol/tests/data/qchem-openbabel-cid702.in"),
        ),
        (
            "adf",
            include_str!("../../chematic-mol/tests/data/adf-openbabel-cid702.in"),
        ),
        (
            "jin",
            "&gen\nmolchg=0\nmultip=1\n&\n&zmat\nO1 0 0 0\nH2 1 0 0\nH3 -0.24 0.93 0\n&\n",
        ),
        (
            "pqs",
            include_str!("../../chematic-mol/tests/data/pqs-openbabel-water.pqs"),
        ),
        (
            "dalmol",
            include_str!("../../chematic-mol/tests/data/dalton-openbabel-ethanol-atomic.mol"),
        ),
        (
            "crk2d",
            include_str!("../../chematic-mol/tests/data/crk-openbabel-ethanol-2d.xml"),
        ),
        (
            "crk3d",
            include_str!("../../chematic-mol/tests/data/crk-openbabel-ethanol-3d.xml"),
        ),
        (
            "bs",
            include_str!("../../chematic-mol/tests/data/ball-stick-openbabel-ethanol.bs"),
        ),
        (
            "caccrt",
            include_str!("../../chematic-mol/tests/data/cacao-openbabel-ethanol.caccrt"),
        ),
        (
            "mmd",
            include_str!("../../chematic-mol/tests/data/macromodel-openbabel-ethanol.mmd"),
        ),
        (
            "mmod",
            include_str!("../../chematic-mol/tests/data/macromodel-openbabel-ethanol.mmd"),
        ),
        (
            "pcm",
            include_str!("../../chematic-mol/tests/data/pcmodel-openbabel-ethanol.pcm"),
        ),
        (
            "feat",
            include_str!("../../chematic-mol/tests/data/feat-openbabel-ethanol.feat"),
        ),
        (
            "mdff",
            include_str!("../../chematic-mol/tests/data/mdff-chematic-water-cartesian.posff"),
        ),
        (
            "mdff-labeled",
            "1\nexample\n1 0 0\n0 1 0\n0 0 1\n1\nA\n1\nCartesian\nA 1 2 3 4 5 6 7 8 9\n",
        ),
        (
            "pc",
            include_str!("../../chematic-mol/tests/data/pubchem-cid702-3d.xml"),
        ),
        (
            "cmlr",
            include_str!("../../chematic-mol/tests/data/cml-reaction-indigo-agent.xml"),
        ),
    ];
    for (format, source) in cases {
        let inspect = run(format, source, &["--inspect"]);
        assert!(
            inspect.status.success(),
            "{format}: {}",
            String::from_utf8_lossy(&inspect.stderr)
        );
        let rewritten = run(format, output_text(&inspect), &["--from-json"]);
        assert!(
            rewritten.status.success(),
            "{format}: {}",
            String::from_utf8_lossy(&rewritten.stderr)
        );
        if format == "pc" {
            assert_eq!(output_text(&rewritten), source);
        }
        let inspected_again = run(format, output_text(&rewritten), &["--inspect"]);
        assert!(
            inspected_again.status.success(),
            "{format}: {}",
            String::from_utf8_lossy(&inspected_again.stderr)
        );
        let rewritten_again = run(format, output_text(&inspected_again), &["--from-json"]);
        assert!(
            rewritten_again.status.success(),
            "{format}: {}",
            String::from_utf8_lossy(&rewritten_again.stderr)
        );
        assert_eq!(
            rewritten.stdout, rewritten_again.stdout,
            "{format} was not stable after rewriting"
        );
    }
}

#[test]
fn refuses_wrong_crk_variant_and_unsupported_edits_without_output() {
    let src = include_str!("../../chematic-mol/tests/data/crk-openbabel-ethanol-3d.xml");
    let wrong = run("crk2d", src, &["--inspect"]);
    assert_eq!(wrong.status.code(), Some(2));
    assert!(wrong.stdout.is_empty());
    let source = include_str!("../../chematic-mol/tests/data/pubchem-cid702-3d.xml");
    let parsed = run("pc", source, &["--inspect"]);
    let mut doc: serde_json::Value = serde_json::from_slice(&parsed.stdout).unwrap();
    doc["compounds"][0]["atoms"][0]["atomic_number"] = 6.into();
    let result = run("pc", &doc.to_string(), &["--from-json"]);
    assert_eq!(result.status.code(), Some(2));
    assert!(result.stdout.is_empty());
    assert!(
        !run("feat", "", &["--inspect", "--from-json"])
            .status
            .success()
    );
    assert!(!run("missing", "", &[]).status.success());
}

#[test]
fn xml_coordinates_can_be_edited_but_mdff_companion_is_not_dropped() {
    let source = include_str!("../../chematic-mol/tests/data/pubchem-cid702-3d.xml");
    let inspected = run("pc", source, &["--inspect"]);
    let mut doc: serde_json::Value = serde_json::from_slice(&inspected.stdout).unwrap();
    doc["compounds"][0]["conformers"][0]["positions"][0][0] = 12.25.into();
    let edited = run("pc", &doc.to_string(), &["--from-json"]);
    assert!(
        edited.status.success(),
        "{}",
        String::from_utf8_lossy(&edited.stderr)
    );
    let parsed = run("pc", output_text(&edited), &["--inspect"]);
    let parsed: serde_json::Value = serde_json::from_slice(&parsed.stdout).unwrap();
    assert_eq!(
        parsed["compounds"][0]["conformers"][0]["positions"][0][0],
        12.25
    );
    assert!(output_text(&edited).contains("<PC-Urn_label>Energy</PC-Urn_label>"));

    let source = include_str!("../../chematic-mol/tests/data/mdff-chematic-water-cartesian.posff");
    let inspected = run("mdff", source, &["--inspect"]);
    let mut doc: serde_json::Value = serde_json::from_slice(&inspected.stdout).unwrap();
    doc["charges"] = serde_json::json!([-0.8, 0.4]);
    let rejected = run("mdff", &doc.to_string(), &["--from-json"]);
    assert_eq!(rejected.status.code(), Some(2));
    assert!(rejected.stdout.is_empty());
    assert!(String::from_utf8_lossy(&rejected.stderr).contains("IONS.POT"));
}

#[test]
fn labeled_mdff_cli_preserves_columns_and_refuses_companion_loss() {
    let source = "1\nexample\n1 0 0\n0 1 0\n0 0 1\n1\nA\n1\nCartesian\nA 1 2 3 4 5 6 7 8 9\n";
    let inspected = run("mdff-labeled", source, &["--inspect"]);
    assert!(inspected.status.success());
    let mut document: serde_json::Value = serde_json::from_str(output_text(&inspected)).unwrap();
    assert_eq!(document["types"][0], "A");
    assert_eq!(
        document["atoms"][0]["extra_values"]
            .as_array()
            .unwrap()
            .len(),
        6
    );
    let written = run("mdff-labeled", &document.to_string(), &["--from-json"]);
    assert!(written.status.success());
    let read_back = run("mdff-labeled", output_text(&written), &["--inspect"]);
    assert_eq!(
        serde_json::from_str::<serde_json::Value>(output_text(&read_back)).unwrap(),
        document
    );
    document["charges"] = serde_json::json!([0.5]);
    let rejected = run("mdff-labeled", &document.to_string(), &["--from-json"]);
    assert!(!rejected.status.success());
    assert!(rejected.stdout.is_empty());
}

#[test]
fn input_limit_refuses_before_emitting_any_record() {
    let source = include_str!("../../chematic-mol/tests/data/feat-openbabel-water.feat");
    let rejected = run("feat", source, &["--inspect", "--max-input-bytes", "10"]);
    assert_eq!(rejected.status.code(), Some(2));
    assert!(rejected.stdout.is_empty());
    assert!(String::from_utf8_lossy(&rejected.stderr).contains("input exceeds"));
}

#[test]
fn pos_is_explicitly_inspect_only() {
    let source = include_str!("../../chematic-mol/tests/data/pos-synthetic-crystal.pos");
    let inspected = run("pos", source, &["--inspect"]);
    assert!(
        inspected.status.success(),
        "{}",
        String::from_utf8_lossy(&inspected.stderr)
    );
    let value: serde_json::Value = serde_json::from_slice(&inspected.stdout).unwrap();
    assert_eq!(value["source_text"], source);
    let rejected = run("pos", source, &[]);
    assert_eq!(rejected.status.code(), Some(2));
    assert!(rejected.stdout.is_empty());
    let rejected = run("pos", output_text(&inspected), &["--from-json"]);
    assert_eq!(rejected.status.code(), Some(2));
    assert!(rejected.stdout.is_empty());
}

#[test]
fn fps_document_roundtrips_through_json() {
    let source = include_str!("../../chematic-fp/tests/data/openbabel-fp2.fps");
    let inspected = run("fps", source, &["--inspect"]);
    assert!(
        inspected.status.success(),
        "{}",
        String::from_utf8_lossy(&inspected.stderr)
    );
    let rewritten = run("fps", output_text(&inspected), &["--from-json"]);
    assert!(
        rewritten.status.success(),
        "{}",
        String::from_utf8_lossy(&rewritten.stderr)
    );
    let rechecked = run("fps", output_text(&rewritten), &["--inspect"]);
    assert_eq!(
        serde_json::from_slice::<serde_json::Value>(&inspected.stdout).unwrap(),
        serde_json::from_slice::<serde_json::Value>(&rechecked.stdout).unwrap()
    );
}

#[test]
fn file_paths_work_and_errors_do_not_overwrite_output() {
    let dir = std::env::temp_dir().join(format!(
        "chematic-format-record-test-{}",
        std::process::id()
    ));
    std::fs::create_dir_all(&dir).unwrap();
    let input = dir.join("water.feat");
    let output = dir.join("water.json");
    std::fs::write(
        &input,
        include_str!("../../chematic-mol/tests/data/feat-openbabel-water.feat"),
    )
    .unwrap();
    let run_file = || {
        Command::new(env!("CARGO_BIN_EXE_chematic"))
            .args(["format-record", "--format", "feat", "--inspect", "--input"])
            .arg(&input)
            .arg("--output")
            .arg(&output)
            .output()
            .unwrap()
    };
    let success = run_file();
    assert!(
        success.status.success(),
        "{}",
        String::from_utf8_lossy(&success.stderr)
    );
    let value: serde_json::Value =
        serde_json::from_slice(&std::fs::read(&output).unwrap()).unwrap();
    assert_eq!(value["title"], "water");
    std::fs::write(&input, "invalid").unwrap();
    std::fs::write(&output, "sentinel").unwrap();
    let rejected = run_file();
    assert_eq!(rejected.status.code(), Some(2));
    assert_eq!(std::fs::read_to_string(&output).unwrap(), "sentinel");
    std::fs::remove_file(input).unwrap();
    std::fs::remove_file(output).unwrap();
    std::fs::remove_dir(dir).unwrap();
}

#[test]
fn rejects_unrepresented_nested_json_fields() {
    let source = include_str!("../../chematic-mol/tests/data/cml-reaction-indigo-agent.xml");
    let inspected = run("cmlr", source, &["--inspect"]);
    assert!(inspected.status.success());
    let mut doc: serde_json::Value = serde_json::from_slice(&inspected.stdout).unwrap();
    doc["reaction"]["steps"][0]["components"][0]["unexpected"] = 1.into();
    let result = run("cmlr", &doc.to_string(), &["--from-json"]);
    assert_eq!(result.status.code(), Some(2));
    assert!(result.stdout.is_empty());
    assert!(String::from_utf8_lossy(&result.stderr).contains("not represented"));
}
