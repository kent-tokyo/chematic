//! `chematic smarts-diff`: molecules a SMARTS rewrite gains and loses.

use std::process::Command;

fn run(args: &[&str]) -> (Option<i32>, String, String) {
    let out = Command::new(env!("CARGO_BIN_EXE_chematic"))
        .args(args)
        .output()
        .unwrap();
    (
        out.status.code(),
        String::from_utf8_lossy(&out.stdout).into_owned(),
        String::from_utf8_lossy(&out.stderr).into_owned(),
    )
}

const SET: &str = "CCO ethanol\nOc1ccccc1 phenol\n# comment\n\nCC(=O)O acetic acid\nCC(C)=O acetone\nC1CC broken\n";

#[test]
fn smiles_file_reports_lost_molecules_with_titles() {
    let dir = tempfile::tempdir().unwrap();
    let input = dir.path().join("set.smi");
    std::fs::write(&input, SET).unwrap();
    let path = input.display().to_string();
    let (code, out, err) = run(&["smarts-diff", "[OX2H]", "[OX2H][CX4]", &path]);
    assert_eq!(code, Some(1), "{err}");
    assert!(out.contains("No longer matched: 2."), "{out}");
    assert!(out.contains("molecule 2: acetic acid"), "{out}");
    assert!(out.contains("1 record(s) could not be read"), "{out}");

    let (code, out, err) = run(&[
        "smarts-diff",
        "[OX2H]",
        "[OX2H][CX4]",
        &path,
        "--json",
        "--examples",
        "2",
    ]);
    assert_eq!(code, Some(1), "{err}");
    let doc: serde_json::Value = serde_json::from_str(&out).unwrap();
    assert_eq!(doc["lost"], serde_json::json!([1, 2]));
    assert_eq!(doc["unreadable"], serde_json::json!([4]));
    assert_eq!(doc["lost_examples"].as_array().unwrap().len(), 2);
    assert_eq!(doc["titles"]["1"], "phenol");
    assert_eq!(doc["lost_examples"][0]["new"]["status"], "explained");

    let (code, out, _) = run(&["smarts-diff", "[OH]", "[OX2H1]", &path]);
    assert_eq!(code, Some(0));
    assert!(out.contains("Same result on all 4 molecules"), "{out}");
}

#[test]
fn sdf_input_chirality_and_errors() {
    let dir = tempfile::tempdir().unwrap();
    let sdf = chematic_mol::hub_convert(
        "C[C@H](N)O r\nC[C@@H](N)O s\n",
        "smi",
        "sdf",
        &chematic_mol::HubOptions::default(),
    )
    .unwrap();
    let input = dir.path().join("set.sdf");
    std::fs::write(&input, sdf).unwrap();
    let path = input.display().to_string();
    let (code, out, err) = run(&["smarts-diff", "C[CH](N)O", "C[C@H](N)O", &path]);
    assert_eq!(code, Some(0), "{out}{err}");
    let (code, out, err) = run(&[
        "smarts-diff",
        "C[CH](N)O",
        "C[C@H](N)O",
        &path,
        "--use-chirality",
        "--json",
    ]);
    assert_eq!(code, Some(1), "{err}");
    let doc: serde_json::Value = serde_json::from_str(&out).unwrap();
    assert_eq!(doc["lost"].as_array().unwrap().len(), 1, "{doc}");
    assert_eq!(doc["both"], 1);

    let (code, _, err) = run(&["smarts-diff", "C(", "C", &path]);
    assert_eq!(code, Some(2), "{err}");
    let (code, _, err) = run(&["smarts-diff", "C", "C", &path, "--format", "cml"]);
    assert_eq!(code, Some(2), "{err}");
    let missing = dir.path().join("missing.smi").display().to_string();
    let (code, _, _) = run(&["smarts-diff", "C", "C", &missing]);
    assert_eq!(code, Some(3));
}

#[test]
fn stereo_determination_per_record() {
    let dir = tempfile::tempdir().unwrap();
    let input = dir.path().join("lactic.smi");
    std::fs::write(
        &input,
        "CC(O)C(=O)O lactic\nC[C@H](O)C(=O)O L\nC[C@@H](O)C(=O)O D\nC1CC bad\n",
    )
    .unwrap();
    let path = input.display().to_string();
    let (code, out, err) = run(&["stereo-determination", "C[C@H](O)C(=O)O", &path]);
    assert_eq!(code, Some(0), "{err}");
    let lines: Vec<&str> = out.lines().collect();
    assert_eq!(lines[0], "0\tlactic\tsome_match\t1/2\tcheck atoms 1");
    assert!(
        lines[1].contains("all_match") && lines[2].contains("none_match"),
        "{out}"
    );
    assert_eq!(lines[3], "3\tbad\tunreadable");
    assert!(
        err.contains("some_match 1") && err.contains("unreadable 1"),
        "{err}"
    );
    let (code, out, _) = run(&[
        "stereo-determination",
        "C[C@H](O)C(=O)O",
        &path,
        "--json",
        "--max-isomers",
        "1",
    ]);
    assert_eq!(code, Some(0));
    let first: serde_json::Value = serde_json::from_str(out.lines().next().unwrap()).unwrap();
    assert_eq!(first["determination"], "undetermined");
    assert_eq!(first["title"], "lactic");
    let last: serde_json::Value = serde_json::from_str(out.lines().last().unwrap()).unwrap();
    assert_eq!(last["error"], "record could not be read");
    let (code, _, _) = run(&["stereo-determination", "C[C@H", &path]);
    assert_eq!(code, Some(2));
}

#[test]
fn unreadable_sdf_records_and_untitled_examples() {
    let dir = tempfile::tempdir().unwrap();
    let good = chematic_mol::hub_convert(
        "CCO\nCC(=O)O\n",
        "smi",
        "sdf",
        &chematic_mol::HubOptions::default(),
    )
    .unwrap();
    let broken = "broken\n  test\n\n  2  1  0  0  0  0  0  0  0  0999 V2000\n    0.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n  1  2  1  0\nM  END\n$$$$\n";
    let input = dir.path().join("set.sdf");
    std::fs::write(&input, format!("{good}{broken}")).unwrap();
    let path = input.display().to_string();

    let (code, out, err) = run(&["smarts-diff", "[OX2H]", "[OX2H][CX4]", &path]);
    assert_eq!(code, Some(1), "{out}{err}");
    assert!(out.contains("could not be read"), "{out}");
    let (code, out, err) = run(&["smarts-diff", "[OX2H][CX4]", "[OX2H]", &path]);
    assert_eq!(code, Some(1), "{out}{err}");

    let (code, out, err) = run(&["stereo-determination", "C[C@H](O)C", &path]);
    assert_eq!(code, Some(0), "{err}");
    assert!(out.contains("unreadable"), "{out}");
    let (code, out, err) = run(&["stereo-determination", "CC", &path, "--max-isomers", "0"]);
    assert_eq!(code, Some(0), "{err}");
    assert!(!out.is_empty());
}
