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
