//! `chematic convert` through the conversion hub and `chematic formats`.

use std::path::PathBuf;
use std::process::Command;

const MA_SDF: &str = include_str!("../../chematic-mol/tests/data/hub/ma.sdf");

fn tmp(name: &str, text: &str) -> PathBuf {
    let dir = std::env::temp_dir().join(format!("chematic-hub-cli-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let p = dir.join(name);
    std::fs::write(&p, text).unwrap();
    p
}

fn chematic(args: &[&str]) -> (bool, String, String) {
    let out = Command::new(env!("CARGO_BIN_EXE_chematic"))
        .args(args)
        .output()
        .unwrap();
    (
        out.status.success(),
        String::from_utf8_lossy(&out.stdout).into_owned(),
        String::from_utf8_lossy(&out.stderr).into_owned(),
    )
}

#[test]
fn auto_detects_input_and_output_formats() {
    let input = tmp("ma.sdf", MA_SDF);
    let output = input.with_extension("xyz");
    let (ok, _, err) = chematic(&[
        "convert",
        "--input-format",
        "auto",
        "--output-format",
        "auto",
        "-i",
        input.to_str().unwrap(),
        "-o",
        output.to_str().unwrap(),
    ]);
    assert!(ok, "{err}");
    let xyz = std::fs::read_to_string(&output).unwrap();
    assert!(xyz.starts_with("12\n"), "{xyz}");
    let (ok, out, err) = chematic(&[
        "convert",
        "--input-format",
        "auto",
        "--output-format",
        "can",
        "-i",
        output.to_str().unwrap(),
    ]);
    assert!(ok, "{err}");
    assert!(out.starts_with("C(=C)C(OC)=O"), "{out}");
}

#[test]
fn hub_options_reach_the_converter() {
    let input = tmp("frames.xyz", "1\n\nO 0 0 0\n1\n\nO 0 0 1\n");
    let path = input.to_str().unwrap();
    let (ok, out, err) = chematic(&[
        "convert",
        "--input-format",
        "xyz",
        "--output-format",
        "xyz",
        "--all-frames",
        "-i",
        path,
    ]);
    assert!(ok, "{err}");
    assert_eq!(out.matches("\nO ").count(), 2, "{out}");
    let (ok, out, err) = chematic(&[
        "convert",
        "--input-format",
        "sdf",
        "--output-format",
        "smiles",
        "--no-bond-perception",
        "-i",
        tmp("ma2.sdf", MA_SDF).to_str().unwrap(),
    ]);
    assert!(ok, "{err}");
    assert!(!out.is_empty());
}

#[test]
fn undetectable_formats_are_refused() {
    let input = tmp("noise.unknown", "nothing\n");
    let path = input.to_str().unwrap();
    for args in [
        vec![
            "convert",
            "--input-format",
            "auto",
            "--output-format",
            "xyz",
            "-i",
            path,
        ],
        vec![
            "convert",
            "--input-format",
            "xyz",
            "--output-format",
            "auto",
            "-i",
            path,
        ],
        vec![
            "convert",
            "--input-format",
            "xyz",
            "--output-format",
            "auto",
            "-i",
            path,
            "-o",
            "out.unknown",
        ],
        vec![
            "convert",
            "--input-format",
            "nosuch",
            "--output-format",
            "xyz",
            "-i",
            path,
        ],
    ] {
        let (ok, _, err) = chematic(&args);
        assert!(!ok, "{args:?}");
        assert!(!err.is_empty(), "{args:?}");
    }
}

#[test]
fn formats_lists_the_registry() {
    let (ok, table, err) = chematic(&["formats"]);
    assert!(ok, "{err}");
    assert!(
        table
            .lines()
            .any(|l| l.starts_with("xyz") && l.contains("R/W"))
    );
    assert!(table.contains(" R "));
    assert!(table.contains('('));
    let (ok, json, err) = chematic(&["formats", "--json"]);
    assert!(ok, "{err}");
    let rows: serde_json::Value = serde_json::from_str(&json).unwrap();
    assert!(rows.as_array().unwrap().len() > 50);
}

#[test]
fn explicit_pdb_connectivity_preserves_declared_edges() {
    let source = include_str!("../../../validation/rdkit_issues/pdb-conect/sulfur.pdb");
    let input = tmp("explicit-sulfur.pdb", source);
    let (ok, sdf, err) = chematic(&[
        "convert",
        "--input-format",
        "pdb",
        "--output-format",
        "sdf",
        "--pdb-explicit-connectivity",
        "-i",
        input.to_str().unwrap(),
    ]);
    assert!(ok, "{err}");
    let structures = chematic_mol::hub_read("sdf", &sdf, &Default::default()).unwrap();
    let mol = structures[0].molecule.as_ref().unwrap();
    assert_eq!(mol.bond_count(), 4);
    assert_eq!(mol.neighbors(chematic_core::AtomIdx(5)).count(), 0);
    assert_eq!(mol.atom(chematic_core::AtomIdx(3)).charge, -1);
    let (ok, _, _) = chematic(&[
        "convert",
        "--input-format",
        "xyz",
        "--output-format",
        "sdf",
        "--pdb-explicit-connectivity",
        "-i",
        input.to_str().unwrap(),
    ]);
    assert!(!ok);
}

#[test]
fn converts_binary_chemdraw_cdx_both_ways() {
    let input = tmp("cdx-in.smi", "C[C@H](N)C(=O)O alanine\n");
    let cdx = input.with_extension("cdx");
    let (ok, _, err) = chematic(&[
        "convert",
        "--input-format",
        "smi",
        "--output-format",
        "auto",
        "-i",
        input.to_str().unwrap(),
        "-o",
        cdx.to_str().unwrap(),
    ]);
    assert!(ok, "{err}");
    let bytes = std::fs::read(&cdx).unwrap();
    assert!(bytes.starts_with(b"VjCD0100"));
    // Detected from the magic bytes, whatever the file is called.
    let renamed = cdx.with_extension("bin");
    std::fs::write(&renamed, &bytes).unwrap();
    let (ok, out, err) = chematic(&[
        "convert",
        "--input-format",
        "auto",
        "--output-format",
        "smi",
        "-i",
        renamed.to_str().unwrap(),
    ]);
    assert!(ok, "{err}");
    assert!(out.starts_with("C[C@H](N)C(=O)O"), "{out}");
}

#[test]
fn checked_mol2_writes_the_same_json_report_as_the_library() {
    // Trans-alkene + stereocentre: plain MOL2 keeps both, so `plain_mol2`.
    let input = tmp("checked.smi", "C/C=C/C[C@H](N)O\n");
    let (ok, out, err) = chematic(&[
        "convert",
        "--input-format",
        "smiles",
        "--output-format",
        "mol2",
        "--checked",
        "-i",
        input.to_str().unwrap(),
    ]);
    assert!(ok, "{err}");
    let expected = chematic_mol::hub_convert_to_mol2_checked(
        "C/C=C/C[C@H](N)O\n",
        "smiles",
        &chematic_mol::HubOptions {
            max_input_bytes: 64 * 1024 * 1024,
            ..chematic_mol::HubOptions::default()
        },
        &chematic_mol::HubMol2CheckOptions::default(),
    )
    .unwrap();
    assert_eq!(out.trim_end(), serde_json::to_string(&expected).unwrap());
    let report: serde_json::Value = serde_json::from_str(&out).unwrap();
    assert_eq!(report["mol2_records"], 1);
    assert_eq!(report["records"][0]["format"], "mol2");
}

#[test]
fn checked_non_mol2_output_reads_every_record_back() {
    let input = tmp("checked-sdf.smi", "CCO ethanol\nC[C@H](N)O amino\n");
    let (ok, out, err) = chematic(&[
        "convert",
        "--input-format",
        "smiles",
        "--output-format",
        "sdf",
        "--checked",
        "-i",
        input.to_str().unwrap(),
    ]);
    assert!(ok, "{err}");
    assert_eq!(out.matches("$$$$").count(), 2, "{out}");
    let summary: serde_json::Value = serde_json::from_str(err.trim()).unwrap();
    assert_eq!(summary["totals"]["accepted"], 2);
    let (ok, _, err) = chematic(&[
        "convert",
        "--input-format",
        "smiles",
        "--output-format",
        "sdf",
        "--policy",
        "strict",
        "-i",
        input.to_str().unwrap(),
    ]);
    assert!(!ok);
    assert!(err.contains("need --checked"), "{err}");
}

fn chematic_code(args: &[&str]) -> (Option<i32>, String, String) {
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

#[test]
fn diff_reports_lost_stereo_and_exit_codes() {
    let a = tmp("diff-a.smi", "C[C@H](N)O x\nCCO y\n");
    let b = tmp("diff-b.smi", "CC(N)O x\nOCC y\n");
    let (code, out, _) = chematic_code(&["diff", a.to_str().unwrap(), b.to_str().unwrap()]);
    assert_eq!(code, Some(1), "{out}");
    assert!(
        out.contains("tetrahedral_stereo") && out.contains("lost"),
        "{out}"
    );
    assert!(out.contains("2 records compared, 1 different"), "{out}");
    let (code, out, _) =
        chematic_code(&["diff", a.to_str().unwrap(), a.to_str().unwrap(), "--json"]);
    assert_eq!(code, Some(0), "{out}");
    let missing = std::env::temp_dir().join("chematic-diff-missing.smi");
    let (code, _, _) = chematic_code(&["diff", a.to_str().unwrap(), missing.to_str().unwrap()]);
    assert_eq!(code, Some(3));
}

#[test]
fn checked_convert_continue_rejected_and_resume() {
    let lines: String = (0..700)
        .map(|i| {
            if i % 250 == 0 {
                format!("C[C@H](N)O s{i}\n")
            } else {
                format!("CCO e{i}\n")
            }
        })
        .collect();
    let input = tmp("checked-batch.smi", &lines);
    let dir = tempfile::tempdir().unwrap();
    let p = |n: &str| dir.path().join(n).display().to_string();
    let base = |out: &str, rej: &str, rep: &str| {
        vec![
            "convert".to_string(),
            "--input-format".into(),
            "smi".into(),
            "--output-format".into(),
            "mol2".into(),
            "--checked".into(),
            "--on-error".into(),
            "continue".into(),
            "-i".into(),
            input.display().to_string(),
            "-o".into(),
            p(out),
            "--rejected".into(),
            p(rej),
            "--report".into(),
            p(rep),
            "--policy".into(),
            "strict".into(),
        ]
    };
    // MOL2 output with batch options goes through the generic checker.
    let args = base("o.mol2", "r.smi", "rep.jsonl");
    let (code, out, err) = chematic_code(&args.iter().map(String::as_str).collect::<Vec<_>>());
    assert_eq!(code, Some(1), "{out}{err}");
    let rejected = std::fs::read_to_string(p("r.smi")).unwrap();
    assert_eq!(
        rejected,
        "C[C@H](N)O s0\nC[C@H](N)O s250\nC[C@H](N)O s500\n"
    );
    assert_eq!(
        std::fs::read_to_string(p("rep.jsonl"))
            .unwrap()
            .lines()
            .count(),
        700
    );
    // Interrupted run: stop at the first rejected record, then resume.
    let mut first = base("o2.mol2", "r2.smi", "rep2.jsonl");
    first.extend(["--checkpoint".to_string(), p("ck.json")]);
    let (code, _, _) = chematic_code(&first.iter().map(String::as_str).collect::<Vec<_>>());
    assert_eq!(code, Some(1));
    let mut again = first.clone();
    again.push("--resume".into());
    // Resuming a finished run adds nothing.
    let (code, _, _) = chematic_code(&again.iter().map(String::as_str).collect::<Vec<_>>());
    assert_eq!(code, Some(1));
    assert_eq!(
        std::fs::read(p("o2.mol2")).unwrap(),
        std::fs::read(p("o.mol2")).unwrap()
    );
    assert_eq!(
        std::fs::read_to_string(p("rep2.jsonl"))
            .unwrap()
            .lines()
            .count(),
        700
    );
}

#[test]
fn checked_convert_reads_whole_files_and_stdin() {
    // CML is read whole (not streamed); rejected records are rewritten in
    // the input format.
    let cml = chematic_mol::hub_convert(
        "C[C@H](N)O chiral\nCCO plain\n",
        "smi",
        "cml",
        &chematic_mol::HubOptions::default(),
    )
    .unwrap();
    let input = tmp("checked-whole.cml", &cml);
    let dir = tempfile::tempdir().unwrap();
    let p = |n: &str| dir.path().join(n).display().to_string();
    let run = |on_error: &str, out: &str, rej: &str, rep: &str| {
        chematic_code(&[
            "convert",
            "--input-format",
            "cml",
            "--output-format",
            "mol2",
            "--checked",
            "--on-error",
            on_error,
            "-i",
            &input.display().to_string(),
            "-o",
            &p(out),
            "--rejected",
            &p(rej),
            "--report",
            &p(rep),
            "--jobs",
            "2",
        ])
    };
    let (code, out, err) = run("continue", "o.mol2", "r.cml", "rep.jsonl");
    assert_eq!(code, Some(1), "{out}{err}");
    assert!(out.contains("\"stopped_early\":false"), "{out}");
    assert!(
        std::fs::read_to_string(p("r.cml"))
            .unwrap()
            .contains("molecule")
    );
    assert_eq!(
        std::fs::read_to_string(p("rep.jsonl"))
            .unwrap()
            .lines()
            .count(),
        2
    );
    let (code, out, _) = run("stop", "o2.mol2", "r2.cml", "rep2.jsonl");
    assert_eq!(code, Some(1));
    assert!(out.contains("\"stopped_early\":true"), "{out}");

    // Whole-file input cannot be checkpointed.
    let (code, _, err) = chematic_code(&[
        "convert",
        "--input-format",
        "cml",
        "--output-format",
        "sdf",
        "--checked",
        "-i",
        &input.display().to_string(),
        "-o",
        &p("o3.sdf"),
        "--checkpoint",
        &p("ck.json"),
    ]);
    assert_eq!(code, Some(2), "{err}");
    assert!(err.contains("SDF and SMILES input only"), "{err}");

    // Standard input is read whole too.
    let mut child = Command::new(env!("CARGO_BIN_EXE_chematic"))
        .args([
            "convert",
            "--input-format",
            "smi",
            "--output-format",
            "sdf",
            "--checked",
        ])
        .stdin(std::process::Stdio::piped())
        .stdout(std::process::Stdio::piped())
        .stderr(std::process::Stdio::piped())
        .spawn()
        .unwrap();
    use std::io::Write;
    child
        .stdin
        .take()
        .unwrap()
        .write_all(b"CCO ethanol\nC[C@H](N)O amino\n")
        .unwrap();
    let out = child.wait_with_output().unwrap();
    assert!(out.status.success(), "{out:?}");
    assert_eq!(
        String::from_utf8_lossy(&out.stdout).matches("$$$$").count(),
        2
    );
}

#[test]
fn checked_convert_refuses_a_foreign_checkpoint() {
    let input = tmp("checked-ck.smi", "CCO\n");
    let dir = tempfile::tempdir().unwrap();
    let ck = dir.path().join("ck.json");
    std::fs::write(&ck, "{\"schema\":\"something-else\"}").unwrap();
    let out = dir.path().join("o.sdf");
    let (code, _, err) = chematic_code(&[
        "convert",
        "--input-format",
        "smi",
        "--output-format",
        "sdf",
        "--checked",
        "-i",
        &input.display().to_string(),
        "-o",
        &out.display().to_string(),
        "--checkpoint",
        &ck.display().to_string(),
        "--resume",
    ]);
    assert_eq!(code, Some(2), "{err}");
    assert!(err.contains("not a convert checkpoint"), "{err}");
}

#[test]
fn diff_reports_different_record_counts() {
    let a = tmp("diff-count-a.smi", "CCO a\nCC b\n");
    let b = tmp("diff-count-b.smi", "CCO a\n");
    let (code, out, err) =
        chematic_code(&["diff", &a.display().to_string(), &b.display().to_string()]);
    assert_eq!(code, Some(1), "{err}");
    assert!(out.contains("record counts 2 and 1"), "{out}");
}
