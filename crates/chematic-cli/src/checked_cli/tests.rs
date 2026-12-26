use super::*;
use clap::Parser;

#[derive(Parser)]
struct Wrapper {
    #[command(flatten)]
    args: crate::hub_cli::ConvertCli,
}

fn convert_args(argv: &[&str]) -> crate::hub_cli::ConvertCli {
    let mut full = vec!["convert"];
    full.extend_from_slice(argv);
    Wrapper::parse_from(full).args
}

const SMILES: &str = "C[C@H](N)C(=O)O alanine\nCCO ethanol\nF/C=C/F difluoro\n";

#[test]
fn checked_smiles_to_sdf_writes_report_and_output() {
    let dir = tempfile::tempdir().unwrap();
    let input = dir.path().join("in.smi");
    std::fs::write(&input, SMILES).unwrap();
    let out = dir.path().join("out.sdf");
    let report = dir.path().join("report.jsonl");
    let s = |p: &Path| p.display().to_string();
    let args = convert_args(&[
        "--input-format",
        "auto",
        "--output-format",
        "auto",
        "--checked",
        "-i",
        &s(&input),
        "-o",
        &s(&out),
        "--report",
        &s(&report),
        "--jobs",
        "2",
    ]);
    let head = std::fs::read(&input).unwrap();
    let plan = plan(&args, &head).unwrap();
    assert_eq!((plan.input_format, plan.output_format), ("smi", "sdf"));
    run_stream(&args, &plan, &input).unwrap();
    let sdf = std::fs::read_to_string(&out).unwrap();
    assert_eq!(sdf.matches("$$$$").count(), 3);
    let lines: Vec<serde_json::Value> = std::fs::read_to_string(&report)
        .unwrap()
        .lines()
        .map(|l| serde_json::from_str(l).unwrap())
        .collect();
    assert_eq!(lines.len(), 3);
    assert!(lines.iter().all(|l| l["status"] == "accepted"), "{lines:?}");
    assert_eq!(lines[1]["line"], 2);
}

#[test]
fn stream_splits_sdf_and_smiles_records() {
    let sdf = "a\n\n\n  0  0  0  0  0  0            999 V2000\nM  END\n$$$$\nb\n\n\n  0  0  0  0  0  0            999 V2000\nM  END\n$$$$\n";
    let mut stream = Stream {
        reader: sdf.as_bytes(),
        sdf: true,
        next_index: 0,
        line: 0,
        offset: 0,
    };
    let a = stream.next_record().unwrap().unwrap();
    let b = stream.next_record().unwrap().unwrap();
    assert!(stream.next_record().unwrap().is_none());
    assert_eq!((a.index, a.line, b.index, b.line), (0, 1, 1, 7));
    assert_eq!([a.raw, b.raw].concat(), sdf.as_bytes());
    let smi = "# comment\nCCO x\n\nCC y\n";
    let mut stream = Stream {
        reader: smi.as_bytes(),
        sdf: false,
        next_index: 0,
        line: 0,
        offset: 0,
    };
    let a = stream.next_record().unwrap().unwrap();
    let b = stream.next_record().unwrap().unwrap();
    assert_eq!(
        (a.raw.as_slice(), a.line, b.raw.as_slice(), b.line),
        (&b"CCO x\n"[..], 2, &b"CC y\n"[..], 4)
    );
    assert!(stream.next_record().unwrap().is_none());
}

#[test]
fn plan_rejects_bad_arguments() {
    let bad = [
        vec![
            "--input-format",
            "smi",
            "--output-format",
            "sdf",
            "--checked",
            "--policy",
            "loose",
        ],
        vec![
            "--input-format",
            "smi",
            "--output-format",
            "sdf",
            "--checked",
            "--on-error",
            "skip",
        ],
        vec![
            "--input-format",
            "smi",
            "--output-format",
            "sdf",
            "--checked",
            "--resume",
        ],
        vec![
            "--input-format",
            "smi",
            "--output-format",
            "sdf",
            "--checked",
            "--checkpoint",
            "x",
        ],
        vec![
            "--input-format",
            "smi",
            "--output-format",
            "inchikey",
            "--checked",
        ],
    ];
    for argv in bad {
        assert!(plan(&convert_args(&argv), b"").is_err(), "{argv:?}");
    }
}

#[test]
fn rejected_records_are_found_in_order_in_parallel() {
    // Plain MOL2 loses the stereocentre of every 100th record (written
    // without coordinates); results come back in input order.
    let text: String = (0..600)
        .map(|i| {
            if i % 100 == 0 {
                format!("C[C@H](N)O s{i}\n")
            } else {
                format!("CCO e{i}\n")
            }
        })
        .collect();
    let args = convert_args(&[
        "--input-format",
        "smi",
        "--output-format",
        "mol2",
        "--checked",
    ]);
    let plan = plan(&args, b"").unwrap();
    let mut stream = Stream {
        reader: text.as_bytes(),
        sdf: false,
        next_index: 0,
        line: 0,
        offset: 0,
    };
    let mut chunk = Vec::new();
    while let Some(r) = stream.next_record().unwrap() {
        chunk.push(r);
    }
    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(4)
        .build()
        .unwrap();
    let results = process_chunk(&plan, &pool, &chunk);
    let rejected: Vec<usize> = results
        .iter()
        .filter(|r| !r.accepted)
        .map(|r| r.index)
        .collect();
    assert_eq!(rejected, vec![0, 100, 200, 300, 400, 500]);
    assert!(results.iter().map(|r| r.index).eq(0..600));
    let json = record_json(&results[0], Some(1));
    assert_eq!(json["differences"][0]["aspect"], "tetrahedral_stereo");
    assert_eq!(json["differences"][0]["status"], "lost");
}

/// The record check splits a reaction into its molecules, so a checked
/// reaction conversion would write an inconsistent RXN: it is refused.
#[test]
fn checked_refuses_reaction_formats() {
    let dir = tempfile::tempdir().unwrap();
    let input = dir.path().join("in.smi");
    std::fs::write(&input, "[CH3:1][OH:2]>>[CH2:1]=[O:2]\n").unwrap();
    let s = input.display().to_string();
    for (from, to) in [("rsmi", "rxn"), ("rsmi", "sdf"), ("smiles", "rxn")] {
        let args = convert_args(&[
            "--input-format",
            from,
            "--output-format",
            to,
            "--checked",
            "--policy",
            "report_only",
            "-i",
            &s,
        ]);
        let error = convert_checked(&args).unwrap_err();
        assert!(error.contains("reaction format"), "{from}->{to}: {error}");
    }
}

#[cfg(unix)]
#[test]
fn checkpoint_identity_preserves_non_utf8_path_bytes() {
    use std::os::unix::ffi::OsStrExt;
    let raw = b"out-\xff.sdf";
    let path = Path::new(std::ffi::OsStr::from_bytes(raw));
    assert_eq!(
        crate::checkpoint_cli::path_identity_bytes(path).unwrap(),
        raw
    );
}

#[test]
fn checkpoint_rejects_inconsistent_counts_and_missing_outputs() {
    let good = serde_json::json!({
        "next_index": 2, "byte_offset": 10, "line": 2,
        "totals": {"records": 2, "accepted": 1, "rejected": 1, "rejected_by_cause": {"parse": 1}},
        "outputs": {"output": 0, "report": 0, "rejected": 0}
    });
    assert!(validate_checkpoint_progress(&good).is_ok());
    let mut bad = good.clone();
    bad["totals"]["rejected_by_cause"]["parse"] = 0.into();
    assert!(
        validate_checkpoint_progress(&bad)
            .unwrap_err()
            .contains("cause counts")
    );
    bad = good.clone();
    bad["totals"]["rejected_by_cause"]["parse"] = "not a count".into();
    assert!(
        validate_checkpoint_progress(&bad)
            .unwrap_err()
            .contains("cause count")
    );
    let dir = tempfile::tempdir().unwrap();
    let output = dir.path().join("out.sdf");
    let output_name = output.to_str().unwrap();
    let args = convert_args(&[
        "--input-format",
        "smi",
        "--output-format",
        "sdf",
        "-o",
        output_name,
    ]);
    assert!(
        validate_resume_outputs(&args, &serde_json::json!({"outputs": {}}))
            .unwrap_err()
            .contains("missing")
    );
    assert!(validate_resume_outputs(&args, &good).is_err());
    std::fs::write(&output, b"x").unwrap();
    let mut oversized = good.clone();
    oversized["outputs"]["output"] = 2.into();
    assert!(
        validate_resume_outputs(&args, &oversized)
            .unwrap_err()
            .contains("shorter")
    );
    assert!(validate_resume_outputs(&args, &good).is_ok());
}

#[test]
fn checkpoint_rejects_unknown_policy_before_restoring_outputs() {
    let dir = tempfile::tempdir().unwrap();
    let checkpoint = dir.path().join("checkpoint.json");
    let spec = chematic_mol::HubCheckSpec::from(chematic_mol::HubCheckOptions::from(
        chematic_mol::HubCheckPolicy::Strict,
    ));
    let config = serde_json::json!({});
    std::fs::write(
        &checkpoint,
        r#"{"schema":"chematic-convert-checked-checkpoint/1","policy":"unknown"}"#,
    )
    .unwrap();
    let error = read_checkpoint(&checkpoint, spec, None, &config, &config).unwrap_err();
    assert!(error.contains("unsupported checkpoint policy"));
    std::fs::write(&checkpoint, b"{").unwrap();
    assert!(read_checkpoint(&checkpoint, spec, None, &config, &config).is_err());
}
