use std::io::Write;
use std::process::{Command, Output, Stdio};

fn run(args: &[&str], input: &str) -> Output {
    let mut process = Command::new(env!("CARGO_BIN_EXE_chematic"))
        .args(args)
        .stdin(Stdio::piped())
        .stdout(Stdio::piped())
        .stderr(Stdio::piped())
        .spawn()
        .unwrap();
    process
        .stdin
        .take()
        .unwrap()
        .write_all(input.as_bytes())
        .unwrap();
    process.wait_with_output().unwrap()
}

#[test]
fn preserves_order_diagnostics_and_seed_across_workers() {
    let input = r#"["CCO","C1CC","O"]"#;
    let serial = run(
        &[
            "conformer-batch",
            "--conformers",
            "2",
            "--threads",
            "1",
            "--seed",
            "42",
        ],
        input,
    );
    let parallel = run(
        &[
            "conformer-batch",
            "--conformers",
            "2",
            "--threads",
            "2",
            "--seed",
            "42",
        ],
        input,
    );
    assert!(
        serial.status.success(),
        "{}",
        String::from_utf8_lossy(&serial.stderr)
    );
    assert!(
        parallel.status.success(),
        "{}",
        String::from_utf8_lossy(&parallel.stderr)
    );
    let a: serde_json::Value = serde_json::from_slice(&serial.stdout).unwrap();
    let b: serde_json::Value = serde_json::from_slice(&parallel.stdout).unwrap();
    assert_eq!(a, b);
    assert_eq!(a["results"][0]["status"], "ok");
    assert_eq!(a["results"][0]["atom_symbols"].as_array().unwrap().len(), 9);
    assert_eq!(
        a["results"][0]["conformers_angstrom"][0]
            .as_array()
            .unwrap()
            .len(),
        9
    );
    assert_eq!(a["results"][0]["attempts"].as_array().unwrap().len(), 2);
    assert_eq!(a["results"][1]["stage"], "parse");
    assert_eq!(a["results"][2]["status"], "ok");
}

#[test]
fn rejects_bad_options_and_input_without_partial_output() {
    for (args, input) in [
        (vec!["conformer-batch", "--threads", "0"], "[]"),
        (vec!["conformer-batch", "--prune-rms", "-1"], "[]"),
        (
            vec!["conformer-batch", "--max-symmetry-mappings", "0"],
            "[]",
        ),
        (
            vec!["conformer-batch", "--max-symmetry-visits", "100000001"],
            "[]",
        ),
        (vec!["conformer-batch"], "[1]"),
    ] {
        let output = run(&args, input);
        assert!(!output.status.success());
        assert!(output.stdout.is_empty());
        assert!(!output.stderr.is_empty());
    }
}

#[test]
fn symmetry_budget_is_applied_per_molecule() {
    let input = r#"["CCO","CC(C)(C)c1cc(O)c(C(C)(C)C)cc1O"]"#;
    let options = ["conformer-batch", "--conformers", "2", "--prune-rms", "10"];
    let normal = run(&options, input);
    assert!(
        normal.status.success(),
        "{}",
        String::from_utf8_lossy(&normal.stderr)
    );
    let normal: serde_json::Value = serde_json::from_slice(&normal.stdout).unwrap();
    assert_eq!(normal["results"][1]["status"], "ok");
    let limited = run(
        &[
            "conformer-batch",
            "--conformers",
            "2",
            "--prune-rms",
            "0.5",
            "--max-symmetry-mappings",
            "1",
            "--max-symmetry-visits",
            "1",
        ],
        input,
    );
    assert!(
        limited.status.success(),
        "{}",
        String::from_utf8_lossy(&limited.stderr)
    );
    let limited: serde_json::Value = serde_json::from_slice(&limited.stdout).unwrap();
    assert_eq!(limited["results"][0]["status"], "ok");
    assert_eq!(limited["results"][1]["stage"], "configuration");
    assert!(
        limited["results"][1]["error"]
            .as_str()
            .unwrap()
            .contains("symmetry-aware pruning exceeded")
    );
}
