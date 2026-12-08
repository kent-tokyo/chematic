use std::{
    fs,
    path::{Path, PathBuf},
    process::{Command, Output},
    sync::atomic::{AtomicUsize, Ordering},
};

static NEXT: AtomicUsize = AtomicUsize::new(0);
struct TestDir(PathBuf);
impl TestDir {
    fn new() -> Self {
        let path = std::env::temp_dir().join(format!(
            "chematic-xtc-cli-{}-{}",
            std::process::id(),
            NEXT.fetch_add(1, Ordering::Relaxed)
        ));
        fs::create_dir(&path).unwrap();
        Self(path)
    }
    fn path(&self, name: &str) -> PathBuf {
        self.0.join(name)
    }
}
impl Drop for TestDir {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.0);
    }
}
fn run(input: &Path, output: &Path, elements: &Path, extra: &[&str]) -> Output {
    Command::new(env!("CARGO_BIN_EXE_chematic"))
        .args(["trajectory-xtc-to-extxyz", "--input"])
        .arg(input)
        .arg("--output")
        .arg(output)
        .arg("--elements")
        .arg(elements)
        .args(extra)
        .output()
        .unwrap()
}
fn prepare() -> (TestDir, PathBuf, PathBuf, PathBuf) {
    let dir = TestDir::new();
    let input = dir.path("in.xtc");
    let output = dir.path("out.xyz");
    let elements = dir.path("elements.txt");
    fs::write(
        &input,
        include_bytes!("../../chematic-trajectory/tests/fixtures/mda-20.xtc"),
    )
    .unwrap();
    fs::write(&elements, "C ".repeat(20)).unwrap();
    (dir, input, output, elements)
}
#[test]
fn converts_external_xtc_fixture_without_losing_cell_or_time() {
    let (_dir, input, output, elements) = prepare();
    let result = run(&input, &output, &elements, &[]);
    assert!(
        result.status.success(),
        "{}",
        String::from_utf8_lossy(&result.stderr)
    );
    let text = fs::read_to_string(output).unwrap();
    let parsed = chematic_mol::parse_extxyz_all(&text).unwrap();
    let oracle: serde_json::Value = serde_json::from_str(include_str!(
        "../../chematic-trajectory/tests/fixtures/xtc-oracle.json"
    ))
    .unwrap();
    let case = oracle["cases"]
        .as_array()
        .unwrap()
        .iter()
        .find(|c| c["natoms"] == 20)
        .unwrap();
    let expected = case["frames"].as_array().unwrap();
    assert_eq!(parsed.len(), expected.len());
    for (frame, reference) in parsed.iter().zip(expected) {
        assert_eq!(frame.atoms.len(), 20);
        assert!(frame.lattice.is_some());
        assert!(frame.info.iter().all(|(key, _)| key != "pbc"));
        let info = |key: &str| frame.info.iter().find(|(k, _)| k == key).unwrap().1.clone();
        assert_eq!(info("xtc_precision_per_nm").parse::<f64>().unwrap(), 1000.);
        assert_eq!(
            info("step").parse::<i64>().unwrap(),
            reference["step"].as_i64().unwrap()
        );
        assert!(
            (info("time_ps").parse::<f64>().unwrap() - reference["time_ps"].as_f64().unwrap())
                .abs()
                < 1e-4
        );
        for (atom, point) in frame
            .atoms
            .iter()
            .zip(reference["coords_angstrom"].as_array().unwrap())
        {
            for (actual, expected) in [atom.x, atom.y, atom.z]
                .iter()
                .zip(point.as_array().unwrap())
            {
                assert!((actual - expected.as_f64().unwrap()).abs() < 0.006);
            }
        }
    }
}
#[test]
fn failed_conversions_leave_no_output_and_never_overwrite() {
    let (dir, input, output, elements) = prepare();
    for args in [
        vec!["--max-frames", "1"],
        vec!["--max-input-bytes", "32"],
        vec!["--max-output-bytes", "10"],
    ] {
        assert!(!run(&input, &output, &elements, &args).status.success());
        assert!(!output.exists());
    }
    fs::write(&elements, "C O").unwrap();
    assert!(!run(&input, &output, &elements, &[]).status.success());
    assert!(!output.exists());
    fs::write(&elements, "C ".repeat(20)).unwrap();
    fs::write(&output, "keep me").unwrap();
    assert!(!run(&input, &output, &elements, &[]).status.success());
    assert_eq!(fs::read_to_string(&output).unwrap(), "keep me");
    assert!(!fs::read_dir(&dir.0).unwrap().any(|entry| {
        entry
            .unwrap()
            .file_name()
            .to_string_lossy()
            .ends_with(".tmp")
    }));
}

#[test]
fn raw_xtc_does_not_invent_precision_metadata() {
    let dir = TestDir::new();
    let input = dir.path("raw.xtc");
    let output = dir.path("out.xyz");
    let elements = dir.path("elements.txt");
    fs::write(
        &input,
        include_bytes!("../../chematic-trajectory/tests/fixtures/mda-9.xtc"),
    )
    .unwrap();
    fs::write(&elements, "C ".repeat(9)).unwrap();
    let result = run(&input, &output, &elements, &[]);
    assert!(
        result.status.success(),
        "{}",
        String::from_utf8_lossy(&result.stderr)
    );
    let text = fs::read_to_string(output).unwrap();
    let frames = chematic_mol::parse_extxyz_all(&text).unwrap();
    assert!(!frames.is_empty());
    assert!(frames.iter().all(|frame| {
        frame
            .info
            .iter()
            .all(|(key, _)| key != "xtc_precision_per_nm")
    }));
}

#[test]
fn periodicity_is_only_emitted_when_explicitly_supplied() {
    let (dir, input, _, elements) = prepare();
    for (name, values, expected) in [
        ("nonperiodic.xyz", "F F F", "F F F"),
        ("mixed.xyz", "T F T", "T F T"),
        ("periodic.xyz", "t t t", "T T T"),
    ] {
        let output = dir.path(name);
        let result = run(&input, &output, &elements, &["--pbc", values]);
        assert!(
            result.status.success(),
            "{}",
            String::from_utf8_lossy(&result.stderr)
        );
        let frames = chematic_mol::parse_extxyz_all(&fs::read_to_string(output).unwrap()).unwrap();
        assert!(
            frames
                .iter()
                .all(|f| f.info.iter().any(|(k, v)| k == "pbc" && v == expected))
        );
    }
    for (name, values) in [
        ("bad1.xyz", "T F"),
        ("bad2.xyz", "T X F"),
        ("bad3.xyz", "T,T,T"),
    ] {
        let output = dir.path(name);
        assert!(
            !run(&input, &output, &elements, &["--pbc", values])
                .status
                .success()
        );
        assert!(!output.exists());
    }
}

#[test]
fn refuses_bad_limits_element_files_and_empty_input() {
    let (dir, input, output, elements) = prepare();
    let fails = |r: Output, needle: &str| {
        assert!(!r.status.success());
        let stderr = String::from_utf8_lossy(&r.stderr);
        assert!(stderr.contains(needle), "{stderr}");
    };
    fails(
        run(&input, &output, &elements, &["--max-atoms", "0"]),
        "max-atoms",
    );
    fails(
        run(&input, &output, &dir.path("missing.txt"), &[]),
        "open elements",
    );
    let empty_elements = dir.path("empty.txt");
    fs::write(&empty_elements, "  \n").unwrap();
    fails(
        run(&input, &output, &empty_elements, &[]),
        "invalid element count",
    );
    let long_elements = dir.path("long.txt");
    fs::write(&long_elements, "C ".repeat(100)).unwrap();
    fails(
        run(&input, &output, &long_elements, &["--max-atoms", "20"]),
        "byte limit",
    );
    fails(run(&input, &output, &dir.0, &[]), "read elements");
    let empty = dir.path("empty.xtc");
    fs::write(&empty, b"").unwrap();
    fails(run(&empty, &output, &elements, &[]), "no frames");
    assert!(!output.exists());
}
