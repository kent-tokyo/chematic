//! `chematic trajectory-convert` against the MDAnalysis-written fixtures.
use serde_json::Value;
use std::path::PathBuf;
use std::process::Command;

fn fixture(name: &str) -> String {
    format!(
        "{}/../chematic-trajectory/tests/fixtures/{name}",
        env!("CARGO_MANIFEST_DIR")
    )
}

fn convert(input: &str, from: &str, to: &str, output: Option<&PathBuf>) -> (bool, Vec<u8>, String) {
    let mut cmd = Command::new(env!("CARGO_BIN_EXE_chematic"));
    cmd.args([
        "trajectory-convert",
        "--input-format",
        from,
        "--output-format",
        to,
        "-i",
        input,
    ]);
    if let Some(path) = output {
        cmd.args(["-o", path.to_str().unwrap()]);
    }
    let out = cmd.output().unwrap();
    (
        out.status.success(),
        out.stdout,
        String::from_utf8_lossy(&out.stderr).into_owned(),
    )
}

#[test]
fn trr_and_dcd_read_like_mdanalysis_and_round_trip() {
    let oracle: Value =
        serde_json::from_str(&std::fs::read_to_string(fixture("mda-3frames.json")).unwrap())
            .unwrap();
    let dir = std::env::temp_dir().join(format!("chematic-traj-cli-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    for (file, key) in [("mda-3frames.trr", "trr"), ("mda-3frames.dcd", "dcd")] {
        let (ok, out, err) = convert(&fixture(file), key, "json", None);
        assert!(ok, "{err}");
        let frames: Value = serde_json::from_slice(&out).unwrap();
        let frames = frames.as_array().unwrap();
        let expected = oracle[key].as_array().unwrap();
        assert_eq!(frames.len(), expected.len());
        for (got, want) in frames.iter().zip(expected) {
            let got = got["positions"].as_array().unwrap();
            let want = want["positions"].as_array().unwrap();
            for (p, q) in got.iter().zip(want) {
                for k in 0..3 {
                    let d = p[k].as_f64().unwrap() - q[k].as_f64().unwrap();
                    assert!(d.abs() < 1e-5, "{file}");
                }
            }
        }
        // JSON -> same format -> JSON gives the same frames.
        let json_path = dir.join(format!("{key}.json"));
        std::fs::write(&json_path, &out).unwrap();
        let bin_path = dir.join(format!("again.{key}"));
        let (ok, _, err) = convert(json_path.to_str().unwrap(), "json", key, Some(&bin_path));
        assert!(ok, "{err}");
        let (ok, again, err) = convert(bin_path.to_str().unwrap(), key, "json", None);
        assert!(ok, "{err}");
        assert_eq!(
            serde_json::from_slice::<Value>(&again).unwrap(),
            serde_json::from_slice::<Value>(&out).unwrap()
        );
    }
}

#[test]
fn refuses_unknown_formats_and_bad_json() {
    let (ok, _, err) = convert(&fixture("mda-3frames.trr"), "pdb", "json", None);
    assert!(!ok && err.contains("unknown trajectory format"), "{err}");
    let dir = std::env::temp_dir().join(format!("chematic-traj-cli-bad-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    for (name, text, msg) in [
        ("a.json", "{}", "array of frames"),
        ("b.json", "[{}]", "positions"),
        ("c.json", "not json", "invalid JSON"),
        (
            "d.json",
            "[{\"positions\": [[0,0,0]], \"cell\": 3}]",
            "invalid cell",
        ),
        ("e.json", "[{\"positions\": 3}]", "invalid frame array"),
    ] {
        let path = dir.join(name);
        std::fs::write(&path, text).unwrap();
        let (ok, _, err) = convert(path.to_str().unwrap(), "json", "xtc", None);
        assert!(!ok && err.contains(msg), "{name}: {err}");
    }
    let mut cmd = Command::new(env!("CARGO_BIN_EXE_chematic"));
    let out = cmd
        .args([
            "trajectory-convert",
            "--input-format",
            "dcd",
            "--output-format",
            "json",
        ])
        .args([
            "-i",
            &fixture("mda-3frames.dcd"),
            "--dcd-cell-angles",
            "radians",
        ])
        .output()
        .unwrap();
    assert!(!out.status.success());
}

#[test]
fn dcd_refuses_a_rotated_cell_and_names_xtc_or_trr() {
    let dir = std::env::temp_dir().join(format!("chematic-traj-cli-rot-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let input = dir.join("rotated.json");
    std::fs::write(
        &input,
        r#"[{"positions":[[0,0,0],[0,8,0]],"cell":[[0,10,0],[-20,0,0],[0,0,30]],"step":0,"time_ps":0}]"#,
    )
    .unwrap();
    let output = dir.join("rotated.dcd");
    let (ok, _, err) = convert(input.to_str().unwrap(), "json", "dcd", Some(&output));
    assert!(
        !ok && err.contains("standard orientation") && err.contains("XTC or TRR"),
        "{err}"
    );
    assert!(!output.exists());
    for format in ["xtc", "trr"] {
        let path = dir.join(format!("rotated.{format}"));
        let (ok, _, err) = convert(input.to_str().unwrap(), "json", format, Some(&path));
        assert!(ok, "{format}: {err}");
    }
}

#[test]
fn dcd_metadata_loss_requires_acknowledgement_and_reports_each_field() {
    let dir = std::env::temp_dir().join(format!("chematic-traj-cli-loss-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let input = dir.join("frames.json");
    let output = dir.join("frames.dcd");
    std::fs::write(
        &input,
        r#"[{"positions":[[0,0,0]],"step":4,"time_ps":1.25},{"positions":[[1,0,0]],"step":5}]"#,
    )
    .unwrap();
    std::fs::write(&output, b"keep existing file").unwrap();
    let run = |acknowledge: bool| {
        let mut cmd = Command::new(env!("CARGO_BIN_EXE_chematic"));
        cmd.args([
            "trajectory-convert",
            "--input-format",
            "json",
            "--output-format",
            "dcd",
            "-i",
        ])
        .arg(&input)
        .arg("-o")
        .arg(&output);
        if acknowledge {
            cmd.arg("--allow-metadata-loss");
        }
        cmd.output().unwrap()
    };
    let rejected = run(false);
    assert!(!rejected.status.success());
    assert!(String::from_utf8_lossy(&rejected.stderr).contains("--allow-metadata-loss"));
    assert_eq!(std::fs::read(&output).unwrap(), b"keep existing file");
    let accepted = run(true);
    let stderr = String::from_utf8_lossy(&accepted.stderr);
    assert!(accepted.status.success(), "{stderr}");
    for loss in ["frame 0 step", "frame 0 time_ps", "frame 1 step"] {
        assert!(stderr.contains(loss), "missing {loss}: {stderr}");
    }
    assert_eq!(stderr.matches("metadata loss:").count(), 3);
    let (ok, json, err) = convert(output.to_str().unwrap(), "auto", "json", None);
    assert!(ok, "{err}");
    assert_eq!(
        serde_json::from_slice::<Value>(&json)
            .unwrap()
            .as_array()
            .unwrap()
            .len(),
        2
    );
}

#[test]
fn rejects_wrong_json_metadata_types_instead_of_dropping_them() {
    let dir = std::env::temp_dir().join(format!("chematic-traj-cli-types-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    for (field, value) in [("time_ps", "\"not a time\""), ("step", "1.5")] {
        let input = dir.join(format!("{field}.json"));
        std::fs::write(
            &input,
            format!("[{{\"positions\":[[0,0,0]],\"{field}\":{value}}}]"),
        )
        .unwrap();
        let (ok, _, err) = convert(input.to_str().unwrap(), "json", "json", None);
        assert!(!ok && err.contains(&format!("invalid {field}")), "{err}");
    }
    let (ok, _, err) = convert(&fixture("mda-3frames.json"), "auto", "json", None);
    assert!(
        !ok && err.contains("unrecognized trajectory header"),
        "{err}"
    );
}

#[test]
fn auto_detects_each_binary_format() {
    for file in ["mda-9.xtc", "mda-3frames.trr", "mda-3frames.dcd"] {
        let (ok, out, err) = convert(&fixture(file), "auto", "json", None);
        assert!(ok, "{file}: {err}");
        assert!(
            !serde_json::from_slice::<Value>(&out)
                .unwrap()
                .as_array()
                .unwrap()
                .is_empty()
        );
    }
}
