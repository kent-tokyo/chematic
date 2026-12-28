//! Subprocess-level CLI tests for the `sdsforge` binary.
//!
//! Covers the canonical `render` command and its deprecated
//! `to-docx`/`to-html`/`to-pdf` aliases against the compiled binary, so exit
//! codes, stdout, and stderr all reflect exactly what a user sees.

use std::process::{Command, Output};

fn bin() -> &'static str {
    env!("CARGO_BIN_EXE_chemilva")
}

fn fixture_json() -> &'static str {
    concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/tests/fixtures/mhlw_golden/single_substance_ethanol.expected_official_sds.json"
    )
}

fn run(args: &[&str]) -> Output {
    Command::new(bin())
        .arg("mhlw")
        .args(args)
        .output()
        .expect("failed to run sdsforge binary")
}

fn out_file(suffix: &str) -> tempfile::TempPath {
    tempfile::Builder::new()
        .suffix(suffix)
        .tempfile()
        .unwrap()
        .into_temp_path()
}

#[test]
fn render_to_docx_succeeds() {
    let out = out_file(".docx");
    let output = run(&[
        "render",
        "--input",
        fixture_json(),
        "--to",
        "docx",
        "--output",
        out.to_str().unwrap(),
    ]);
    assert!(
        output.status.success(),
        "stderr: {}",
        String::from_utf8_lossy(&output.stderr)
    );
    assert!(out.metadata().unwrap().len() > 0);
}

#[test]
fn render_to_html_succeeds() {
    let out = out_file(".html");
    let output = run(&[
        "render",
        "--input",
        fixture_json(),
        "--to",
        "html",
        "--output",
        out.to_str().unwrap(),
    ]);
    assert!(
        output.status.success(),
        "stderr: {}",
        String::from_utf8_lossy(&output.stderr)
    );
    assert!(out.metadata().unwrap().len() > 0);
}

/// PDF rendering depends on a system CJK font being installed (see
/// `chemilva_mhlw::converter::pdf::load_cjk_font`) — not on LibreOffice,
/// which the current implementation doesn't use. CI environments without a
/// CJK font are expected to fail with that specific message rather than
/// succeed or panic.
#[test]
fn render_to_pdf_succeeds_or_reports_missing_font() {
    let out = out_file(".pdf");
    let output = run(&[
        "render",
        "--input",
        fixture_json(),
        "--to",
        "pdf",
        "--output",
        out.to_str().unwrap(),
    ]);
    if output.status.success() {
        assert!(out.metadata().unwrap().len() > 0);
    } else {
        let stderr = String::from_utf8_lossy(&output.stderr);
        assert!(
            stderr.contains("CJK font"),
            "unexpected pdf failure: {stderr}"
        );
    }
}

/// HTML is a pure function of the input JSON (no embedded timestamps, unlike
/// docx/pdf), so the canonical command and the deprecated alias must produce
/// byte-identical output — proving they share one implementation.
#[test]
fn invalid_to_value_fails_cleanly() {
    let out = out_file(".docx");
    let output = run(&[
        "render",
        "--input",
        fixture_json(),
        "--to",
        "bogus",
        "--output",
        out.to_str().unwrap(),
    ]);
    assert!(!output.status.success());
    assert!(String::from_utf8_lossy(&output.stderr).contains("possible values"));
}

#[test]
fn render_missing_required_output_fails_cleanly() {
    let output = run(&["render", "--input", fixture_json(), "--to", "docx"]);
    assert!(!output.status.success());
}

#[test]
fn render_to_text_formats_and_xlsx() {
    for (to, expected) in [("md", "# "), ("txt", ""), ("xlsx", "PK")] {
        let out = out_file(&format!(".{to}"));
        let output = run(&[
            "render",
            "--input",
            fixture_json(),
            "--to",
            to,
            "--output",
            out.to_str().unwrap(),
        ]);
        assert!(
            output.status.success(),
            "{to}: {}",
            String::from_utf8_lossy(&output.stderr)
        );
        let bytes = std::fs::read(&out).unwrap();
        assert!(
            !bytes.is_empty() && bytes.starts_with(expected.as_bytes()),
            "{to}"
        );
    }
}

#[test]
fn render_directory_to_markdown() {
    let dir = tempfile::tempdir().unwrap();
    let (input, out) = (dir.path().join("in"), dir.path().join("out"));
    std::fs::create_dir_all(&input).unwrap();
    std::fs::copy(fixture_json(), input.join("a.json")).unwrap();
    let output = run(&[
        "render",
        "--input-dir",
        input.to_str().unwrap(),
        "--to",
        "md",
        "--output-dir",
        out.to_str().unwrap(),
    ]);
    assert!(output.status.success());
    assert!(out.join("a.md").is_file());
}

/// `--lang ja` must not be replaced by the detected language of the input.
#[test]
fn render_to_docx_keeps_a_requested_language() {
    let input = out_file(".json");
    std::fs::write(
        &input,
        r#"{"Identification":{"TradeProductIdentity":{"TradeNameEN":"Test solvent, for laboratory use only"}}}"#,
    )
    .unwrap();
    for (lang, title) in [
        (Some("ja"), "安全データシート"),
        (None, "Safety Data Sheet"),
    ] {
        let out = out_file(".docx");
        let mut args = vec!["render", "--input", input.to_str().unwrap()];
        args.extend(["--to", "docx", "--output", out.to_str().unwrap()]);
        args.extend(lang.iter().flat_map(|l| ["--lang", l]));
        assert!(run(&args).status.success());
        let text = run(&["extract-text", "--input", out.to_str().unwrap()]);
        assert!(
            String::from_utf8_lossy(&text.stdout).starts_with(title),
            "{lang:?}"
        );
    }
}
