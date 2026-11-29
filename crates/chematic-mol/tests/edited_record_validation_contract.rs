//! Structural validation of edited BGF, DL_POLY HISTORY and MOPAC records:
//! bad headers, metadata, per-atom fields, cell/imcon disagreement, zero cell
//! vectors, keyword-block limits and oversized JSON.

use chematic_mol::{
    bgf_record_from_json, dlpoly_history_from_json, parse_bgf, parse_dlpoly_history,
};

fn bgf() -> chematic_mol::BgfRecord {
    parse_bgf(include_str!("../../../validation/bgf/carbonyl.bgf")).unwrap()
}

fn history() -> chematic_mol::DlpolyHistory {
    parse_dlpoly_history(include_str!(
        "../../../validation/dlpoly_history/two-frames.HISTORY"
    ))
    .unwrap()
}

#[test]
fn edited_bgf_records_are_validated() {
    let mut r = bgf();
    r.version = 199;
    assert!(r.validate().unwrap_err().to_string().contains("BIOGRF 200"));

    let mut r = bgf();
    r.remarks.push("tab\there".to_string());
    assert!(
        r.validate()
            .unwrap_err()
            .to_string()
            .contains("printable ASCII")
    );

    let mut r = bgf();
    r.atoms[0].lone_pairs = 100;
    assert!(r.validate().unwrap_err().to_string().contains("lone_pairs"));

    let mut r = bgf();
    r.atoms[0].chain = "a".to_string();
    assert!(r.validate().unwrap_err().to_string().contains("chain"));
}

#[test]
fn edited_dlpoly_history_records_are_validated() {
    let mut g = history();
    g.keytrj = 3;
    assert!(g.validate().unwrap_err().to_string().contains("keytrj"));

    let mut g = history();
    let had_cell = g.frames[0].cell_vectors.is_some();
    g.frames[0].cell_vectors = if had_cell {
        None
    } else {
        Some([[1.0, 0.0, 0.0]; 3])
    };
    assert!(g.validate().unwrap_err().to_string().contains("imcon"));

    let mut g = history();
    if g.imcon == 0 {
        g.imcon = 3;
        for f in &mut g.frames {
            f.cell_vectors = Some([[10.0, 0.0, 0.0], [0.0, 10.0, 0.0], [0.0, 0.0, 10.0]]);
        }
    }
    g.frames[0].cell_vectors = Some([[0.0; 3], [0.0, 10.0, 0.0], [0.0, 0.0, 10.0]]);
    assert!(
        g.validate()
            .unwrap_err()
            .to_string()
            .contains("zero cell vector")
    );
}

#[test]
fn oversized_record_json_is_refused_before_parsing() {
    let json = " ".repeat((64 << 20) + 1);
    assert!(
        bgf_record_from_json(&json)
            .unwrap_err()
            .to_string()
            .contains("byte limit")
    );
    assert!(
        dlpoly_history_from_json(&json)
            .unwrap_err()
            .to_string()
            .contains("byte limit")
    );
}

fn mopac_deck(keywords: &str) -> String {
    format!("{keywords}\ntitle\ncomment\nC 0 0 0 1 0 0\nO 1.4 1 0.2 0 -0.5 1\n\n")
}

#[test]
fn edited_mopac_keyword_blocks_are_validated_on_write() {
    use chematic_mol::{parse_mopac_cartesian, write_mopac_cartesian};
    let base = parse_mopac_cartesian(&mopac_deck("PM7 XYZ")).unwrap();
    let refuse = |keywords: String, expected: &str| {
        let mut g = base.clone();
        g.keywords = keywords;
        let err = write_mopac_cartesian(&g).unwrap_err().to_string();
        assert!(err.contains(expected), "{expected}: {err}");
    };
    refuse("PM7 \u{7} XYZ".to_string(), "control");
    refuse(
        format!("PM7 {}", "X".repeat(70_000)),
        "combined keyword byte limit",
    );
    refuse(
        std::iter::repeat_n("PM7 +", 64)
            .chain(["XYZ"])
            .collect::<Vec<_>>()
            .join("\n"),
        "line count limit",
    );
    refuse(format!("PM7 {}", "X".repeat(20_000)), "line length limit");
}
