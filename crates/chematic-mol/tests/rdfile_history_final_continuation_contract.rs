//! An RDfile datum folded at column 81 must continue on the next row, and a
//! DL_POLY HISTORY real field must parse as a number.
use chematic_mol::*;
use serde_json::Value;

#[test]
fn rdfile_datum_folded_on_its_last_row_is_refused() {
    let text = format!(
        "$RDFILE 1\n$DATM\n$MIREG 1\n$DTYPE x\n$DATUM {}+\n",
        "a".repeat(73)
    );
    let Err(error) = parse_rdfile(&text) else {
        panic!("dangling continuation must fail");
    };
    assert!(
        error
            .to_string()
            .contains("missing final data continuation"),
        "{error}"
    );
}

#[test]
fn dlpoly_history_real_field_with_letters_is_invalid() {
    let packet: Value = serde_json::from_str(include_str!(
        "../../../validation/dlpoly_history/cases.json"
    ))
    .unwrap();
    let input = packet["valid"][0]["input"].as_str().unwrap();
    assert!(parse_dlpoly_history(input).is_ok());
    let bad = input.replacen("12.011", "12.0x1", 1);
    let Err(error) = parse_dlpoly_history(&bad) else {
        panic!("malformed real must fail");
    };
    assert!(error.to_string().contains("invalid real field"), "{error}");
}
