use chematic_mol::parse_ccd_component;

const WATER: &str = include_str!("../../../validation/openbabel_issues/ccd/water.cif");

#[test]
fn stray_token_is_rejected() {
    let text = WATER.replacen("loop_\n", "stray\nloop_\n", 1);
    let error = parse_ccd_component(&text).unwrap_err().to_string();
    assert!(error.contains("unexpected token stray"), "{error}");
}

#[test]
fn non_alphabetic_element_symbol_is_rejected() {
    let text = WATER.replacen("H1 H 0", "H1 H9 0", 1);
    let error = parse_ccd_component(&text).unwrap_err().to_string();
    assert!(error.contains("unknown element"), "{error}");
}
