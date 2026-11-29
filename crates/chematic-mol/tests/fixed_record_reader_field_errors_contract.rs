//! DL_POLY CONFIG, Tinker XYZ, BGF and Turbomole readers name the malformed
//! field instead of guessing a value.
use chematic_mol::bgf::parse_bgf;
use chematic_mol::{parse_dlpoly_config, parse_tinker_xyz, parse_turbomole};

#[test]
fn dlpoly_config_reports_each_malformed_header_and_atom_field() {
    for (input, detail) in [
        ("title only", "missing control record"),
        ("t\nx 0\nC 1\n0 0 0\n", "invalid levcfg"),
        ("t\n0 x\nC 1\n0 0 0\n", "invalid imcon"),
        ("t\n0 0 x\nC 1\n0 0 0\n", "invalid atom count"),
        (
            "t\n0 1\n1 x 0\n0 1 0\n0 0 1\nC 1\n0 0 0\n",
            "invalid vector number",
        ),
        ("t\n0 0\nC x\n0 0 0\n", "invalid atom index"),
    ] {
        let error = parse_dlpoly_config(input).expect_err(input);
        assert_eq!(error.detail, detail, "{input:?}");
    }
}

#[test]
fn tinker_xyz_reports_each_malformed_field() {
    for (input, detail) in [
        ("x water\n", "invalid atom count"),
        ("1 t\n1 C\n", "atom row needs ID, name, x, y, z and type"),
        ("1 t\nx C 0 0 0 1\n", "invalid atom ID"),
        ("1 t\n1 C 0 y 0 1\n", "invalid coordinate"),
        ("1 t\n1 C 0 0 0 1 z\n", "invalid neighbor ID"),
    ] {
        let error = parse_tinker_xyz(input).expect_err(input);
        assert_eq!(error.detail, detail, "{input:?}");
    }
}

#[test]
fn bgf_reports_malformed_integers_and_misplaced_order_records() {
    let valid = include_str!("../../../validation/bgf/carbonyl.bgf");
    // Blank records are skipped rather than treated as content.
    let spaced = valid.replace("REMARK first remark\n", "REMARK first remark\n\n");
    assert_eq!(
        parse_bgf(&spaced).unwrap().atoms.len(),
        parse_bgf(valid).unwrap().atoms.len()
    );
    for (input, detail) in [
        (
            valid.replace("ATOM       1 CX", "ATOM       x CX"),
            "invalid atom integer",
        ),
        (
            valid.replace("CONECT     1     2", "CONECT     1     x"),
            "invalid connection/order integer",
        ),
        (
            valid.replace(
                "FORMAT CONECT (a6,12i6)\n",
                "FORMAT CONECT (a6,12i6)\nORDER      1     2\n",
            ),
            "ORDER without preceding CONECT",
        ),
        (
            valid.replace("ORDER      1     2", "ORDER      1   300"),
            "ORDER overflow",
        ),
    ] {
        let error = parse_bgf(&input).expect_err(detail);
        assert_eq!(error.detail, detail);
    }
}

#[test]
fn turbomole_reports_data_outside_groups_and_invalid_reals() {
    for (input, detail) in [
        (" 0 0 0 c\n$coord\n 0 0 0 c\n$end\n", "data outside a group"),
        ("$coord\n 0 x 0 c\n$end\n", "invalid real number"),
    ] {
        let error = parse_turbomole(input).expect_err(input);
        assert_eq!(error.detail, detail, "{input:?}");
    }
}
