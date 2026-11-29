//! JSON input byte limits of the structured-record helpers, plus GPR atom
//! number and ID coverage checks and the GROMOS96 length-unit spelling.

use chematic_mol::{
    GprParseLimits, Gromos96LengthUnit, Gromos96ParseLimits, LpmdParseLimits,
    dlpoly_config_from_json, parse_gpr, parse_gpr_json, parse_gromos96_json, parse_lpmd_json,
};

fn tiny<T: Default>(set: impl FnOnce(&mut T)) -> T {
    let mut limits = T::default();
    set(&mut limits);
    limits
}

#[test]
fn json_helpers_refuse_inputs_over_the_byte_limit() {
    let json = "{}   ";
    let gpr = tiny(|l: &mut GprParseLimits| l.max_input_bytes = 2);
    assert!(
        parse_gpr_json(json, &gpr)
            .unwrap_err()
            .to_string()
            .contains("byte limit")
    );
    let g96 = tiny(|l: &mut Gromos96ParseLimits| l.max_input_bytes = 2);
    assert!(
        parse_gromos96_json(json, &g96)
            .unwrap_err()
            .to_string()
            .contains("byte limit")
    );
    let lpmd = tiny(|l: &mut LpmdParseLimits| l.max_input_bytes = 2);
    assert!(
        parse_lpmd_json(json, &lpmd)
            .unwrap_err()
            .to_string()
            .contains("byte limit")
    );
    let huge = " ".repeat((64 << 20) + 1);
    assert!(
        dlpoly_config_from_json(&huge)
            .unwrap_err()
            .to_string()
            .contains("byte limit")
    );
}

#[test]
fn gpr_records_need_real_elements_and_full_id_coverage() {
    let packet: serde_json::Value = serde_json::from_str(include_str!(
        "../../../validation/gpr_preservation/cases.json"
    ))
    .unwrap();
    let text = packet["valid"][0]["text"].as_str().unwrap();
    let base = parse_gpr(text).unwrap();

    let mut r = base.clone();
    r.atoms[0].atomic_number = 0;
    assert!(r.validate().unwrap_err().to_string().contains("1..118"));

    let mut r = base.clone();
    r.coordinates.pop();
    assert!(
        r.validate()
            .unwrap_err()
            .to_string()
            .contains("missing atom IDs")
    );
}

#[test]
fn gromos96_length_unit_spellings() {
    assert_eq!(
        "nm".parse::<Gromos96LengthUnit>().unwrap(),
        Gromos96LengthUnit::Nm
    );
    assert!("nanometre".parse::<Gromos96LengthUnit>().is_err());
}

#[test]
fn turbomole_cell_and_lattice_row_counts_are_checked() {
    use chematic_mol::parse_turbomole;
    let too_many = "$periodic 3\n$lattice angs\n 4 1 0\n -1 5 2\n 1 0 -6\n 1 1 1\n$coord angs\n 0 0 0 c\n$end\n";
    assert!(
        parse_turbomole(too_many)
            .unwrap_err()
            .to_string()
            .contains("too many cell")
    );
    let two_cells =
        "$coord angs\n 0 0 0 c\n$periodic 3\n$cell angs\n 4 5 6 90 60 90\n 4 5 6 90 60 90\n$end\n";
    assert!(
        parse_turbomole(two_cells)
            .unwrap_err()
            .to_string()
            .contains("one row of six")
    );
}
