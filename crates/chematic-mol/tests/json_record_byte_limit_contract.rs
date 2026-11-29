use chematic_mol::{
    FractParseLimits, UnixyzParseLimits, ViewmolParseLimits, parse_fract_json, parse_unixyz_json,
    parse_viewmol_json,
};

#[test]
fn json_inputs_over_the_byte_limit_are_refused_before_parsing() {
    let text = "{}";
    let fract = parse_fract_json(
        text,
        &FractParseLimits {
            max_input_bytes: 1,
            ..Default::default()
        },
    );
    assert!(fract.unwrap_err().to_string().contains("byte limit"));
    let unixyz = parse_unixyz_json(
        text,
        &UnixyzParseLimits {
            max_input_bytes: 1,
            ..Default::default()
        },
    );
    assert!(unixyz.unwrap_err().to_string().contains("byte limit"));
    let viewmol = parse_viewmol_json(
        text,
        &ViewmolParseLimits {
            max_input_bytes: 1,
            ..Default::default()
        },
    );
    assert!(viewmol.unwrap_err().to_string().contains("byte limit"));
}
