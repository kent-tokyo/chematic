use super::*;

/// Gaussian 16 layout, shortened from a water MP2/STO-3G checkpoint; the
/// `Total Energy` token is one that an `f64` reformat changes in the last
/// digit (…517 → …516).
const WATER: &str = "\
Water                                                                   
SP        RMP2-FC                                                     STO-3G              
Number of atoms                            I                3
Full Title                                 C   N=           1
Water       
Route                                      C   N=           4
#P MP2/STO-3G Density Pop=(Full,NaturalOrbitals)
Charge                                     I                0
Multiplicity                               I                1
Atomic numbers                             I   N=           3
           8           1           1
Current cartesian coordinates              R   N=           9
 -1.23259516E-32  0.00000000E+00  2.25178583E-01 -9.86076132E-32  1.49411036E+00
 -9.00714333E-01 -1.82975747E-16 -1.49411036E+00 -9.00714333E-01
Atom Types                                 C   N=           3
                                    
Total Energy                               R     -7.500228212778517E+01
Mulliken Charges                           R   N=           3
 -3.30237804E-01  1.65118902E-01  1.65118902E-01
Is linear                                  L                F
Flags                                      L   N=           3
TFT
";

#[test]
fn reads_sections_and_typed_values() {
    let record = parse_fchk(WATER).unwrap();
    assert_eq!(record.title.trim_end(), "Water");
    assert!(record.job_line.starts_with("SP        RMP2-FC"));
    assert_eq!(record.sections.len(), 12);
    assert_eq!(record.charge().unwrap(), Some(0));
    assert_eq!(record.multiplicity().unwrap(), Some(1));
    assert_eq!(record.total_energy().unwrap(), Some(-75.002_282_127_785_17));
    assert_eq!(record.atomic_numbers().unwrap(), Some(&[8, 1, 1][..]));
    assert_eq!(
        record.section("Route"),
        Some(&FchkValue::CharacterArray(vec![
            "#P MP2/STO-3".into(),
            "G Density Po".into(),
            "p=(Full,Natu".into(),
            "ralOrbitals)".into(),
        ]))
    );
    assert_eq!(
        record.section("Is linear"),
        Some(&FchkValue::Logical(false))
    );
    assert_eq!(
        record.section("Flags"),
        Some(&FchkValue::LogicalArray(vec![true, false, true]))
    );
    let charges = record.real_array("Mulliken Charges").unwrap().unwrap();
    assert_eq!(charges, [-0.330_237_804, 0.165_118_902, 0.165_118_902]);
    let geometry = record.geometry().unwrap();
    assert_eq!(
        geometry.elements,
        [
            chematic_core::Element::O,
            chematic_core::Element::H,
            chematic_core::Element::H
        ]
    );
    assert!((geometry.positions[1][1] - 1.494_110_36 * FCHK_BOHR_ANGSTROM).abs() < 1e-15);
}

#[test]
fn round_trips_byte_for_byte() {
    let record = parse_fchk(WATER).unwrap();
    assert_eq!(write_fchk(&record).unwrap(), WATER);
    let crlf = WATER.replace('\n', "\r\n");
    assert_eq!(parse_fchk(&crlf).unwrap(), record);
}

#[test]
fn json_record_round_trips_and_refuses_bad_edits() {
    let record = parse_fchk(WATER).unwrap();
    let json = serde_json::to_string(&record).unwrap();
    assert_eq!(
        parse_fchk_json(&json, &FchkLimits::default()).unwrap(),
        record
    );
    let duplicate = json.replacen("{\"title\"", "{\"title\":\"x\",\"title\"", 1);
    assert!(parse_fchk_json(&duplicate, &FchkLimits::default()).is_err());

    let energy = record
        .sections
        .iter()
        .position(|s| s.name == "Total Energy")
        .unwrap();
    let mut edited = record.clone();
    edited.sections[energy].value = FchkValue::Real("NaN".into());
    assert!(write_fchk(&edited).is_err());
    edited.sections[energy].value = FchkValue::Real("-75.0".into());
    let text = write_fchk(&edited).unwrap();
    assert!(
        text.contains("Total Energy                               R                      -75.0\n")
    );
    assert_eq!(
        parse_fchk(&text).unwrap().total_energy().unwrap(),
        Some(-75.0)
    );
    edited.sections[0].name = "x".repeat(41);
    assert!(write_fchk(&edited).is_err());
    let mut wide = record.clone();
    wide.sections.push(FchkSection {
        name: "Labels".into(),
        value: FchkValue::CharacterArray(vec!["thirteen-char".into()]),
    });
    assert!(write_fchk(&wide).is_err());
}

#[test]
fn malformed_files_are_refused_with_lines() {
    let short = WATER.replace(
        "           8           1           1\n",
        "           8           1\n",
    );
    let err = parse_fchk(&short).unwrap_err();
    assert!(
        err.message.contains("invalid integer") || err.message.contains("values"),
        "{err}"
    );
    let bad_real = WATER.replace("-3.30237804E-01", "-3.30237804X-01");
    assert_eq!(parse_fchk(&bad_real).unwrap_err().line, 19);
    let hollerith = WATER.replace(
        "Is linear                                  L",
        "Is linear                                  H",
    );
    assert!(
        parse_fchk(&hollerith)
            .unwrap_err()
            .message
            .contains("Hollerith")
    );
    let truncated = &WATER[..WATER.find("TFT").unwrap()];
    assert!(parse_fchk(truncated).is_err());
    assert!(parse_fchk("only a title\n").is_err());
    let garbage = WATER.replace("Charge                                     I", "Charge");
    assert_eq!(parse_fchk(&garbage).unwrap_err().line, 8);
    let limits = FchkLimits {
        max_array_len: 2,
        ..FchkLimits::default()
    };
    assert!(parse_fchk_with_limits(WATER, &limits).is_err());
}

#[test]
fn geometry_refuses_mismatches_and_dummy_atoms() {
    let mut record = parse_fchk(WATER).unwrap();
    let numbers = record
        .sections
        .iter()
        .position(|s| s.name == "Atomic numbers")
        .unwrap();
    record.sections[numbers].value = FchkValue::IntegerArray(vec![8, 1, 0]);
    assert!(
        record
            .geometry()
            .unwrap_err()
            .message
            .contains("atomic number 0")
    );
    record.sections[numbers].value = FchkValue::IntegerArray(vec![8, 1]);
    assert!(record.geometry().is_err());
    record.sections.retain(|s| s.name != "Atomic numbers");
    assert!(record.geometry().is_err());
    assert_eq!(record.atomic_numbers().unwrap(), None);
}

#[test]
fn accessors_refuse_the_wrong_section_type() {
    let mut record = parse_fchk(WATER).unwrap();
    assert!(record.sections.iter().any(|s| s.value.is_array()));
    assert!(!FchkValue::Integer(1).is_array());
    for section in &mut record.sections {
        section.value = match section.name.as_str() {
            "Charge" | "Total Energy" | "Atomic numbers" | "Current cartesian coordinates" => {
                FchkValue::Logical(true)
            }
            _ => continue,
        };
    }
    assert!(record.charge().is_err());
    assert!(record.total_energy().is_err());
    assert!(record.atomic_numbers().is_err());
    let err = record.coordinates_bohr().unwrap_err();
    assert_eq!(
        err.to_string(),
        "fchk: section 'Current cartesian coordinates' is not a real array"
    );
    let mut record = parse_fchk(WATER).unwrap();
    for section in &mut record.sections {
        if section.name == "Current cartesian coordinates" {
            section.value = FchkValue::RealArray(vec!["1.0".into(), "2.0".into()]);
        }
    }
    assert!(record.coordinates_bohr().is_err());
    assert!(record.geometry().is_err());
    record.sections.clear();
    assert_eq!(record.charge().unwrap(), None);
    assert_eq!(record.total_energy().unwrap(), None);
    assert_eq!(record.coordinates_bohr().unwrap(), None);
    assert!(record.geometry().is_err());
}

#[test]
fn header_and_value_errors() {
    let err = parse_fchk(&WATER.replace(
        "Is linear                                  L                F",
        "Is linear                                  L                Q",
    ))
    .unwrap_err();
    assert_eq!(err.to_string(), "fchk line 20: invalid logical 'Q'");
    let bad_code = WATER.replace(
        "Multiplicity                               I",
        "Multiplicity                               X",
    );
    assert!(parse_fchk(&bad_code).is_err());
    let no_gap = WATER.replace(
        "Multiplicity                               I",
        "Multiplicity                            ABCI",
    );
    assert!(parse_fchk(&no_gap).is_err());
    let underflow = WATER.replace("-7.500228212778517E+01", "1.0E-999");
    assert!(parse_fchk(&underflow).is_err());
    let short_logicals = WATER.replace(
        "Flags                                      L   N=           3\nTFT\n",
        "Flags                                      L   N=           3\nTF\n",
    );
    assert!(parse_fchk(&short_logicals).is_err());
    let wide_chars = WATER.replace(
        "Atom Types                                 C   N=           3",
        "Atom Types                                 C   N=           1",
    );
    assert!(parse_fchk(&wide_chars).is_err());
    let truncated = WATER.replace(
        " -9.00714333E-01 -1.82975747E-16 -1.49411036E+00 -9.00714333E-01\n",
        "",
    );
    assert!(parse_fchk(&truncated).is_err());
    let blank = WATER.replace("Charge  ", "\nCharge  ");
    assert_eq!(parse_fchk(&blank).unwrap().charge().unwrap(), Some(0));
    let limits = FchkLimits {
        max_input_bytes: 10,
        ..FchkLimits::default()
    };
    assert!(parse_fchk_with_limits(WATER, &limits).is_err());
    assert!(parse_fchk_json(&"x".repeat(20), &limits).is_err());
}

#[test]
fn writer_refuses_values_that_do_not_fit() {
    let record = parse_fchk(WATER).unwrap();
    let mut bad = record.clone();
    bad.title = "two\nlines".into();
    assert!(write_fchk(&bad).is_err());
    let mut bad = record.clone();
    bad.sections[0].value = FchkValue::Integer(1_234_567_890_123);
    assert!(write_fchk(&bad).is_err());
    let mut bad = record.clone();
    bad.sections[0].value = FchkValue::Real("1.0 E+00".into());
    assert!(write_fchk(&bad).is_err());
    let mut bad = record.clone();
    bad.sections[0].value = FchkValue::Character("x".repeat(100));
    assert!(write_fchk(&bad).is_err());
    let mut ok = record.clone();
    ok.sections[0].value = FchkValue::Character("text".into());
    ok.sections[1].value = FchkValue::Real("1.5E+00".into());
    let text = write_fchk(&ok).unwrap();
    assert_eq!(parse_fchk(&text).unwrap(), ok);
}

#[test]
fn refusals_name_the_exact_cause() {
    let message = |text: &str| parse_fchk(text).unwrap_err().message;
    // No final newline is still a complete file.
    assert_eq!(
        parse_fchk(WATER.trim_end_matches('\n'))
            .unwrap()
            .sections
            .len(),
        12
    );
    let limits = FchkLimits {
        max_sections: 1,
        ..FchkLimits::default()
    };
    assert_eq!(
        parse_fchk_with_limits(WATER, &limits).unwrap_err().message,
        "section limit exceeded"
    );
    let header = "Atomic numbers                             I   N=           3";
    assert_eq!(
        message(&WATER.replace(header, &header.replace("  3", "  x"))),
        "invalid array length"
    );
    let charge = "Charge                                     I                0";
    assert!(
        parse_fchk(&WATER.replace(charge, "Charge                                     I    0"))
            .is_err()
    );
    // An array still open at end of file.
    let end = WATER.find("Mulliken Charges").unwrap();
    let open = format!(
        "{}Mulliken Charges                           R   N=           3\n -3.3E-01\n",
        &WATER[..end]
    );
    assert!(message(&open).contains("array ends after 1 of 3 values"));
    assert_eq!(
        message(&WATER.replace(
            "           8           1           1",
            "           8           x           1"
        )),
        "invalid integer 'x'"
    );
    let chars = format!(
        "{}Labels                                     C   N=          11\nabc\n",
        &WATER[..end]
    );
    assert_eq!(message(&chars), "character array is truncated");
}
