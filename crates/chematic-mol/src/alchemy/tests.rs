use super::*;

const ETHANOL: &str = concat!(
    "    3 ATOMS,     2 BONDS,     0 CHARGES\n",
    "    1 C3     -0.0101   1.0000  -0.0200     0.0000\n",
    "    2 O3      1.4000   1.0000   0.0000    -0.4000\n",
    "    3 CAR     2.0000   2.0000   0.0000     0.1000\n",
    "    1     1     2  SINGLE\n",
    "    2     2     3  AROMATIC\n",
);

fn with_line(n: usize, text: &str) -> String {
    let mut lines: Vec<&str> = ETHANOL.lines().collect();
    lines[n - 1] = text;
    lines.join("\n") + "\n"
}

#[test]
fn reads_and_rewrites_byte_for_byte() {
    let r = parse_alchemy(ETHANOL).unwrap();
    assert_eq!(r.atoms.len(), 3);
    assert_eq!(r.atoms[2].atom_type, "CAR");
    assert_eq!(r.atoms[1].charge, -0.4);
    assert_eq!(r.bonds[1].kind, AlchemyBondKind::Aromatic);
    assert_eq!(write_alchemy(&r).unwrap(), ETHANOL);
    let json = r.to_json();
    assert_eq!(json["atomic_numbers"], serde_json::json!([6, 8, 6]));
    assert_eq!(AlchemyRecord::from_json(&json.to_string()).unwrap(), r);
    assert!(AlchemyRecord::from_json("{").is_err());
    for kind in [
        AlchemyBondKind::Single,
        AlchemyBondKind::Double,
        AlchemyBondKind::Triple,
        AlchemyBondKind::Aromatic,
    ] {
        let text = with_line(5, &format!("    1     1     2  {}", kind.keyword()));
        assert_eq!(parse_alchemy(&text).unwrap().bonds[0].kind, kind);
    }
}

#[test]
fn type_elements() {
    let e = |t| alchemy_type_element(t).map(|e: Element| e.atomic_number());
    assert_eq!(e("Si"), Some(14));
    assert_eq!(e("CL"), Some(17));
    assert_eq!(e("NPL3"), Some(7));
    assert_eq!(e("N3+"), Some(7));
    assert_eq!(e("O2"), Some(8));
    assert_eq!(e("NAM"), Some(7));
    // Sulfoxide and sulfone sulfur, as Open Babel writes them.
    assert_eq!(e("SO"), Some(16));
    assert_eq!(e("SO2"), Some(16));
    assert_eq!(e("DU"), None);
    assert_eq!(e("LP"), None);
    assert_eq!(e("QQ"), None);
    assert_eq!(e("CXY"), None);
    assert_eq!(e("Q3"), None);
    assert_eq!(e(""), None);
}

#[test]
fn wide_values_get_a_separating_space() {
    let mut r = parse_alchemy(ETHANOL).unwrap();
    r.atoms[0].position[0] = -12345.123456789;
    r.atoms[0].charge = 0.123456789;
    let text = write_alchemy(&r).unwrap();
    assert!(text.contains(" -12345.123456789"));
    assert_eq!(parse_alchemy(&text).unwrap(), r);
}

#[test]
fn refuses_bad_files() {
    let msg = |text: &str| parse_alchemy(text).unwrap_err().to_string();
    assert_eq!(
        msg(""),
        "Alchemy line 1: expected 'n ATOMS, m BONDS, k CHARGES'"
    );
    assert!(msg("x ATOMS, 0 BONDS, 0 CHARGES").contains("expected"));
    assert!(msg("1 ATOMS, 0 BONDS").contains("expected"));
    assert!(msg("1 ATOMS, 0 BONDS, 99999999999 CHARGES").contains("expected"));
    assert!(msg("2 ATOMS, 0 BONDS, 0 CHARGES\n1 C 0 0 0 0\n").contains("unexpected end"));
    assert!(msg(&with_line(2, "1 C3 0 0 0")).contains("line 2: expected 'serial"));
    assert!(msg(&with_line(2, "1 C3 0 x 0 0")).contains("invalid number 'x'"));
    assert!(msg(&with_line(2, "1 C3 0 inf 0 0")).contains("invalid number"));
    assert!(msg(&with_line(2, "0 C3 0 0 0 0")).contains("invalid serial '0'"));
    assert!(msg(&with_line(2, "2 C3 0 0 0 0")).contains("not unique"));
    assert!(msg(&with_line(5, "1 1 2")).contains("line 5: expected 'serial atom atom"));
    assert!(msg(&with_line(5, "1 1 1 SINGLE")).contains("two different"));
    assert!(msg(&with_line(5, "1 1 9 SINGLE")).contains("two different"));
    assert!(msg(&with_line(5, "1 1 2 QUAD")).contains("unknown bond kind 'QUAD'"));
    let small = AlchemyLimits {
        max_input_bytes: 10,
        ..AlchemyLimits::default()
    };
    assert_eq!(
        parse_alchemy_with_limits(ETHANOL, &small)
            .unwrap_err()
            .to_string(),
        "Alchemy: input byte limit exceeded"
    );
    let few = AlchemyLimits {
        max_atoms: 2,
        ..AlchemyLimits::default()
    };
    assert!(
        parse_alchemy_with_limits(ETHANOL, &few)
            .unwrap_err()
            .to_string()
            .contains("limit exceeded")
    );
}

#[test]
fn writer_refuses_bad_records() {
    let good = parse_alchemy(ETHANOL).unwrap();
    let err = |f: &dyn Fn(&mut AlchemyRecord)| {
        let mut r = good.clone();
        f(&mut r);
        write_alchemy(&r).unwrap_err().to_string()
    };
    assert!(err(&|r| r.header_rest = "a\nb".into()).contains("line break"));
    assert!(err(&|r| r.atoms[1].serial = 1).contains("unique"));
    assert!(err(&|r| r.atoms[0].serial = 0).contains("unique"));
    assert!(err(&|r| r.atoms[0].atom_type = "C 3".into()).contains("printable"));
    assert!(err(&|r| r.atoms[0].atom_type = String::new()).contains("printable"));
    assert!(err(&|r| r.atoms[0].position[1] = f64::NAN).contains("y NaN is not finite"));
    assert!(err(&|r| r.bonds[0].atoms = [1, 1]).contains("two different"));
    assert!(err(&|r| r.bonds[0].atoms = [1, 7]).contains("two different"));
    assert!(err(&|r| r.bonds[0].serial = 0).contains("two different"));
}
