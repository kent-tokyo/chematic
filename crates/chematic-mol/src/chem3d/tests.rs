use super::*;

const ACETONITRILE: &str = concat!(
    "4\n",
    "C   1       1.0143   -0.0173   -0.0975    64     2     4\n",
    "C   2       2.5343   -0.0173   -0.0975    62     1     3\n",
    "N   3       3.7952   -0.0173   -0.0975    71     2\n",
    "Na  4      -2.4707    3.7023    2.9935     9\n",
);

fn with_line(n: usize, text: &str) -> String {
    let mut lines: Vec<&str> = ACETONITRILE.lines().collect();
    lines[n - 1] = text;
    lines.join("\n") + "\n"
}

#[test]
fn reads_and_rewrites_byte_for_byte() {
    let r = parse_chem3d(ACETONITRILE).unwrap();
    assert_eq!(r.atoms.len(), 4);
    assert_eq!(r.atoms[3].symbol, "Na");
    assert_eq!(r.atoms[0].atom_type, Some(64));
    assert_eq!(r.atoms[0].neighbors, [2, 4]);
    assert_eq!(r.bonds(), [[0, 1], [0, 3], [1, 2]]);
    assert_eq!(write_chem3d(&r).unwrap(), ACETONITRILE);
    let json = r.to_json();
    assert_eq!(json["atomic_numbers"], serde_json::json!([6, 6, 7, 11]));
    assert_eq!(json["bonds"], serde_json::json!([[0, 1], [0, 3], [1, 2]]));
    assert_eq!(Chem3dRecord::from_json(&json.to_string()).unwrap(), r);
    assert!(Chem3dRecord::from_json("{").is_err());
}

#[test]
fn reads_tabs_crlf_zero_neighbors_and_header_text() {
    let text = " 2 cell\r\nC\t1\t0.5\t0\t0\t2\t2\t0\r\nC12\t2\t1.9\t0\t0\t2\t1\t0\r\n\r\n";
    let r = parse_chem3d(text).unwrap();
    assert_eq!(r.header_rest, " cell");
    assert_eq!(r.atoms[0].neighbors, [2]);
    assert_eq!(r.atoms[1].position, [1.9, 0.0, 0.0]);
    assert_eq!(r.bonds(), [[0, 1]]);
    let bare = parse_chem3d("1\nI 1 0 0 0\n").unwrap();
    assert_eq!(bare.atoms[0].atom_type, None);
    assert_eq!(
        write_chem3d(&bare).unwrap(),
        "1\nI   1       0.0000    0.0000    0.0000\n"
    );
    let written = write_chem3d(&r).unwrap();
    assert!(written.starts_with("2 cell\nC   1       0.5000"));
    assert_eq!(parse_chem3d(&written).unwrap(), r);
    assert_eq!(
        chem3d_symbol_element("C12").map(|e| e.atomic_number()),
        Some(6)
    );
    assert_eq!(chem3d_symbol_element("Lp"), None);
    assert_eq!(chem3d_symbol_element("1"), None);
}

#[test]
fn wide_values_get_a_separating_space() {
    let mut r = parse_chem3d(ACETONITRILE).unwrap();
    r.atoms[0].position[0] = -12345.123456789;
    r.atoms[0].atom_type = Some(-1234567);
    r.atoms[1].neighbors = vec![1, 3, 1];
    let text = write_chem3d(&r).unwrap();
    assert!(text.contains("  -12345.123456789"));
    assert!(text.contains(" -1234567"));
    assert_eq!(parse_chem3d(&text).unwrap(), r);
    assert_eq!(r.bonds(), [[0, 1], [0, 3], [1, 2]]);
}

#[test]
fn refuses_bad_files() {
    let msg = |text: &str| parse_chem3d(text).unwrap_err().to_string();
    assert_eq!(msg(""), "Chem3D line 1: expected the atom count");
    assert!(msg("x\n").contains("atom count"));
    assert!(msg("2\nC 1 0 0 0 2\n").contains("line 2: unexpected end"));
    assert!(msg(&with_line(2, "C 1 0 0")).contains("line 2: expected 'symbol"));
    assert!(msg(&with_line(2, "C x 0 0 0 2")).contains("invalid serial 'x'"));
    assert!(msg(&with_line(2, "C 0 0 0 0 2")).contains("invalid serial '0'"));
    assert!(msg(&with_line(2, "C 1 0 nan 0 2")).contains("invalid number 'nan'"));
    assert!(msg(&with_line(2, "C 1 0 0 0 2.5")).contains("invalid atom type '2.5'"));
    assert!(msg(&with_line(2, "C 1 0 0 0 2 -3")).contains("invalid neighbor '-3'"));
    assert!(msg(&with_line(2, "C 2 0 0 0 2")).contains("not unique"));
    assert!(msg(&with_line(2, "C 1 0 0 0 2 9")).contains("line 2: neighbor 9 is not"));
    assert!(msg(&(ACETONITRILE.to_string() + "\nextra\n")).contains("line 7: text after"));
    let small = Chem3dLimits {
        max_input_bytes: 10,
        ..Chem3dLimits::default()
    };
    assert_eq!(
        parse_chem3d_with_limits(ACETONITRILE, &small)
            .unwrap_err()
            .to_string(),
        "Chem3D: input byte limit exceeded"
    );
    let few = Chem3dLimits {
        max_atoms: 3,
        ..Chem3dLimits::default()
    };
    assert!(
        parse_chem3d_with_limits(ACETONITRILE, &few)
            .unwrap_err()
            .to_string()
            .contains("line 1: atom limit exceeded")
    );
}

#[test]
fn writer_refuses_bad_records() {
    let good = parse_chem3d(ACETONITRILE).unwrap();
    let err = |f: &dyn Fn(&mut Chem3dRecord)| {
        let mut r = good.clone();
        f(&mut r);
        write_chem3d(&r).unwrap_err().to_string()
    };
    assert!(err(&|r| r.header_rest = "a\nb".into()).contains("line break"));
    assert!(err(&|r| r.header_rest = "5".into()).contains("digit"));
    assert!(err(&|r| r.atoms[1].serial = 1).contains("unique"));
    assert!(err(&|r| r.atoms[0].serial = 0).contains("unique"));
    assert!(err(&|r| r.atoms[0].symbol = "C 1".into()).contains("printable"));
    assert!(err(&|r| r.atoms[0].symbol = String::new()).contains("printable"));
    assert!(err(&|r| r.atoms[0].neighbors = vec![0]).contains("neighbor 0"));
    assert!(err(&|r| r.atoms[0].neighbors = vec![8]).contains("neighbor 8"));
    assert!(err(&|r| r.atoms[0].atom_type = None).contains("need an atom type"));
    assert!(err(&|r| r.atoms[0].position[2] = f64::INFINITY).contains("not finite"));
}
