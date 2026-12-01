use super::*;

const CCDC: &str = "\
 REFERENCE STRUCTURE = 00000   A,B,C =  10.000  10.000  10.000
   ALPHA,BETA,GAMMA =  90.000  90.000 120.000    SPGR =  1 P 1         OPT = 1
   3   0 water
 second title

   1 O1      0.10000   0.20000   0.30000    2   3   0   0   0   0   0   0  -0.800   1
   2H1       0.20000   0.20000   0.30000    1   0   0   0   0   0   0   0   0.400   1
   3 Mof_H   0.10000   0.30000   0.30000    1
";

/// `CCDC` with its 1-based line `n` replaced by `text`.
fn with_line(n: usize, text: &str) -> String {
    let mut lines: Vec<&str> = CCDC.lines().collect();
    lines[n - 1] = text;
    lines.join("\n") + "\n"
}

#[test]
fn reads_ccdc_layout_and_writes_it_back() {
    let r = parse_cssr(CCDC).unwrap();
    assert_eq!(r.cell_lengths, [10.0; 3]);
    assert_eq!(r.cell_angles, [90.0, 90.0, 120.0]);
    assert_eq!(r.space_group.as_deref(), Some("1 P 1"));
    assert_eq!(
        (r.title.as_str(), r.title2.as_str()),
        ("water", "second title")
    );
    assert_eq!(r.coordinates, CssrCoordinates::Fractional);
    assert_eq!(r.atoms.len(), 3);
    assert_eq!(r.atoms[1].label, "H1");
    assert_eq!(r.atoms[0].neighbors, [2, 3]);
    assert_eq!(r.atoms[0].charge, Some(-0.8));
    assert_eq!(r.atoms[2].charge, None);
    let written = write_cssr(&r).unwrap();
    assert_eq!(parse_cssr(&written).unwrap(), r);
    let json = r.to_json();
    assert_eq!(json["atomic_numbers"], serde_json::json!([8, 1, null]));
    assert_eq!(CssrRecord::from_json(&json.to_string()).unwrap(), r);
    assert!(CssrRecord::from_json("[").is_err());
    assert_eq!(cssr_label_element("Si12"), Some(Element::SI));
    assert_eq!(cssr_label_element("OW"), None);
}

#[test]
fn fractional_to_cartesian_uses_the_cell() {
    let r = parse_cssr(CCDC).unwrap();
    let p = r.cartesian_positions();
    // a along x; b at gamma = 120 degrees in the xy plane.
    let expected_x = 0.2 * 10.0 + 0.2 * 10.0 * 120f64.to_radians().cos();
    assert!((p[1][0] - expected_x).abs() < 1e-9);
    assert!((p[1][2] - 3.0).abs() < 1e-9);
    let cart = parse_cssr(&with_line(3, "   3   1 water")).unwrap();
    assert_eq!(cart.coordinates, CssrCoordinates::Cartesian);
    assert_eq!(cart.cartesian_positions()[0], [0.1, 0.2, 0.3]);
    assert!(write_cssr(&cart).unwrap().contains("   3   1 water"));
}

#[test]
fn reads_free_format_files() {
    let pymatgen = "10.0 10.0 10.0\n90.00 90.00 90.00 SPGR =  1 P 1    OPT = 1\n2 0\n0 Si1 O1\n1 Si 0.0 0.0 0.0\n2 O 0.5 0.5 0.5\n";
    let r = parse_cssr(pymatgen).unwrap();
    assert_eq!(r.atoms[1].label, "O");
    assert_eq!(r.title2, "0 Si1 O1");
    let no_spgr = parse_cssr(&pymatgen.replace(" SPGR =  1 P 1    OPT = 1", "")).unwrap();
    assert_eq!(no_spgr.space_group, None);
}

#[test]
fn refuses_malformed_files() {
    let cases = [
        (1, " A,B,C = 10.0 10.0"),
        (1, " A,B,C = 10.0 10.0 x"),
        (2, " 90 90 SPGR = 1 P 1"),
        (3, "   x   0"),
        (3, "   3   2"),
        (6, "   1 O1      0.10000   0.20000"),
        (6, "   x O1      0.10000   0.20000   0.30000"),
        (6, "   1 O1      0.10000   0.20000   0.3x"),
        (
            6,
            "   1 O1      0.10000   0.20000   0.30000    2   3   0   0   0   0   0   0  -0.8x",
        ),
    ];
    for (line, text) in cases {
        let err = parse_cssr(&with_line(line, text)).unwrap_err();
        assert_eq!(err.line, line, "{text}: {err}");
    }
    assert_eq!(parse_cssr("a\nb\n").unwrap_err().line, 2);
    assert_eq!(parse_cssr(&with_line(8, "")).unwrap_err().line, 8);
    let duplicate = with_line(7, "   1 H1      0.2 0.2 0.3");
    assert_eq!(parse_cssr(&duplicate).unwrap_err().line, 0);
    let unknown = with_line(7, "   2 H1      0.2 0.2 0.3    9");
    assert_eq!(parse_cssr(&unknown).unwrap_err().line, 0);
    let limits = CssrLimits {
        max_atoms: 2,
        ..CssrLimits::default()
    };
    assert_eq!(parse_cssr_with_limits(CCDC, &limits).unwrap_err().line, 3);
    let limits = CssrLimits {
        max_input_bytes: 10,
        ..CssrLimits::default()
    };
    assert!(parse_cssr_with_limits(CCDC, &limits).is_err());
    assert_eq!(error(0, "x").to_string(), "CSSR: x");
    assert_eq!(error(2, "y").to_string(), "CSSR line 2: y");
}

#[test]
fn writer_refuses_what_would_not_read_back() {
    let good = parse_cssr(CCDC).unwrap();
    let mut bad = Vec::new();
    let mut r = good.clone();
    r.title = "a\nb".into();
    bad.push(r);
    let mut r = good.clone();
    r.space_group = Some("P 1 OPT".into());
    bad.push(r);
    let mut r = good.clone();
    r.space_group = Some("P\n1".into());
    bad.push(r);
    let mut r = good.clone();
    r.atoms[1].serial = 1;
    bad.push(r);
    let mut r = good.clone();
    r.atoms[1].label = "H 1".into();
    bad.push(r);
    let mut r = good.clone();
    r.atoms[1].neighbors = vec![7];
    bad.push(r);
    let mut r = good.clone();
    r.cell_lengths[0] = f64::NAN;
    bad.push(r);
    let mut r = good.clone();
    r.cell_angles[0] = f64::INFINITY;
    bad.push(r);
    let mut r = good.clone();
    r.atoms[0].position[0] = f64::NAN;
    bad.push(r);
    let mut r = good;
    r.atoms[0].charge = Some(f64::NAN);
    bad.push(r);
    for r in bad {
        assert!(write_cssr(&r).is_err(), "{r:?}");
    }
}

#[test]
fn wide_values_keep_a_separating_space() {
    let mut r = parse_cssr(CCDC).unwrap();
    r.cell_lengths = [46.43821400000001, 12345.678, 1.0];
    r.atoms[0].position = [0.036198351258508744, -1234.5, 0.0];
    r.atoms[0].serial = 12345;
    r.atoms[1].neighbors = vec![12345];
    r.atoms[2].neighbors = vec![12345];
    r.atoms[0].neighbors = vec![2, 3];
    r.atoms[0].charge = Some(-123456.25);
    let written = write_cssr(&r).unwrap();
    assert_eq!(parse_cssr(&written).unwrap(), r);
}
