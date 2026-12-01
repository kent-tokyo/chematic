use super::*;

const SLAB: &str = concat!(
    "!BIOSYM archive 3\n",
    "PBC=ON\n",
    "Materials Studio Generated CAR File\n",
    "!DATE Tue Jun 03 15:51:34 2008\n",
    "PBC    2.8635    4.9597    7.0141   90.0000   90.0000   90.0000 (P1)\n",
    "Al1      0.000000000    0.000000000    0.000000000 XXXX 1      Al      Al  0.000\n",
    "end\n",
    "O1       1.431744049    2.479895233   -0.000000000 CORE 2      oap1    O  -0.650\n",
    "H1       1.431744049    2.479895233    0.970000000 CORE 2      xx      H   0.325\n",
    "end\n",
    "end\n",
);

const MOLECULE: &str = concat!(
    "!BIOSYM archive 3\n",
    "PBC=OFF\n",
    "input file for discover\n",
    "N        0.109592088   -0.199880913    0.000000478 PHEN 1      n+      N -0.0450\n",
    "HN1     -0.124733858   -1.202872038   -0.000001981 PHEN 1      h+      H  0.2800\n",
);

#[test]
fn reads_periodic_file_and_rewrites_byte_for_byte() {
    let r = parse_biosym_car(SLAB).unwrap();
    assert_eq!((r.archive.as_str(), r.pbc.as_str()), ("3", "ON"));
    assert_eq!(r.date.as_deref(), Some(" Tue Jun 03 15:51:34 2008"));
    let cell = r.cell.as_ref().unwrap();
    assert_eq!(cell.lengths, [2.8635, 4.9597, 7.0141]);
    assert_eq!(cell.space_group.as_deref(), Some("P1"));
    assert_eq!(r.molecules.len(), 2);
    assert_eq!(r.molecules[1][0].potential_type, "oap1");
    assert_eq!(r.molecules[1][0].charge, -0.65);
    assert_eq!(write_biosym_car(&r).unwrap(), SLAB);
    let json = r.to_json();
    assert_eq!(json["atomic_numbers"], serde_json::json!([[13], [8, 1]]));
    assert_eq!(BiosymCarRecord::from_json(&json.to_string()).unwrap(), r);
    assert!(BiosymCarRecord::from_json("[").is_err());
}

#[test]
fn reads_discover_layout_without_date_or_end() {
    let r = parse_biosym_car(MOLECULE).unwrap();
    assert_eq!(r.date, None);
    assert_eq!(r.cell, None);
    assert_eq!(r.molecules[0].len(), 2);
    assert_eq!(r.molecules[0][0].charge, -0.045);
    let written = write_biosym_car(&r).unwrap();
    assert!(written.ends_with("PHEN 1      h+      H   0.280\nend\nend\n"));
    assert_eq!(parse_biosym_car(&written).unwrap(), r);
    let crlf = SLAB.replace('\n', "\r\n").replace("(P1)", "");
    let r = parse_biosym_car(&crlf).unwrap();
    assert_eq!(r.cell.as_ref().unwrap().space_group, None);
    assert!(!write_biosym_car(&r).unwrap().contains('('));
}

#[test]
fn elements_ignore_case() {
    let e = |s| biosym_car_element(s).map(|e: Element| e.atomic_number());
    assert_eq!(e("AL"), Some(13));
    assert_eq!(e("al"), Some(13));
    assert_eq!(e("Pt"), Some(78));
    assert_eq!(e("Xx"), None);
    assert_eq!(e(""), None);
}

#[test]
fn refuses_bad_files() {
    let msg = |text: &str| parse_biosym_car(text).unwrap_err().to_string();
    let lines: Vec<&str> = SLAB.lines().collect();
    let with = |n: usize, text: &str| {
        let mut l = lines.clone();
        l[n - 1] = text;
        l.join("\n") + "\n"
    };
    assert_eq!(msg(""), "CAR line 1: expected '!BIOSYM archive'");
    assert!(msg("!BIOSYM archive 3\nPBC\n").contains("line 2: expected 'PBC=ON'"));
    assert!(msg("!BIOSYM archive 3\nPBC=OFF\n").contains("unexpected end"));
    assert!(msg(&with(5, "PBX 1 2 3 4 5 6")).contains("line 5: expected the 'PBC"));
    assert!(msg(&with(5, "PBC 1 2 3 4 5 6 (P1")).contains("unclosed"));
    assert!(msg(&with(5, "PBC 1 2 3 4 5")).contains("six cell numbers"));
    assert!(msg(&with(5, "PBC 1 2 3 4 5 x")).contains("invalid number 'x'"));
    assert!(msg(&with(6, "Al1 0 0 0 XXXX 1 Al Al")).contains("line 6: expected 'name"));
    assert!(msg(&with(6, "Al1 0 0 0 XXXX 1 Al Al q")).contains("invalid number 'q'"));
    assert!(msg(&(SLAB.to_string() + "next frame\n")).contains("line 12: text after"));
    let small = BiosymCarLimits {
        max_input_bytes: 10,
        ..BiosymCarLimits::default()
    };
    assert_eq!(
        parse_biosym_car_with_limits(SLAB, &small)
            .unwrap_err()
            .to_string(),
        "CAR: input byte limit exceeded"
    );
    let few = BiosymCarLimits {
        max_atoms: 2,
        ..BiosymCarLimits::default()
    };
    assert!(
        parse_biosym_car_with_limits(SLAB, &few)
            .unwrap_err()
            .to_string()
            .contains("line 9: atom limit exceeded")
    );
}

#[test]
fn writer_refuses_bad_records() {
    let good = parse_biosym_car(SLAB).unwrap();
    let err = |f: &dyn Fn(&mut BiosymCarRecord)| {
        let mut r = good.clone();
        f(&mut r);
        write_biosym_car(&r).unwrap_err().to_string()
    };
    assert!(err(&|r| r.title = "a\nb".into()).contains("title contains a line break"));
    assert!(err(&|r| r.archive = "\r".into()).contains("archive"));
    assert!(err(&|r| r.date = Some("\n".into())).contains("date"));
    assert!(err(&|r| r.pbc = "O N".into()).contains("PBC"));
    assert!(err(&|r| r.pbc = "OFF".into()).contains("cell is needed"));
    assert!(err(&|r| r.cell = None).contains("cell is needed"));
    assert!(
        err(&|r| r.cell.as_mut().unwrap().space_group = Some("P(1)".into()))
            .contains("parenthesis")
    );
    assert!(err(&|r| r.cell.as_mut().unwrap().angles[0] = f64::NAN).contains("cell value"));
    assert!(err(&|r| r.molecules.push(Vec::new())).contains("no atoms"));
    assert!(err(&|r| r.molecules[0][0].name = "end".into()).contains("cannot be 'end'"));
    assert!(err(&|r| r.molecules[0][0].element = String::new()).contains("element"));
    assert!(err(&|r| r.molecules[0][0].residue_name = "A B".into()).contains("residue name"));
    assert!(err(&|r| r.molecules[0][0].residue_number = " ".into()).contains("residue number"));
    assert!(err(&|r| r.molecules[0][0].potential_type = "\t".into()).contains("potential"));
    assert!(err(&|r| r.molecules[0][0].position[1] = f64::NAN).contains("coordinate"));
    assert!(err(&|r| r.molecules[0][0].charge = f64::INFINITY).contains("charge"));
    let mut wide = good.clone();
    wide.molecules[0][0].position[0] = -123_456_789.123_456_79;
    wide.cell.as_mut().unwrap().lengths[0] = 123_456_789.5;
    let text = write_biosym_car(&wide).unwrap();
    assert_eq!(parse_biosym_car(&text).unwrap(), wide);
}
