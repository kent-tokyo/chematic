use chematic_core::Element;

use super::*;

const RES: &str = "\
TITL test1 in P2(1)/c
CELL 0.71073   7.1234   9.8765  12.3456  90.000 101.234  90.000
ZERR    4.00   0.0012   0.0015   0.0021   0.000   0.012   0.000
LATT  1
SYMM -X, 0.5+Y, 0.5-Z
SFAC C H N O
UNIT 32 40 8 8
L.S. 10
FVAR       0.54321   0.75000
O1    4    0.123450    0.234560    0.345670    11.00000    0.02345    0.03456 =
         0.04567   -0.00123    0.00234   -0.00345
N1    3    0.223450    0.334560    0.445670    11.00000    0.02345 ! comment
PART 1
C1    1    0.323450    0.434560    0.545670    21.00000    0.03000
PART 2
C2    1    10.42345    0.534560    0.645670   -21.00000    0.03000
PART 0
AFIX 43
H1    2    0.500000    0.600000    0.700000    11.00000   -1.20000
AFIX 0
HKLF 4
REM the end
END
Q1   1   0.1 0.2 0.3 11.0 0.05 1.23
";

fn el(symbol: &str) -> Element {
    Element::from_symbol(symbol).unwrap()
}

#[test]
fn reads_instructions_atoms_and_codes() {
    let doc = parse_shelx(RES).unwrap();
    assert_eq!(doc.title.as_deref(), Some("test1 in P2(1)/c"));
    let cell = doc.cell.as_ref().unwrap();
    assert_eq!(cell.wavelength, 0.71073);
    assert_eq!(cell.parameters[4], 101.234);
    assert_eq!(doc.latt, 1);
    assert_eq!(doc.symm, ["-X, 0.5+Y, 0.5-Z"]);
    assert_eq!(doc.sfac, [el("C"), el("H"), el("N"), el("O")]);
    assert_eq!(doc.fvar, [0.54321, 0.75]);
    assert_eq!(doc.atoms.len(), 5);
    assert_eq!(doc.atoms[0].u.len(), 6);
    assert_eq!(doc.atoms[2].part, 1);
    assert_eq!(doc.atoms[4].afix, 43);
    // Cards after END are not read.
    assert!(doc.q_peaks.is_empty());

    let geometry = doc.geometry().unwrap();
    assert_eq!(
        geometry.elements,
        [el("O"), el("N"), el("C"), el("C"), el("H")]
    );
    assert_eq!(geometry.occupancies[2], 0.75);
    assert!((geometry.occupancies[3] - 0.25).abs() < 1e-12);
    assert!((geometry.fractional[3][0] - 0.42345).abs() < 1e-12);
    // Open Babel 3.1.0 places O1 at (0.04800, 2.31663, 4.18574).
    let o1 = geometry.positions[0];
    assert!((o1[0] - 0.04800).abs() < 5e-6 && (o1[1] - 2.31663).abs() < 5e-6);
    assert!((o1[2] - 4.18574).abs() < 5e-6);
}

#[test]
fn q_peaks_are_kept_apart() {
    let res = RES.replace("REM the end\nEND\n", "");
    let doc = parse_shelx(&res).unwrap();
    assert_eq!(doc.q_peaks.len(), 1);
    assert_eq!(doc.q_peaks[0].name, "Q1");
    assert_eq!(doc.atoms.len(), 5);
}

#[test]
fn writes_the_source_back() {
    let doc = parse_shelx(RES).unwrap();
    assert_eq!(write_shelx(&doc), RES);
    let no_newline = RES.trim_end_matches('\n');
    assert_eq!(write_shelx(&parse_shelx(no_newline).unwrap()), no_newline);
}

#[test]
fn malformed_cards_are_refused() {
    let bad_cell = RES.replace("CELL 0.71073   7.1234", "CELL 0.71073");
    assert_eq!(parse_shelx(&bad_cell).unwrap_err().line, 2);
    let bad_sfac = RES.replace("SFAC C H N O", "SFAC C H N Xx");
    assert!(parse_shelx(&bad_sfac).unwrap_err().message.contains("Xx"));
    let bad_atom = RES.replace("0.223450    0.334560", "0.223450    abc");
    assert_eq!(parse_shelx(&bad_atom).unwrap_err().line, 12);
    let short = RES.replace(
        "N1    3    0.223450    0.334560    0.445670    11.00000    0.02345 ! comment",
        "N1 3 0.2",
    );
    assert!(parse_shelx(&short).is_err());
    let mut doc = parse_shelx(RES).unwrap();
    doc.fvar.truncate(1);
    assert!(
        doc.geometry()
            .unwrap_err()
            .message
            .contains("free variable 2")
    );
    let mut doc = parse_shelx(RES).unwrap();
    doc.atoms[0].sfac = 9;
    assert!(doc.geometry().is_err());
}

#[test]
fn json_views_and_less_common_cards() {
    let doc = parse_shelx(RES).unwrap();
    let json = doc.to_json();
    assert_eq!(json["sfac"][3], "O");
    assert_eq!(json["cell"]["parameters"][0], 7.1234);
    assert_eq!(json["atoms"][0]["u"].as_array().unwrap().len(), 6);
    let geometry = doc.geometry_json().unwrap();
    assert_eq!(geometry["atomic_numbers"][0], 8);
    assert_eq!(geometry["names"][4], "H1");
    // Long-form SFAC, deuterium, AIRSS-style indented comment lines.
    let long = "TITL x\n  comment line ignored\nCELL 1.0 5 5 5 90 90 90\n\
SFAC D 0.49 10.5 0.32 26.1 0.14 3.1 0.04 57.8 0.003 0 0 0.6 0.37 1.0\n\
H1 1 0 0 0 11 0.05\nEND\n";
    let doc = parse_shelx(long).unwrap();
    assert_eq!(doc.sfac, [el("H")]);
    assert_eq!(doc.atoms.len(), 1);
    assert_eq!(doc.lattice().unwrap()[2][2], 5.0);
}

#[test]
fn cell_and_limit_errors() {
    let mut doc = parse_shelx(RES).unwrap();
    doc.cell = None;
    let err = doc.geometry().unwrap_err();
    assert_eq!(err.to_string(), "SHELX: no CELL instruction");
    doc.cell = Some(ShelxCell {
        wavelength: 1.0,
        parameters: [1.0, 1.0, 1.0, 90.0, 90.0, 180.0],
    });
    assert!(doc.lattice().is_err());
    let latt = RES.replace("LATT  1", "LATT  9");
    let err = parse_shelx(&latt).unwrap_err();
    assert_eq!(err.to_string(), "SHELX line 4: LATT must be ±1..±7");
    let part = RES.replace("PART 1", "PART 1.5");
    assert!(parse_shelx(&part).unwrap_err().message.contains("integer"));
    let nonfinite = RES.replace("FVAR       0.54321", "FVAR       inf");
    assert!(parse_shelx(&nonfinite).is_err());
    let sfac_number = RES.replace("O1    4 ", "O1    x ");
    assert!(
        parse_shelx(&sfac_number)
            .unwrap_err()
            .message
            .contains("SFAC number")
    );
    let many = RES.replace("0.02345 ! comment", "0.1 0.2 0.3 0.4 0.5 0.6 0.7");
    assert!(parse_shelx(&many).unwrap_err().message.contains("too many"));
    let limits = ShelxLimits {
        max_input_bytes: 10,
        ..ShelxLimits::default()
    };
    assert!(parse_shelx_with_limits(RES, &limits).is_err());
    let limits = ShelxLimits {
        max_atoms: 2,
        ..ShelxLimits::default()
    };
    assert!(parse_shelx_with_limits(RES, &limits).is_err());
    assert!(parse_shelx("").unwrap().lines.is_empty());
}
