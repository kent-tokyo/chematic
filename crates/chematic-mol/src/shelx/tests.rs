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
