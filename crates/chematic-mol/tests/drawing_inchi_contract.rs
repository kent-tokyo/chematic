#![cfg(feature = "native-inchi")]
//! A V3000 drawing gives the InChI of the same drawing in V2000.

use chematic_mol::drawing_inchi::{inchi_path_report, standard_inchi_from_mol_block};

type Atom<'a> = (&'a str, f64, f64, &'a str);

fn v3000(atoms: &[Atom], bonds: &[(u8, usize, usize, &str)]) -> String {
    let mut out = String::from("\n\n\n  0  0  0     0  0            999 V3000\n");
    out += "M  V30 BEGIN CTAB\n";
    out += &format!("M  V30 COUNTS {} {} 0 0 0\n", atoms.len(), bonds.len());
    out += "M  V30 BEGIN ATOM\n";
    for (i, (symbol, x, y, extra)) in atoms.iter().enumerate() {
        out += &format!("M  V30 {} {symbol} {x} {y} 0 0 {extra}\n", i + 1);
    }
    out += "M  V30 END ATOM\nM  V30 BEGIN BOND\n";
    for (i, (order, a, b, extra)) in bonds.iter().enumerate() {
        out += &format!("M  V30 {} {order} {a} {b} {extra}\n", i + 1);
    }
    out + "M  V30 END BOND\nM  V30 END CTAB\nM  END\n"
}

/// `bonds` give the V2000 stereo code: 0, 1 (up), 6 (down) or 3 (either).
fn v2000(atoms: &[Atom], bonds: &[(u8, usize, usize, u8)]) -> String {
    let mut out = format!(
        "\n\n\n{:3}{:3}  0  0  0  0  0  0  0  0999 V2000\n",
        atoms.len(),
        bonds.len()
    );
    for (symbol, x, y, _) in atoms {
        out += &format!(
            "{x:10.4}{y:10.4}{:10.4} {symbol:<3} 0  0  0  0  0  0  0  0  0  0  0  0\n",
            0.0
        );
    }
    for (order, a, b, stereo) in bonds {
        out += &format!("{a:3}{b:3}{order:3}{stereo:3}\n");
    }
    out + "M  END\n"
}

const ALANINE: [Atom; 6] = [
    ("C", 0.0, 0.0, ""),
    ("C", -0.87, -0.5, ""),
    ("N", 0.0, 1.0, ""),
    ("C", 0.87, -0.5, ""),
    ("O", 0.87, -1.5, ""),
    ("O", 1.73, 0.0, ""),
];

#[test]
fn wedge_is_read_the_same_from_both_versions() {
    let two = v2000(
        &ALANINE,
        &[
            (1, 1, 2, 0),
            (1, 1, 3, 1),
            (1, 1, 4, 0),
            (2, 4, 5, 0),
            (1, 4, 6, 0),
        ],
    );
    let three = v3000(
        &ALANINE,
        &[
            (1, 1, 2, ""),
            (1, 1, 3, "CFG=1"),
            (1, 1, 4, ""),
            (2, 4, 5, ""),
            (1, 4, 6, ""),
        ],
    );
    let inchi = standard_inchi_from_mol_block(&two).unwrap();
    assert!(inchi.contains("/t2-/m"), "{inchi}");
    assert_eq!(standard_inchi_from_mol_block(&three).unwrap(), inchi);
}

const BUTENE: [Atom; 4] = [
    ("C", -0.87, -0.5, ""),
    ("C", 0.0, 0.0, ""),
    ("C", 1.0, 0.0, ""),
    ("C", 1.87, 0.5, ""),
];

#[test]
fn either_double_bond_has_no_geometry_in_both_versions() {
    let two = v2000(&BUTENE, &[(1, 1, 2, 0), (2, 2, 3, 3), (1, 3, 4, 0)]);
    let three = v3000(&BUTENE, &[(1, 1, 2, ""), (2, 2, 3, "CFG=2"), (1, 3, 4, "")]);
    let inchi = standard_inchi_from_mol_block(&two).unwrap();
    assert!(!inchi.contains("/b4-3+"), "{inchi}");
    assert_eq!(standard_inchi_from_mol_block(&three).unwrap(), inchi);
}

#[test]
fn radical_and_isotope_are_kept() {
    let three = v3000(
        &[("C", 0.0, 0.0, "RAD=2 MASS=13"), ("C", 1.0, 0.0, "")],
        &[(1, 1, 2, "")],
    );
    assert_eq!(
        standard_inchi_from_mol_block(&three).unwrap(),
        "InChI=1S/C2H5/c1-2/h1H2,2H3/i1+1"
    );
}

#[test]
fn report_shows_each_path() {
    let block = v2000(&BUTENE, &[(1, 1, 2, 0), (2, 2, 3, 0), (1, 3, 4, 0)]);
    let report = inchi_path_report(&block);
    assert!(report.drawing.is_ok() && report.positions.is_ok() && report.graph.is_ok());
    assert!(!inchi_path_report("not a molfile").drawing.is_ok());
}
