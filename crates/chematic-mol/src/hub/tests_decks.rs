//! Quantum-chemistry input decks. The structures are our own.

use super::*;

const ACETATE: &str = "\
acetate
  chematic

  7  6  0  0  0  0  0  0  0  0999 V2000
    1.0458    0.1070   -0.0077 C   0  0  0  0  0  0  0  0  0  0  0  0
    2.5645    0.1213   -0.0278 C   0  0  0  0  0  0  0  0  0  0  0  0
    3.1220   -0.5367    0.8938 O   0  0  0  0  0  0  0  0  0  0  0  0
    3.0754    0.7925   -0.9678 O   0  5  0  0  0  0  0  0  0  0  0  0
    0.6640   -0.4889    0.8268 H   0  0  0  0  0  0  0  0  0  0  0  0
    0.6667   -0.3213   -0.9404 H   0  0  0  0  0  0  0  0  0  0  0  0
    0.6667    1.1282    0.0944 H   0  0  0  0  0  0  0  0  0  0  0  0
  1  2  1  0  0  0  0
  1  5  1  0  0  0  0
  1  6  1  0  0  0  0
  1  7  1  0  0  0  0
  2  3  2  0  0  0  0
  2  4  1  0  0  0  0
M  CHG  1   4  -1
M  END
$$$$
";

fn o() -> HubOptions {
    HubOptions::default()
}

fn acetate() -> Vec<HubStructure> {
    hub_read("sdf", ACETATE, &o()).unwrap()
}

fn can(s: &[HubStructure]) -> String {
    hub_write("can", s, &o())
        .unwrap()
        .split('\t')
        .next()
        .unwrap()
        .trim()
        .to_string()
}

#[test]
fn decks_state_the_charge_of_the_structure() {
    let s = acetate();
    for (id, needle) in [
        ("inp", "ICHARG=-1 MULT=1 $END"),
        ("gukin", "charge -1\nmult 1\n"),
        ("mopin", "PUT KEYWORDS HERE CHARGE=-1\n"),
        ("mp", "set,charge=-1\nset,spin=0\n"),
        ("mpqcin", "charge: -1\nmultiplicity: 1\n"),
        ("adf", "CHARGE -1  0\n"),
        ("acesin", "CHARGE=-1,MULTIPLICITY=1)"),
        ("gjf", "\n-1 1\n"),
        ("qcin", "-1 1"),
    ] {
        let text = hub_write(id, &s, &o()).unwrap();
        assert!(text.contains(needle), "{id}:\n{text}");
    }
    // A radical: unrestricted where the program needs it.
    let mut radical = hub_read("xyz", "1\nH atom\nH 0 0 0\n", &o()).unwrap();
    for (id, needle) in [
        ("inp", "MULT=2 SCFTYP=UHF"),
        ("mopin", "DOUBLET UHF"),
        ("adf", "UNRESTRICTED"),
    ] {
        let text = hub_write(id, &radical, &o()).unwrap();
        assert!(text.contains(needle), "{id}:\n{text}");
    }
    radical[0].multiplicity = Some(4);
    assert!(
        hub_write("mopin", &radical, &o())
            .unwrap()
            .contains("QUARTET")
    );
    radical[0].multiplicity = Some(6);
    assert!(
        hub_write("mopin", &radical, &o())
            .unwrap()
            .contains("HERE UHF")
    );
    for m in [3, 5] {
        radical[0].multiplicity = Some(m);
        assert!(
            hub_write("mopin", &radical, &o())
                .unwrap()
                .contains("ET UHF")
        );
    }
}

#[test]
fn decks_read_back_as_written() {
    let s = acetate();
    for id in ["inp", "gukin", "mopin"] {
        let text = hub_write(id, &s, &o()).unwrap();
        let back = hub_read(id, &text, &o()).unwrap_or_else(|e| panic!("{id}: {e}\n{text}"));
        assert_eq!(back[0].charge, Some(-1), "{id}");
        assert_eq!(can(&back), "CC(=O)[O-]", "{id}");
    }
    assert_eq!(hub_format("gamin").unwrap().id, "inp");
}

#[test]
fn gamess_input_units_groups_and_basis_lines() {
    let text = " $contrl units=bohr icharg=1 mult=2 $end\n $DATA\nH2+\nC1\nH 1.0 0.0 0.0 0.0\n   S 1\n   1 3.42525 0.15433\n\nH 1.0 0.0 0.0 1.4\n $END\n";
    let s = &hub_read("inp", text, &o()).unwrap()[0];
    assert_eq!(s.atomic_numbers, [1, 1]);
    assert!((s.positions.as_ref().unwrap()[1][2] - 1.4 * 0.529_177_210_903).abs() < 1e-12);
    assert_eq!(
        (s.charge, s.multiplicity, s.title.as_str()),
        (Some(1), Some(2), "H2+")
    );
    for (bad, why) in [
        (
            "$CONTRL COORD=ZMT $END $DATA\nx\nC1\n $END".to_string(),
            "z-matrix",
        ),
        ("no groups".to_string(), "no $DATA"),
        (
            " $DATA\nx\nCNV 2\n\nO 8.0 0 0 0\n $END".to_string(),
            "symmetry",
        ),
        (" $DATA\nx\nC1\n $END".to_string(), "no atoms"),
        (" $DATA\nx\nC1\nQq 0.0 0 0 0\n $END".to_string(), "element"),
    ] {
        assert!(hub_read("inp", &bad, &o()).is_err(), "{why}");
    }
}

#[test]
fn gamess_uk_units_dummies_and_errors() {
    let text = "title\nwater\ngeometry\n 0 0 0 8 o\n\n 0 0 1.8 1 h\n 0 0 -5 0 bq\nend\n";
    let s = &hub_read("gukin", text, &o()).unwrap()[0];
    assert_eq!(s.atomic_numbers, [8, 1]);
    assert!((s.positions.as_ref().unwrap()[1][2] - 1.8 * 0.529_177_210_903).abs() < 1e-12);
    assert_eq!(s.title, "water");
    for (bad, why) in [
        ("zmatrix angstrom\nend\n", "z-matrix"),
        ("geometry\nend\n", "no atoms"),
        ("geometry\n 0 0 x 8 o\nend\n", "number"),
        ("geometry\n 0 0 0 150 x\nend\n", "charge"),
    ] {
        assert!(hub_read("gukin", bad, &o()).is_err(), "{why}");
    }
}

#[test]
fn mopac_internal_coordinates() {
    // Open Babel writes dihedrals in [0, 360) and the first references 0.
    let text = "AM1 CHARGE=1 +\nNH4+ continued\nammonium\n\n\
N  0.0 0 0.0 0 0.0 0 0 0 0\n\
H  1.02 1 0.0 0 0.0 0 0 0 0\n\
H  1.02 1 109.47 1 0.0 0 0 0 0\n\
H  1.02 1 109.47 1 240.0 1 1 2 3\n\
H  1.02 1 109.47 1 120.0 1 1 2 3\n\
0\n";
    let s = &hub_read("mopin", text, &o()).unwrap()[0];
    assert_eq!(s.atomic_numbers, [7, 1, 1, 1, 1]);
    assert_eq!((s.charge, s.title.as_str()), (Some(1), "ammonium"));
    assert_eq!(s.property("mopac_keywords"), Some("AM1 CHARGE=1 +"));
    // The keywords are kept when written again.
    let again = hub_write("mopin", std::slice::from_ref(s), &o()).unwrap();
    assert!(again.starts_with("AM1 CHARGE=1 +\n"), "{again}");
    for (bad, why) in [
        ("AM1\nx\n", "short file"),
        ("AM1\nx\n\nN 0.0 0 0.0 0 0.0 0\n", "short row"),
        ("AM1\nx\n\nQq 0.0 0 0.0 0 0.0 0 0 0 0\n", "element"),
        (
            "AM1\nx\n\nN 0.0 0 0.0 0 0.0 0 0 0 0\nH x 1 0 0 0 0 1 0 0\n",
            "value",
        ),
        (
            "AM1\nx\n\nN 0.0 0 0.0 0 0.0 0 0 0 0\nH 1.0 1 0 0 0 0 q 0 0\n",
            "reference",
        ),
        (
            "AM1\nx\n\nN 0 0 0 0 0 0 0 0 0\nH 1 1 0 0 0 0 1 0 0\nH 1 1 90 1 0 0 1 2 0\nH 1 1 90 1 90 1 0 0 0\n",
            "missing references",
        ),
    ] {
        assert!(hub_read("mopin", bad, &o()).is_err(), "{why}");
    }
}
