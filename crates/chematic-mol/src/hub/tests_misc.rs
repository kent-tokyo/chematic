//! MacroModel, ChemDoodle JSON, Free Form Fractional, LPMD and POS.

use super::*;

macro_rules! data {
    ($name:literal) => {
        include_str!(concat!("../../tests/data/hub/", $name))
    };
}

const MA: &str = "C(=C)C(OC)=O";

fn can(id: &str, text: &str) -> String {
    hub_convert(text, id, "can", &HubOptions::default())
        .unwrap_or_else(|e| panic!("{id}: {e}"))
        .split(['\t', '\n'])
        .next()
        .unwrap_or_default()
        .to_string()
}

#[test]
fn open_babel_files_are_read() {
    let o = HubOptions::default();
    for (id, text) in [
        ("mmd", data!("ma.ob.mmd")),
        ("cdjson", data!("ma.ob.cdjson")),
        ("fract", data!("cell.ob.fract")),
        ("lpmd", data!("cell.ob.lpmd")),
    ] {
        assert_eq!(can(id, text), MA, "{id}");
    }
    assert_eq!(
        hub_read("mmd", data!("ma.ob.mmd"), &o).unwrap()[0].title,
        "methyl acrylate"
    );
    for id in ["fract", "lpmd"] {
        let text = if id == "fract" {
            data!("cell.ob.fract")
        } else {
            data!("cell.ob.lpmd")
        };
        let s = &hub_read(id, text, &o).unwrap()[0];
        let car = &hub_read("car", data!("ma-cell.car"), &o).unwrap()[0];
        let (p, q) = (
            s.positions.as_ref().unwrap(),
            car.positions.as_ref().unwrap(),
        );
        assert!((p[3][2] - q[3][2]).abs() < 2e-3, "{id}");
    }
}

#[test]
fn cell_writers_round_trip() {
    let o = HubOptions::default();
    let cell = hub_read("car", data!("ma-cell.car"), &o).unwrap();
    for id in ["fract", "lpmd", "mmd", "cdjson"] {
        let text = hub_write(id, &cell, &o).unwrap_or_else(|e| panic!("{id}: {e}"));
        assert_eq!(can(id, &text), MA, "{id}");
    }
    let molecule = hub_read("sdf", data!("ma.sdf"), &o).unwrap();
    for id in ["fract", "lpmd"] {
        assert!(hub_write(id, &molecule, &o).is_err(), "{id}");
        let mut flat = cell.clone();
        flat[0].cell = Some([[1.0, 0.0, 0.0], [2.0, 0.0, 0.0], [0.0, 0.0, 1.0]]);
        assert!(hub_write(id, &flat, &o).is_err(), "{id}");
    }
}

#[test]
fn chemdoodle_drawings_and_wedges() {
    let o = HubOptions::default();
    let drawing = hub_read("smi", "C[C@H](N)O", &o).unwrap();
    let text = hub_write("cdjson", &drawing, &o).unwrap();
    let back = &hub_read("cdjson", &text, &o).unwrap()[0];
    assert!(back.two_dimensional);
    // Open Babel style: numeric labels and a wedge flag.
    let ob = r#"{"m":[{"a":[{"x":0,"y":0,"z":0},{"x":30,"y":0,"z":0,"l":8}],
        "b":[{"b":0,"e":1,"s":"protruding"}]}]}"#;
    assert_eq!(can("cdjson", ob), "OC");
    assert!(hub_read("cdjson", "not json", &o).is_err());
    assert!(hub_read("cdjson", r#"{"m":[{"a":[{"x":0,"y":0,"l":250}]}]}"#, &o).is_err());
}

#[test]
fn macromodel_types_and_refusals() {
    let o = HubOptions::default();
    for (smiles, want) in [
        ("C#N", ["   1", "  24"]),
        ("C=O", ["   2", "  15"]),
        ("C[O-]", ["   3", "  18"]),
        ("C[NH3+]", ["   3", "  32"]),
        ("CS", ["   3", "  49"]),
        ("CP", ["   3", "  53"]),
        ("CB(C)C", ["   3", "  54"]),
        ("C[B-](C)(C)C", ["   3", "  55"]),
        ("CF", ["   3", "  56"]),
        ("CCl", ["   3", "  57"]),
        ("CBr", ["   3", "  58"]),
        ("CI", ["   3", "  59"]),
        ("C[SiH3]", ["   3", "  60"]),
        ("C=CC", ["   2", "   2"]),
        ("CN", ["   3", "  26"]),
        ("CO", ["   3", "  16"]),
        ("C=N", ["   2", "  25"]),
    ] {
        let mut s = hub_read("smi", smiles, &o).unwrap();
        let n = s[0].atom_count();
        s[0].positions = Some((0..n).map(|i| [i as f64 * 1.5, 0.0, 0.0]).collect());
        s[0].implicit_hydrogens = false;
        let text = hub_write("mmd", &s, &o).unwrap_or_else(|e| panic!("{smiles}: {e}"));
        let rows: Vec<&str> = text.lines().skip(1).collect();
        assert!(rows[0].starts_with(want[0]), "{smiles}: {text}");
        assert!(rows[1].starts_with(want[1]), "{smiles}: {text}");
        hub_read("mmd", &text, &o).unwrap_or_else(|e| panic!("{smiles}: {e}"));
    }
    let metal = hub_read("xyz", "1\n\nFe 0 0 0\n", &o).unwrap();
    assert!(hub_write("mmd", &metal, &o).is_err());
    let unknown = data!("ma.ob.mmd").replacen("\n   2 ", "\n  99 ", 1);
    assert!(hub_read("mmd", &unknown, &o).is_err());
    let seven = "8\n\nS 0 0 0\nF 1.6 0 0\nF -1.6 0 0\nF 0 1.6 0\nF 0 -1.6 0\nF 0 0 1.6\nF 0 0 -1.6\nF 1.1 1.1 0\n";
    let mut s = hub_read("xyz", seven, &o).unwrap();
    s[0].molecule = Some(
        hub_read("smi", "S(F)(F)(F)(F)(F)(F)F", &o)
            .map_or_else(|_| s[0].graph(&o).unwrap(), |v| v[0].graph(&o).unwrap()),
    );
    let _ = hub_write("mmd", &s, &o);
}

#[test]
fn hydrogens_take_their_neighbour_type() {
    let o = HubOptions::default();
    let s = hub_read("sdf", data!("ma.sdf"), &o).unwrap();
    let text = hub_write("mmd", &s, &o).unwrap();
    assert!(text.lines().any(|l| l.starts_with("  41")), "{text}");
    let water = hub_read("xyz", "3\n\nO 0 0 0\nH 0.96 0 0\nH -0.24 0.93 0\n", &o).unwrap();
    assert!(hub_write("mmd", &water, &o).unwrap().contains("\n  42"));
    let ammonia = hub_read(
        "xyz",
        "4\n\nN 0 0 0\nH 1.01 0 0\nH -0.34 0.95 0\nH -0.34 -0.47 0.82\n",
        &o,
    )
    .unwrap();
    assert!(hub_write("mmd", &ammonia, &o).unwrap().contains("\n  43"));
    let hydrogen = hub_read("xyz", "2\n\nH 0 0 0\nH 0.74 0 0\n", &o).unwrap();
    assert!(hub_write("mmd", &hydrogen, &o).unwrap().contains("\n  48"));
}

const POS: &str = "2
rock salt
Primitive vectors
a(1) = 0.0 2.8 2.8
a(2) = 2.8 0.0 2.8
a(3) = 2.8 2.8 0.0

Basis Vectors:
Atom Lattice Coordinates Cartesian Coordinates

Na 0.0 0.0 0.0 0.0 0.0 0.0
Cl 0.5 0.5 0.5 2.8 2.8 2.8

";

#[test]
fn pos_basis_tables_are_read() {
    let o = HubOptions::default();
    let s = hub_read("pos", POS, &o).unwrap();
    assert_eq!(s[0].atomic_numbers, vec![11, 17]);
    assert!(s[0].cell.is_some());
    assert!(hub_read("pos", "x\n", &o).is_err());
}

#[test]
fn lpmd_refusals() {
    let o = HubOptions::default();
    let text = data!("cell.ob.lpmd");
    let no_xyz = text.replace("HDR X Y Z", "HDR SYM X Y VX");
    assert!(hub_read("lpmd", &no_xyz, &o).is_err());
    let bad_symbol = text.replacen("\nC ", "\nQq ", 1);
    assert!(hub_read("lpmd", &bad_symbol, &o).is_err());
    let all = HubOptions {
        frames: HubFrames::All,
        ..HubOptions::default()
    };
    assert_eq!(hub_read("lpmd", text, &all).unwrap().len(), 1);
    let bad_fract = data!("cell.ob.fract").replacen("\nC ", "\nQq ", 1);
    assert!(hub_read("fract", &bad_fract, &o).is_err());
}

#[test]
fn nwchem_geometry_units_are_converted() {
    let o = HubOptions::default();
    let x_of = |units: &str| {
        let text = format!(
            "geometry units {units}\n  H 0.0 0.0 0.0\n  H 1.0 0.0 0.0\n  bq 2.0 0.0 0.0\nend\n"
        );
        let s = hub_read("nw", &text, &o).unwrap_or_else(|e| panic!("{units}: {e}"));
        assert_eq!(s[0].atom_count(), 2, "{units}");
        s[0].positions.as_ref().unwrap()[1][0]
    };
    assert!((x_of("angstroms") - 1.0).abs() < 1e-9);
    assert!((x_of("bohr") - 0.529_177_210_903).abs() < 1e-9);
    assert!((x_of("nm") - 10.0).abs() < 1e-9);
    assert!((x_of("pm") - 0.01).abs() < 1e-9);
    let furlong = "geometry units furlong\n  H 0 0 0\n  H 1 0 0\nend\n";
    assert!(hub_read("nw", furlong, &o).is_err());
}

#[test]
fn alchemy_types_open_babel_reads() {
    let o = HubOptions::default();
    let xyz = "3\n\nP 0 0 0\nSi 2.3 0 0\nCl 4.4 0 0\n";
    let s = hub_read("xyz", xyz, &o).unwrap();
    let text = hub_write("alc", &s, &o).unwrap();
    for t in [" P3 ", " Si ", " CL "] {
        assert!(text.contains(t), "{t}\n{text}");
    }
    // Sulfoxide sulfur `SO` reads as sulfur.
    let so = "    2 ATOMS,     1 BONDS,     0 CHARGES\n    1 SO      0.0 0.0 0.0  0.0\n    2 C3      1.8 0.0 0.0  0.0\n    1     1     2  SINGLE\n";
    assert_eq!(hub_read("alc", so, &o).unwrap()[0].atomic_numbers, [16, 6]);
}

#[test]
fn hub_convert_reports_an_unknown_output_format_before_reading() {
    let err = hub_convert("not parsed", "smi", "xyzzy", &HubOptions::default()).unwrap_err();
    assert!(
        matches!(err, HubError::UnknownFormat(ref id) if id == "xyzzy"),
        "{err}"
    );
}
