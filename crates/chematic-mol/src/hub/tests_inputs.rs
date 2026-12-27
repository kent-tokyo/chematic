//! `extxyz`, `gen`, CASTEP `.cell`, `pw.x` input, CP2K input and fdf. The
//! structures are our own.

use super::*;

const FORMATS: [&str; 6] = ["extxyz", "gen", "cell", "pwi", "cp2k", "fdf"];

fn one(format: &str, text: &str) -> HubStructure {
    hub_read(format, text, &HubOptions::default())
        .unwrap_or_else(|e| panic!("{format}: {e}"))
        .remove(0)
}

fn fails(format: &str, text: &str, part: &str) {
    let e = hub_read(format, text, &HubOptions::default())
        .err()
        .unwrap_or_else(|| panic!("{format} accepted {text:?}"))
        .to_string();
    assert!(e.contains(part), "{format}: {e}");
}

fn close(a: [f64; 3], b: [f64; 3]) {
    for k in 0..3 {
        assert!((a[k] - b[k]).abs() < 1e-6, "{a:?} != {b:?}");
    }
}

fn pos(s: &HubStructure) -> &[[f64; 3]] {
    s.positions.as_deref().unwrap()
}

fn salt() -> HubStructure {
    let mut s = HubStructure::from_atoms(
        &[chematic_core::Element::NA, chematic_core::Element::CL],
        vec![[0.0; 3], [2.8, 2.8, 2.8]],
        "rock salt",
    );
    s.cell = Some([[5.6, 0.0, 0.0], [1.0, 5.5, 0.0], [0.5, 0.25, 5.4]]);
    s.charge = Some(1);
    s
}

#[test]
fn every_format_reads_back_what_it_writes() {
    for format in FORMATS {
        let s = salt();
        let text = hub_write(format, std::slice::from_ref(&s), &HubOptions::default()).unwrap();
        let back = one(format, &text);
        assert_eq!(back.atomic_numbers, [11, 17], "{format}");
        close(pos(&back)[1], [2.8, 2.8, 2.8]);
        for (a, b) in back.cell.unwrap().iter().zip(s.cell.unwrap()) {
            close(*a, b);
        }
        // CASTEP .cell and gen have no charge field.
        if !matches!(format, "cell" | "gen") {
            assert_eq!(back.charge, Some(1), "{format}");
        }
    }
}

#[test]
fn a_cell_is_required_only_where_the_format_needs_one() {
    let mut s = salt();
    s.cell = None;
    for format in ["cell", "pwi", "cp2k"] {
        let e = hub_write(format, std::slice::from_ref(&s), &HubOptions::default());
        assert!(e.unwrap_err().to_string().contains("cell"), "{format}");
    }
    for format in ["extxyz", "gen", "fdf"] {
        let text = hub_write(format, std::slice::from_ref(&s), &HubOptions::default()).unwrap();
        assert!(one(format, &text).cell.is_none(), "{format}");
    }
}

#[test]
fn extxyz_frames_energy_and_multiplicity() {
    let mut a = salt();
    a.energy_hartree = Some(-1.5);
    a.multiplicity = Some(2);
    let text = hub_write("extxyz", &[a, salt()], &HubOptions::default()).unwrap();
    let all = hub_read("extxyz", &text, &HubOptions::default()).unwrap();
    assert_eq!(all.len(), 2);
    assert!((all[0].energy_hartree.unwrap() + 1.5).abs() < 1e-9);
    assert_eq!(all[0].title, "rock salt");
    fails("extxyz", "2\nx\nH 0 0 0\n", "atom-count");
}

#[test]
fn gen_types_and_errors() {
    let cluster = one("gen", "# water\n2 C\nO H\n1 1 0 0 0\n2 2 0 0 0.96\n");
    assert_eq!(cluster.atomic_numbers, [8, 1]);
    assert!(cluster.cell.is_none());
    let frac = "1 F\nC\n1 1 0.5 0.5 0.5\n0 0 0\n2 0 0\n0 4 0\n0 0 6\n";
    close(pos(&one("gen", frac))[0], [1.0, 2.0, 3.0]);
    fails("gen", "1 X\nC\n1 1 0 0 0\n", "geometry type");
    fails("gen", "1\nC\n", "first line");
    fails("gen", "a C\nC\n", "atom count");
    fails("gen", "1 C\nQq\n1 1 0 0 0\n", "names no element");
    fails("gen", "1 C\nC\n1 2 0 0 0\n", "not listed");
    fails("gen", "1 C\nC\n1 x\n", "bad atom line");
    fails("gen", "1 C\nC\n1 1 0 0\n", "short");
    fails("gen", "1 C\nC\n1 1 0 0 nan\n", "bad coordinate");
    fails("gen", "0 C\nC\n", "no atoms");
    fails("gen", "2 C\nC\n1 1 0 0 0\n", "ends early");
}

#[test]
fn castep_cell_variants() {
    let text = "! comment\n%block lattice_abc\nbohr\n10 10 10\n90 90 90\n%endblock lattice_abc\n\
                %BLOCK POSITIONS_FRAC\n26 0.5 0 0\nFe:1 0 0.5 0\n%ENDBLOCK POSITIONS_FRAC\n";
    let s = one("cell", text);
    assert_eq!(s.atomic_numbers, [26, 26]);
    close(pos(&s)[0], [2.645_886_05, 0.0, 0.0]);
    let abs = "%BLOCK LATTICE_CART\nnm\n1 0 0\n0 1 0\n0 0 1\n%ENDBLOCK LATTICE_CART\n\
               %BLOCK POSITIONS_ABS\nang\nO 1 2 3\n%ENDBLOCK POSITIONS_ABS\n";
    let s = one("cell", abs);
    close(pos(&s)[0], [1.0, 2.0, 3.0]);
    close(s.cell.unwrap()[0], [10.0, 0.0, 0.0]);
    fails("cell", "", "LATTICE_CART or LATTICE_ABC");
    fails("cell", &abs.replace("0 0 1\n", ""), "3 rows");
    fails("cell", &abs.replace("nm", "furlong"), "unit");
    fails("cell", &abs.replace("O 1 2 3", "O 1 2"), "bad position row");
    fails(
        "cell",
        &abs.replace("O 1 2 3", "Qq 1 2 3"),
        "names no element",
    );
    fails("cell", &abs.replace("POSITIONS_ABS", "OTHER"), "POSITIONS");
    fails("cell", &text.replace("90 90 90", "90 90"), "6 numbers");
    fails("cell", &text.replace("90 90 90", "10 10 170"), "angles");
    fails("cell", &text.replace("10 10 10", "0 10 10"), "degenerate");
}

const PWI: &str = "&CONTROL\n/\n&SYSTEM\n ibrav = 0, celldm(1) = 10.0, nat = 2, ntyp = 1\n/\n\
ATOMIC_SPECIES\n Si 28.0 Si.upf\nCELL_PARAMETERS (alat)\n 1 0 0\n 0 1 0\n 0 0 1\n\
ATOMIC_POSITIONS {crystal}\n Si 0 0 0\n Si1 0.25 0.25 0.25 ! comment\n";

#[test]
fn pwi_units_and_bravais_lattices() {
    let a = 10.0 * 0.529_177_210_903;
    let s = one("pwi", PWI);
    close(pos(&s)[1], [a / 4.0; 3]);
    let alat = PWI.replace("{crystal}", "alat");
    close(pos(&one("pwi", &alat))[1], [a / 4.0; 3]);
    let bohr = PWI.replace("{crystal}", "bohr");
    close(pos(&one("pwi", &bohr))[1], [0.25 * 0.529_177_210_903; 3]);
    let ibrav = |n: &str| {
        PWI.replace(
            "ibrav = 0",
            &format!("ibrav = {n}, celldm(2)=2, celldm(3)=3"),
        )
    };
    for (n, last) in [
        ("1", a),
        ("2", 0.0),
        ("3", a / 2.0),
        ("4", 3.0 * a),
        ("6", 3.0 * a),
        ("8", 3.0 * a),
    ] {
        let c = one("pwi", &ibrav(n)).cell.unwrap();
        assert!((c[2][2] - last).abs() < 1e-6, "ibrav {n}: {c:?}");
    }
    let lengths = PWI.replace("ibrav = 0, celldm(1) = 10.0", "ibrav=8, A=4, B=5, C=6");
    close(one("pwi", &lengths).cell.unwrap()[1], [0.0, 5.0, 0.0]);
    fails("pwi", &ibrav("14"), "not supported");
    fails(
        "pwi",
        &PWI.replace("ibrav = 0, celldm(1) = 10.0", "ibrav=8, A=4"),
        "needs celldm(2)",
    );
    fails(
        "pwi",
        &PWI.replace("ibrav = 0, celldm(1) = 10.0", "ibrav=1"),
        "without celldm(1)",
    );
    fails("pwi", &PWI.replace("ibrav = 0,", ""), "no ibrav");
    fails("pwi", &PWI.replace("nat = 2", "nat = 999999"), "exceeds");
    fails("pwi", &PWI.replace("nat = 2", "nat = 3"), "fewer positions");
    fails("pwi", &PWI.replace("nat = 2,", ""), "no nat");
    fails(
        "pwi",
        &PWI.replace("(alat)", "(furlong)"),
        "unsupported CELL_PARAMETERS",
    );
    fails(
        "pwi",
        &PWI.replace("CELL_PARAMETERS", "OTHER"),
        "no CELL_PARAMETERS",
    );
    fails(
        "pwi",
        &PWI.replace(" 0 0 1\nATOMIC", "ATOMIC"),
        "bad CELL_PARAMETERS",
    );
    fails(
        "pwi",
        &PWI.replace("{crystal}", "{crystal_sg}"),
        "unsupported ATOMIC_POSITIONS",
    );
    fails(
        "pwi",
        &PWI.replace("Si 0 0 0", "Si 0 0"),
        "bad position line",
    );
    fails(
        "pwi",
        &PWI.replace("ATOMIC_POSITIONS", "OTHER"),
        "no ATOMIC_POSITIONS",
    );
}

const CP2K: &str = "&GLOBAL\n PROJECT test\n&END\n&FORCE_EVAL\n &DFT\n  CHARGE -1\n  MULTIP 2\n &END DFT\n\
 &SUBSYS\n  &CELL\n   ABC [bohr] 10 10 10\n   ALPHA_BETA_GAMMA 90 90 90\n  &END CELL\n\
  &COORD\n   SCALED\n   O1 0.5 0 0\n  &END COORD\n &END SUBSYS\n&END FORCE_EVAL\n";

#[test]
fn cp2k_cells_units_and_scaled_coordinates() {
    let s = one("cp2k", CP2K);
    assert_eq!((s.charge, s.multiplicity), (Some(-1), Some(2)));
    assert_eq!(s.title, "test");
    close(pos(&s)[0], [2.645_886_05, 0.0, 0.0]);
    let plain = CP2K.replace("SCALED", "SCALED F\n   UNIT bohr");
    close(pos(&one("cp2k", &plain))[0], [0.264_588_605, 0.0, 0.0]);
    let no_cell = plain.replace("ABC [bohr] 10 10 10", "PERIODIC NONE");
    assert!(one("cp2k", &no_cell).cell.is_none());
    fails(
        "cp2k",
        &CP2K.replace("ABC [bohr] 10 10 10", "PERIODIC NONE"),
        "no &CELL",
    );
    fails("cp2k", &CP2K.replace("&COORD", "&KIND"), "no &COORD");
    fails("cp2k", &plain.replace("UNIT bohr", "UNIT furlong"), "unit");
    fails(
        "cp2k",
        &plain.replace("UNIT bohr", "UNIT"),
        "without a value",
    );
    fails(
        "cp2k",
        &CP2K.replace("O1 0.5 0 0", "O1 0.5 0"),
        "bad coordinate",
    );
}

const FDF: &str = "SystemName two\nLattice_Constant 2.0 Ang\n%block LatticeVectors\n2 0 0\n0 3 0\n0 0 4\n%endblock LatticeVectors\n\
%block Chemical_Species_Label\n1 8 O\n2 -1 ghost\n%endblock Chemical_Species_Label\n\
AtomicCoordinatesFormat Fractional # comment\n\
%block AtomicCoordinatesAndAtomicSpecies\n0.5 0.5 0.5 1\n%endblock AtomicCoordinatesAndAtomicSpecies\n";

#[test]
fn fdf_formats_and_errors() {
    let s = one("fdf", FDF);
    assert_eq!(s.title, "two");
    close(pos(&s)[0], [2.0, 3.0, 4.0]);
    let with = |f: &str| pos(&one("fdf", &FDF.replace("Fractional", f)))[0];
    close(with("Ang"), [0.5; 3]);
    close(with("ScaledCartesian"), [1.0; 3]);
    close(with("NotScaledCartesianBohr"), [0.264_588_605_45; 3]);
    let abc = FDF
        .replace("LatticeVectors", "LatticeParameters")
        .replace("2 0 0\n0 3 0\n0 0 4", "1 2 3 90 90 90");
    close(one("fdf", &abc).cell.unwrap()[2], [0.0, 0.0, 6.0]);
    fails(
        "fdf",
        &FDF.replace("Fractional", "Other"),
        "unsupported coordinate format",
    );
    fails(
        "fdf",
        &FDF.replace("2.0 Ang", "x Ang"),
        "bad LatticeConstant",
    );
    fails("fdf", &FDF.replace("2.0 Ang", "2.0 pc"), "unit");
    fails(
        "fdf",
        &FDF.replace("Lattice_Constant 2.0 Ang", ""),
        "without LatticeConstant",
    );
    fails("fdf", &FDF.replace("0 0 4\n", ""), "3 rows");
    fails("fdf", &FDF.replace("0 0 4", "0 0"), "bad vector row");
    fails("fdf", &abc.replace("90 90 90", "90 90"), "6 numbers");
    fails(
        "fdf",
        &FDF.replace("Chemical_Species_Label", "Other"),
        "ChemicalSpeciesLabel",
    );
    fails("fdf", &FDF.replace("1 8 O", "1"), "bad species row");
    fails(
        "fdf",
        &FDF.replace("0.5 0.5 0.5 1", "0.5 0.5 0.5 2"),
        "no element species",
    );
    fails(
        "fdf",
        &FDF.replace("0.5 0.5 0.5 1", "0.5"),
        "bad coordinate row",
    );
    fails(
        "fdf",
        &FDF.replace("AtomicCoordinatesAndAtomicSpecies", "X"),
        "no AtomicCoordinates",
    );
    fails("fdf", &format!("%include other.fdf\n{FDF}"), "include");
}

#[test]
fn input_decks_are_detected_by_name_and_content() {
    assert_eq!(hub_detect_format(Some("job.inp"), CP2K), Some("cp2k"));
    assert_eq!(hub_detect_format(Some("job.in"), PWI), Some("pwi"));
    assert_eq!(
        hub_detect_format(Some("job.inp"), " $CONTRL $END"),
        Some("inp")
    );
    assert_eq!(hub_detect_format(None, PWI), Some("pwi"));
    assert_eq!(hub_detect_format(Some("si.cell"), ""), Some("cell"));
    assert_eq!(hub_detect_format(Some("si.fdf"), ""), Some("fdf"));
    assert_eq!(hub_detect_format(Some("si.gen"), ""), Some("gen"));
    assert_eq!(hub_detect_format(Some("si.extxyz"), ""), Some("extxyz"));
    assert_eq!(hub_detect_format(Some("si.pwi"), ""), Some("pwi"));
}

#[test]
fn units_and_defaults() {
    assert!(hub_read("cell", "%BLOCK LATTICE_CART\n1 0 0\n0 1 0\n0 0 1\n%ENDBLOCK LATTICE_CART\n%BLOCK POSITIONS_ABS\n%ENDBLOCK POSITIONS_ABS\n", &HubOptions::default()).is_err());
    for (unit, x) in [("angstrom", 1.0), ("nm", 10.0)] {
        let text = CP2K.replace("SCALED", &format!("SCALED NO\n   UNIT {unit}"));
        close(pos(&one("cp2k", &text))[0], [0.5 * x, 0.0, 0.0]);
    }
    let default_angles = CP2K.replace("ALPHA_BETA_GAMMA 90 90 90", "PERIODIC XYZ");
    assert!(one("cp2k", &default_angles).cell.is_some());
    let named = CP2K.replace("PROJECT test", "PROJECT_NAME other");
    assert_eq!(one("cp2k", &named).title, "other");
    let mut s = salt();
    s.multiplicity = Some(3);
    let text = hub_write("cp2k", &[s], &HubOptions::default()).unwrap();
    assert_eq!(one("cp2k", &text).multiplicity, Some(3));
    let fdf = FDF.replace("Fractional", "Ang");
    for (unit, a) in [("Bohr", 0.529_177_210_903), ("nm", 10.0)] {
        let c = one("fdf", &fdf.replace("2.0 Ang", &format!("1.0 {unit}")));
        close(c.cell.unwrap()[0], [2.0 * a, 0.0, 0.0]);
    }
    fails("fdf", &FDF.replace("1 8 O", "x 8 O"), "bad species row");
    fails("fdf", &FDF.replace("1 8 O", "1 x O"), "bad species row");
    let bohr_cell = PWI.replace("(alat)", "bohr");
    assert!(one("pwi", &bohr_cell).cell.is_some());
}
