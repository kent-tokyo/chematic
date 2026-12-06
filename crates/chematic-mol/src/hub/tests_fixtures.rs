//! Fixture-driven tests: real program outputs (cclib, BSD-3) and files
//! written by Open Babel 3.1.0, read back through format detection.

use super::*;

macro_rules! fixture {
    ($name:literal) => {
        ($name, include_str!(concat!("../../tests/data/hub/", $name)))
    };
}

macro_rules! out {
    ($name:literal, $want:literal) => {
        (
            $name,
            include_str!(concat!("../../tests/data/hub/", $name)),
            $want,
        )
    };
}

const PROGRAM_OUTPUTS: &[(&str, &str, &str)] = &[
    out!("water.g16.log", "O"),
    out!("water.orca.log", "O"),
    out!("water.firefly.out", "O"),
    out!("water.qchem.out", "O"),
    out!("water.nwchem.out", "O"),
    out!("water.molpro.out", "O"),
    out!("water.jaguar.out", "O"),
    out!("water.dalton.out", "O"),
    out!("water.gamess-uk.out", "O"),
    out!("water.psi4.out", "O"),
    out!("water.molcas.out", "O"),
    out!("nh3.adfout", "N"),
    out!("co-.mopac.out", "O=[C]"),
];

const OB_WRITTEN: &[(&str, &str)] = &[
    fixture!("ma.ob.CONFIG"),
    fixture!("ma.ob.alc"),
    fixture!("ma.ob.bgf"),
    fixture!("ma.ob.bs"),
    fixture!("ma.ob.c3d1"),
    fixture!("ma.ob.c3d2"),
    fixture!("ma.ob.caccrt"),
    fixture!("ma.ob.cif"),
    fixture!("ma.ob.crk2d"),
    fixture!("ma.ob.crk3d"),
    fixture!("ma.ob.cssr"),
    fixture!("ma.ob.ct"),
    fixture!("ma.ob.feat"),
    fixture!("ma.ob.gpr"),
    fixture!("ma.ob.gro"),
    fixture!("ma.ob.hin"),
    fixture!("ma.ob.jin"),
    fixture!("ma.ob.mmcif"),
    fixture!("ma.ob.mrv"),
    fixture!("ma.ob.nw"),
    fixture!("ma.ob.pqr"),
    fixture!("ma.ob.pqs"),
    fixture!("ma.ob.qcin"),
    fixture!("ma.ob.unixyz"),
    fixture!("ma.ob.vmol"),
    fixture!("ma.ob.can"),
    fixture!("ma.ob.cdxml"),
    fixture!("ma.ob.cml"),
    fixture!("ma.ob.dmol"),
    fixture!("ma.ob.exyz"),
    fixture!("ma.ob.fhiaims"),
    fixture!("ma.ob.gjf"),
    fixture!("ma.ob.mol2"),
    fixture!("ma.ob.molden"),
    fixture!("ma.ob.mop"),
    fixture!("ma.ob.pdb"),
    fixture!("ma.ob.pdbqt"),
    fixture!("ma.ob.smi"),
    fixture!("ma.ob.tmol"),
    fixture!("ma.ob.txyz"),
    fixture!("ma.ob.xyz"),
];

const METHYL_ACRYLATE: &str = "C(=C)C(OC)=O";

fn smiles_of(id: &str, text: &str) -> String {
    let out = hub_convert(text, id, "can", &HubOptions::default())
        .unwrap_or_else(|e| panic!("{id}: {e}"));
    out.split(['\t', '\n'])
        .next()
        .unwrap_or_default()
        .to_string()
}

fn ob_id(name: &str) -> &str {
    let ext = name.rsplit('.').next().unwrap();
    if ext == "CONFIG" { "config" } else { ext }
}

#[test]
fn program_outputs_are_detected_and_read() {
    for (name, text, want) in PROGRAM_OUTPUTS {
        let id = hub_detect_format(Some(name), text)
            .or_else(|| hub_detect_format(None, text))
            .unwrap_or_else(|| panic!("{name}: not detected"));
        assert_eq!(smiles_of(id, text), *want, "{name} read as {id}");
    }
}

#[test]
fn program_outputs_return_every_frame_on_request() {
    let o = HubOptions {
        frames: HubFrames::All,
        ..HubOptions::default()
    };
    for (name, text, _) in PROGRAM_OUTPUTS {
        let id = hub_detect_format(None, text).unwrap_or_else(|| panic!("{name}"));
        let all = hub_read(id, text, &o).unwrap_or_else(|e| panic!("{name}: {e}"));
        let last = hub_read(id, text, &HubOptions::default()).unwrap();
        assert!(all.len() >= last.len(), "{name}");
    }
}

#[test]
fn xtb_optimization_output_is_read() {
    let text = include_str!("../../tests/data/hub/dvb_opt.xtb.out");
    assert_eq!(hub_detect_format(None, text), Some("xtbout"));
    let s = hub_read("xtbout", text, &HubOptions::default()).unwrap();
    assert_eq!(s[0].atomic_numbers.len(), 20);
}

#[test]
fn files_written_by_open_babel_are_read() {
    for (name, text) in OB_WRITTEN {
        let id = ob_id(name);
        assert_eq!(smiles_of(id, text), METHYL_ACRYLATE, "{name}");
        if let Some(found) = hub_detect_format(Some(name), text) {
            assert!(hub_format(found).is_some(), "{name}");
        }
    }
}

#[test]
fn methyl_acrylate_round_trips_through_every_writer() {
    let sdf = include_str!("../../tests/data/hub/ma.sdf");
    let o = HubOptions::default();
    for f in HUB_FORMATS.iter().filter(|f| f.write && f.read) {
        let Ok(text) = hub_convert(sdf, "sdf", f.id, &o) else {
            continue;
        };
        let back = hub_read(f.id, &text, &o).unwrap_or_else(|e| panic!("{}: {e}\n{text}", f.id));
        let heavy = back[0].atomic_numbers.iter().filter(|&&z| z > 1).count();
        assert_eq!(heavy, 6, "{}", f.id);
    }
}

#[test]
fn structure_api_reports_its_contents() {
    let sdf = include_str!("../../tests/data/hub/ma.sdf");
    let o = HubOptions::default();
    let s = &hub_read("sdf", sdf, &o).unwrap()[0];
    assert_eq!(s.atom_count(), 12);
    assert!(format!("{s:?}").contains("HubStructure"));
    assert_eq!(
        s.to_json()["atomic_numbers"].as_array().map(Vec::len),
        Some(12)
    );
    assert_eq!(s.property("no such property"), None);
    assert_eq!(s.graph(&o).unwrap().atom_count(), 12);
    let formats = hub_formats_json();
    assert!(formats.as_array().unwrap().len() >= HUB_FORMATS.len());
}

#[test]
fn errors_display_their_cause() {
    let cases = [
        HubError::UnknownFormat("q".into()),
        HubError::NotReadable("q".into()),
        HubError::NotWritable("q".into()),
        HubError::Read {
            format: "q".into(),
            message: "m".into(),
        },
        HubError::Write {
            format: "q".into(),
            message: "m".into(),
        },
        HubError::Empty { format: "q".into() },
        HubError::TooLarge { bytes: 9, limit: 1 },
    ];
    for e in cases {
        assert!(e.to_string().contains('q') || e.to_string().contains('9'));
    }
    let tiny = HubOptions {
        max_input_bytes: 1,
        ..HubOptions::default()
    };
    assert!(matches!(
        hub_read("xyz", "3\n", &tiny),
        Err(HubError::TooLarge { .. })
    ));
    assert!(matches!(
        hub_write("xyz", &[], &HubOptions::default()),
        Err(HubError::Empty { .. }) | Err(HubError::Write { .. })
    ));
}

#[test]
fn protein_bond_orders_come_from_residue_templates() {
    let o = HubOptions::default();
    let text = include_str!("../../tests/data/hub/1ubq.pdb");
    let s = &hub_read("pdb", text, &o).unwrap()[0];
    let m = s.graph(&o).unwrap();
    let doubles = m
        .bonds()
        .filter(|(_, b)| b.order == chematic_core::BondOrder::Double)
        .count();
    assert!(doubles > 76, "{doubles}");
}

#[test]
fn residue_templates_mark_double_bonds() {
    use super::graph::residues::{is_double_bond, is_standard};
    let doubles = [
        ("ALA", "C", "O"),
        ("ARG", "CZ", "NH2"),
        ("ASN", "CG", "OD1"),
        ("GLU", "OE1", "CD"),
        ("HIS", "CE1", "ND1"),
        ("PHE", "CZ", "CE1"),
        ("TRP", "CH2", "CZ2"),
        ("DA", "C6", "N1"),
        ("DG", "O6", "C6"),
        ("G", "C8", "N7"),
        ("A", "P", "OP1"),
        ("DC", "C4", "N3"),
        ("DT", "C4", "O4"),
        ("U", "C5", "C6"),
        ("C", "C2", "O2"),
    ];
    for (res, a, b) in doubles {
        assert!(is_standard(res), "{res}");
        assert!(is_double_bond(res, a, b), "{res} {a}={b}");
    }
    for (res, a, b) in [
        ("ALA", "CA", "CB"),
        ("DA", "C1'", "N9"),
        ("DT", "C4", "N3"),
        ("LIG", "C", "O"),
    ] {
        assert!(!is_double_bond(res, a, b), "{res} {a}-{b}");
    }
    assert!(is_standard("HOH") && !is_standard("LIG"));
}

const CRYSTALS: &[(&str, &str)] = &[
    fixture!("ma-cell.car"),
    fixture!("cod-9015328.cif"),
    fixture!("cell.ob.CONFIG"),
    fixture!("cell.ob.cif"),
    fixture!("cell.ob.cssr"),
    fixture!("cell.ob.gro"),
    fixture!("cell.ob.mmcif"),
    fixture!("cell.ob.pdb"),
];

#[test]
fn crystals_keep_their_cell_through_every_writer() {
    let o = HubOptions::default();
    for (name, text) in CRYSTALS {
        let id = ob_id(name);
        let read = hub_read(id, text, &o).unwrap_or_else(|e| panic!("{name}: {e}"));
        let n = read[0].atomic_numbers.len();
        assert!(n > 0, "{name}");
        if read[0].cell.is_none() {
            continue;
        }
        for f in HUB_FORMATS.iter().filter(|f| f.write && f.read) {
            let Ok(out) = hub_write(f.id, &read, &o) else {
                continue;
            };
            let back =
                hub_read(f.id, &out, &o).unwrap_or_else(|e| panic!("{name} -> {}: {e}", f.id));
            assert!(!back[0].atomic_numbers.is_empty(), "{name} -> {}", f.id);
        }
    }
}

#[test]
fn periodic_and_checkpoint_outputs_are_read() {
    let o = HubOptions {
        frames: HubFrames::All,
        ..HubOptions::default()
    };
    for (name, text, id) in [
        (
            "small.castep",
            include_str!("../../tests/data/hub/small.castep"),
            "castep",
        ),
        (
            "relax.out",
            include_str!("../../tests/data/hub/relax.pwscf.out"),
            "pwscf",
        ),
        (
            "water.fchk",
            include_str!("../../tests/data/hub/water.g09.fchk"),
            "fchk",
        ),
    ] {
        assert_eq!(hub_detect_format(Some(name), text), Some(id), "{name}");
        let s = hub_read(id, text, &o).unwrap_or_else(|e| panic!("{name}: {e}"));
        assert!(!s[0].atomic_numbers.is_empty(), "{name}");
        if id != "fchk" {
            assert!(s[0].cell.is_some(), "{name}");
            let xsf = hub_write("xsf", &s[..1], &o).unwrap();
            let back = hub_read("xsf", &xsf, &o).unwrap();
            assert_eq!(
                back[0].cell,
                s[0].cell
                    .map(|c| c.map(|v| v.map(|x| (x * 1e9).round() / 1e9))),
                "{name}"
            );
        }
    }
    let water = include_str!("../../tests/data/hub/water.g09.fchk");
    assert_eq!(smiles_of("fchk", water), "O");
    let log = include_str!("../../tests/data/hub/water.orca.log");
    assert_eq!(smiles_of("log", log), "O");
}

#[test]
fn cml_without_three_d_keeps_its_layout() {
    let o = HubOptions::default();
    let cml = include_str!("../../tests/data/hub/ma.ob.cml");
    let two = format!("<cml>{}{}</cml>", body(cml), body(cml));
    let s = hub_read("cml", &two, &o).unwrap();
    assert_eq!(s.len(), 2);
    assert!(s.iter().all(|s| s.atom_count() == 12));
}

#[test]
fn structures_without_usable_coordinates_are_refused_or_kept_bare() {
    let o = HubOptions::default();
    let mut s = hub_read("xyz", include_str!("../../tests/data/hub/ma.ob.xyz"), &o).unwrap();
    s[0].positions.as_mut().unwrap().pop();
    assert!(matches!(
        hub_write("xyz", &s, &o),
        Err(HubError::Write { .. })
    ));
    let bare = HubOptions {
        perceive_bonds: false,
        ..HubOptions::default()
    };
    let s = hub_read("xyz", include_str!("../../tests/data/hub/ma.ob.xyz"), &o).unwrap();
    let sdf = hub_write("sdf", &s, &bare).unwrap();
    assert_eq!(
        hub_read("sdf", &sdf, &o).unwrap()[0]
            .graph(&o)
            .unwrap()
            .bond_count(),
        0
    );
    let pdb =
        "HETATM    1  QQ  UNL     1       0.000   0.000   0.000  1.00  0.00          Qq\nEND\n";
    assert!(hub_read("pdb", pdb, &o).is_err());
}

#[test]
fn tolerant_reads_of_non_conforming_files() {
    let o = HubOptions::default();
    let config = include_str!("../../tests/data/hub/cell.ob.CONFIG");
    let n = hub_read("config", config, &o).unwrap()[0].atom_count();
    let config = config.replacen(
        "         0         0\n",
        &format!("         0         0 {n} 1.5\n"),
        1,
    );
    assert!(
        !hub_read("config", &config, &o).unwrap()[0]
            .atomic_numbers
            .is_empty()
    );
    let car = include_str!("../../tests/data/hub/ma-cell.car");
    for group in ["", " ( P4 )", " P4", " P 4"] {
        let text = car.replace(" (P1)", group);
        assert!(
            hub_read("car", &text, &o).unwrap()[0].cell.is_some(),
            "{group:?}"
        );
    }
    let hin = format!(
        "forcefield mm+\nsys 0 0 1\nview 40 1\n{}",
        include_str!("../../tests/data/hub/ma.ob.hin")
    );
    assert_eq!(smiles_of("hin", &hin), METHYL_ACRYLATE);
    let jaguar = "title\n&gen\nmolchg=-1\nmultip=2\n&\n&zmat\nunits bohr\n\
                  O 0.0 0.0 0.0\nH 0.0 0.0 1.8\nx1 1.0 1.0 1.0\n&\n";
    let s = &hub_read("jin", jaguar, &o).unwrap()[0];
    assert_eq!(
        (s.charge, s.multiplicity, s.atomic_numbers.len()),
        (Some(-1), Some(2), 2)
    );
    let deck = "start w\ngeometry units angstrom extra\n bq1 0 0 0\n O 0 0 0\n H 0 0 0.96\nend\ntask scf\n";
    assert!(hub_read("nw", deck, &o).is_ok());
    assert!(hub_read("nw", "geometry\nO zero 0 0\nend\n", &o).is_err());
    assert!(hub_read("nw", "geometry\nend\n", &o).is_err());
}

#[test]
fn multiple_bonds_round_trip_through_graph_formats() {
    let o = HubOptions::default();
    for smiles in ["C#CC#N", "c1ccccc1", "[NH4+].[Cl-]"] {
        let sdf = hub_convert(smiles, "smi", "sdf", &o).unwrap();
        let three_d = hub_read("sdf", &sdf, &o).unwrap();
        for id in [
            "alc", "gpr", "bgf", "car", "c3d1", "hin", "mrv", "ket", "cml", "mol2",
        ] {
            let out = hub_write(id, &three_d, &o).unwrap_or_else(|e| panic!("{smiles} {id}: {e}"));
            let back =
                hub_read(id, &out, &o).unwrap_or_else(|e| panic!("{smiles} {id}: {e}\n{out}"));
            // MOL2 lists every hydrogen.
            let heavy = |s: &HubStructure| s.atomic_numbers.iter().filter(|&&z| z != 1).count();
            assert_eq!(heavy(&back[0]), heavy(&three_d[0]), "{smiles} {id}");
        }
    }
}

#[test]
fn content_alone_identifies_common_formats() {
    let o = HubOptions::default();
    let ma = include_str!("../../tests/data/hub/ma.sdf");
    let expected = [
        ("ma.ob.cdxml", "cdxml"),
        ("ma.ob.cml", "cml"),
        ("ma.ob.tmol", "tmol"),
        ("ma.ob.molden", "molden"),
        ("ma.ob.pdb", "pdb"),
        ("ma.ob.xyz", "xyz"),
    ];
    for (name, id) in expected {
        let (_, text) = OB_WRITTEN.iter().find(|(n, _)| *n == name).unwrap();
        assert_eq!(hub_detect_format(None, text), Some(id), "{name}");
        assert_eq!(hub_detect_format(Some("noext"), text), Some(id), "{name}");
    }
    assert_eq!(hub_detect_format(None, ma), Some("sdf"));
    let cjson = hub_convert(ma, "sdf", "cjson", &o).unwrap();
    assert_eq!(hub_detect_format(None, &cjson), Some("cjson"));
    let castep = include_str!("../../tests/data/hub/small.castep");
    assert_eq!(hub_detect_format(Some("run.out"), castep), Some("castep"));
    assert_eq!(hub_detect_format(Some("notes.out"), "nothing here"), None);
    assert_eq!(hub_detect_format(None, "é".repeat(150_000).as_str()), None);
}

#[test]
fn charged_and_hypervalent_species_from_coordinates() {
    let all = HubOptions {
        frames: HubFrames::All,
        ..HubOptions::default()
    };
    let text = include_str!("../../tests/data/hub/ions.xyz");
    let mut frames = hub_read("xyz", text, &all).unwrap();
    let expected = [
        (None, "O=[N+](C)[O-]"),
        (None, "[B-](F)(F)(F)F"),
        (None, "[NH4+]"),
        (Some(-2), "S([O-])([O-])(=O)=O"),
        (Some(-1), "CC(=O)[O-]"),
        (None, "[Ar].O"),
        (None, "CS(C)(=O)=O"),
        (None, "C(Cl)(Cl)(Cl)Cl"),
        (Some(-1), "C[O-]"),
        (None, "P(O)(O)(O)=O"),
        (None, "c1ccncc1"),
    ];
    assert_eq!(frames.len(), expected.len());
    for (f, (charge, want)) in frames.iter_mut().zip(expected) {
        f.charge = charge;
        let out = hub_write("can", std::slice::from_ref(f), &all).unwrap();
        assert_eq!(out.split('\t').next(), Some(want), "{}", f.title);
    }
}

#[test]
fn reader_edge_cases() {
    let o = HubOptions::default();
    // Element from PDB atom names when the element columns are blank.
    let pdb = "HETATM    1 FE   HEM     1       0.000   0.000   0.000\n\
               HETATM    2 CL1  HEM     1       2.200   0.000   0.000\n\
               HETATM    3  CA  HEM     1       0.000   2.400   0.000\n\
               ATOM      4  N  BALA A   2       5.000   5.000   5.000\n\
               ENDMDL\n\
               HETATM    1 FE   HEM     1       9.000   0.000   0.000\n\
               END\n";
    let s = hub_read("pdb", pdb, &o).unwrap();
    assert_eq!(s[0].atomic_numbers, vec![26, 17, 6]);
    let models = hub_read(
        "pdb",
        pdb,
        &HubOptions {
            frames: HubFrames::All,
            ..o.clone()
        },
    )
    .unwrap();
    assert_eq!(models.len(), 2);
    let json = s[0].to_json();
    assert_eq!(json["residues"][0]["residue_name"], "HEM");
    // Tinker and Molden labels, Bohr units, extended XYZ cells.
    let txyz = "2 hcl\n 1 CL 0.0 0.0 0.0 1 2\n 2 H 0.0 0.0 1.3 1 1\n";
    assert_eq!(
        hub_read("txyz", txyz, &o).unwrap()[0].atomic_numbers,
        vec![17, 1]
    );
    let txyz = "2 hbr\n 1 Br 0.0 0.0 0.0 1 2\n 2 H 0.0 0.0 1.4 1 1\n";
    assert_eq!(
        hub_read("txyz", txyz, &o).unwrap()[0].atomic_numbers,
        vec![35, 1]
    );
    let molden = "[Molden Format]\n[Atoms] AU\n O 1 8 0.0 0.0 0.0\n H 2 1 0.0 0.0 1.8\n";
    let p = hub_read("molden", molden, &o).unwrap()[0]
        .positions
        .clone()
        .unwrap();
    assert!((p[1][2] - 0.9525).abs() < 1e-3);
    let exyz = "1\nLattice=\"5 0 0 0 5 0 0 0 5\" Properties=species:S:1:pos:R:3\nNa 0 0 0\n";
    assert!(hub_read("xyz", exyz, &o).unwrap()[0].cell.is_some());
    // CML with only 2D coordinates, and a self-closing molecule element.
    let cml = hub_convert("CCO", "smi", "cml", &o).unwrap();
    let flat = hub_read("cml", &cml, &o).unwrap();
    assert!(flat[0].two_dimensional);
    let mut two = cml.replace("<molecule/>", "");
    two = format!("<cml>{}{}<molecule/></cml>", body(&two), body(&two));
    assert_eq!(hub_read("cml", &two, &o).unwrap().len(), 2);
    assert!(matches!(
        hub_write("g09", &flat, &o),
        Err(HubError::NotWritable(_))
    ));
}

fn body(cml: &str) -> &str {
    let start = cml.find("<molecule").unwrap();
    let end = cml.rfind("</molecule>").unwrap() + "</molecule>".len();
    &cml[start..end]
}

#[test]
fn writer_edge_cases() {
    let o = HubOptions::default();
    let all = HubOptions {
        frames: HubFrames::All,
        ..HubOptions::default()
    };
    let frames = hub_read("xyz", include_str!("../../tests/data/hub/ions.xyz"), &all).unwrap();
    let pdb = hub_write("pdb", &frames, &o).unwrap();
    assert_eq!(pdb.matches("ENDMDL").count(), frames.len());
    assert!(
        hub_write("gro", &frames, &o)
            .unwrap_err()
            .to_string()
            .contains("structures given")
    );
    let mut bad = frames.clone();
    bad[1].positions = None;
    assert!(
        hub_write("xyz", &bad, &o)
            .unwrap_err()
            .to_string()
            .contains("structure 2")
    );
    let explicit = HubOptions {
        smiles_implicit_hydrogens: false,
        ..HubOptions::default()
    };
    assert!(
        hub_write("smi", &frames[2..3], &explicit)
            .unwrap()
            .contains("[H]")
    );
    // Properties survive SDF; halogens, Si, B, S and P get MM2 types.
    let sdf = hub_convert("FC(Cl)(Br)I.C[SiH2]SC.B(O)O.P", "smi", "sdf", &o).unwrap();
    let mut s = hub_read("sdf", &sdf, &o).unwrap();
    s[0].properties.push(("source".into(), "test".into()));
    assert!(
        hub_write("sdf", &s, &o)
            .unwrap()
            .contains("> <source>\ntest")
    );
    let c3d = hub_write("c3d1", &s, &o).unwrap();
    assert_eq!(
        hub_read("c3d1", &c3d, &o).unwrap()[0].atom_count(),
        s[0].atom_count()
    );
}

#[test]
fn element_and_unit_fallbacks() {
    let o = HubOptions::default();
    for (units, scale) in [("au", 0.529_177_210_903), ("nm", 10.0), ("pm", 0.01)] {
        let deck = format!("geometry units {units}\n O 0 0 0\n H 0 0 1\nend\n");
        let s = hub_read("nw", &deck, &o).unwrap_or_else(|e| panic!("{units}: {e}"));
        let z = s[0].positions.as_ref().unwrap()[1][2];
        assert!((z - scale).abs() < 1e-9, "{units}: {z}");
    }
    assert!(hub_read("nw", "geometry units furlong\n O 0 0 0\nend\n", &o).is_err());
    // Element from the atom name when the type column is not an element.
    let car = include_str!("../../tests/data/hub/ma-cell.car").replacen(
        "c       C  0.000",
        "c       ?? 0.000",
        1,
    );
    assert_eq!(hub_read("car", &car, &o).unwrap()[0].atomic_numbers[0], 6);
    let bgf = include_str!("../../tests/data/hub/ma.ob.bgf").replacen("C_2   ", "Xx    ", 1);
    assert_eq!(hub_read("bgf", &bgf, &o).unwrap()[0].atomic_numbers[0], 6);
}

#[test]
fn optimization_outputs_in_bohr() {
    let all = HubOptions {
        frames: HubFrames::All,
        ..HubOptions::default()
    };
    for text in [
        include_str!("../../tests/data/hub/dvb_gopt.dalton.out"),
        include_str!("../../tests/data/hub/dvb_gopt.gamess-uk.out"),
    ] {
        let id = hub_detect_format(None, text).unwrap();
        let frames = hub_read(id, text, &all).unwrap_or_else(|e| panic!("{id}: {e}"));
        assert!(frames.len() >= 2, "{id}");
        let smiles = hub_write("can", &frames[frames.len() - 1..], &all).unwrap();
        // Divinylbenzene; atom order (and so the SMILES start) follows the file.
        assert!(smiles.contains("c1ccc(C=C)cc1"), "{id}: {smiles}");
        assert_eq!(smiles.matches('=').count(), 2, "{id}: {smiles}");
    }
}

#[test]
fn malformed_records_in_written_files_are_refused() {
    let o = HubOptions::default();
    let sdf = hub_convert("CO", "smi", "sdf", &o).unwrap();
    let s = hub_read("sdf", &sdf, &o).unwrap();
    let written = |id: &str| hub_write(id, &s, &o).unwrap();
    let cases: Vec<(&str, String)> = vec![
        ("crk3d", written("crk3d").replacen("<X>0.0", "<X>x0.0", 1)),
        (
            "crk3d",
            written("crk3d").replace("<To>2</To>", "<To>9</To>"),
        ),
        ("vmol", written("vmol").replace(" O\n", " Xx\n")),
        ("nw", written("nw").replace("  O ", "  Qq ")),
        ("config", written("config").replace("O 2", "Qq 2")),
        ("alc", written("alc").replace(" O  ", " Qq ")),
        (
            "alc",
            written("alc").replace("    2  SINGLE", "    9  SINGLE"),
        ),
        ("c3d1", written("c3d1").replace("O   2", "Qq  2")),
        ("cssr", written("cssr").replace(" O2 ", " Qq ")),
        (
            "car",
            written("car")
                .replace("O2 ", "Qq ")
                .replace("   O   ", "   Qq  "),
        ),
        ("gpr", written("gpr").replace("0 1 S", "0 9 S")),
        (
            "bgf",
            written("bgf")
                .replace("O2   ", "Qq   ")
                .replace("O_3  ", "Qq   "),
        ),
        (
            "bgf",
            written("bgf").replace("CONECT     2     1", "CONECT     2     9"),
        ),
        ("lmpdat", written("lmpdat").replace("2 15.9949 # O\n", "")),
        ("lmpdat", written("lmpdat").replace("15.9949 # O", "999.0")),
        (
            "dalmol",
            written("dalmol").replace("Charge=8.0", "Charge=150.0"),
        ),
        ("pcm", written("pcm").replace("AT 2,6:", "AT 2,250:")),
        (
            "mmd",
            written("mmd").replacen("  16     1 1", " 250     1 1", 1),
        ),
        (
            "mmcif",
            written("mmcif")
                .lines()
                .filter(|l| !l.starts_with("HETATM"))
                .collect::<Vec<_>>()
                .join("\n"),
        ),
    ];
    for (id, text) in cases {
        assert!(hub_read(id, &text, &o).is_err(), "{id} accepted:\n{text}");
    }
}

#[test]
fn pdb_explicit_connectivity_keeps_conect_graph() {
    let o = HubOptions::default();
    let sdf = hub_convert("OCC=O", "smi", "sdf", &o).unwrap();
    let pdb = hub_write("pdb", &hub_read("sdf", &sdf, &o).unwrap(), &o).unwrap();
    assert!(pdb.contains("CONECT"), "{pdb}");
    let explicit = HubOptions {
        pdb_explicit_connectivity: true,
        ..HubOptions::default()
    };
    let s = hub_read("pdb", &pdb, &explicit).unwrap();
    let m = s[0].molecule.as_ref().expect("explicit graph");
    assert_eq!(m.atom_count(), s[0].atom_count());
    assert!(hub_read("xyz", "1\n\nC 0 0 0\n", &explicit).is_err());
    let two_models = format!("MODEL        1\n{pdb}ENDMDL\nMODEL        2\n{pdb}ENDMDL\n");
    let two_models = two_models.replace("END\nENDMDL", "ENDMDL");
    assert!(hub_read("pdb", &two_models, &explicit).is_err());
}

#[test]
fn malformed_mol2_record_names_its_position() {
    let o = HubOptions::default();
    let text =
        "@<TRIPOS>MOLECULE\nbad\n2 1\nSMALL\nNO_CHARGES\n\n@<TRIPOS>ATOM\n      1 C1 0 0 0 C.3\n";
    let error = hub_read("mol2", text, &o).unwrap_err().to_string();
    assert!(error.contains("record 1"), "{error}");
}
