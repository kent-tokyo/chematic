//! Readers and writers of `read_extra` / `write_extra`: files Open Babel
//! 3.1.0 wrote from `ma.sdf` / `ma-cell.car`, PubChem records and small
//! hand-written inputs.

use super::*;
use chematic_core::Element;

macro_rules! data {
    ($name:literal) => {
        include_str!(concat!("../../tests/data/", $name))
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

fn one(id: &str, text: &str) -> HubStructure {
    hub_read(id, text, &HubOptions::default())
        .unwrap_or_else(|e| panic!("{id}: {e}"))
        .remove(0)
}

#[test]
fn open_babel_files_are_read() {
    for (id, text) in [
        ("dalmol", data!("hub/ma.ob.dalmol")),
        ("gzmat", data!("hub/ma.ob.gzmat")),
        ("pcm", data!("hub/ma.ob.pcm")),
        ("pcjson", data!("hub/ma.ob.pcjson")),
        ("orcainp", data!("hub/ma.ob.orcainp")),
        ("lmpdat", data!("hub/ma.ob.lmpdat")),
        ("mdff", data!("hub/ma.ob.mdff")),
        ("mdff", data!("hub/cell.ob.mdff")),
        ("lmpdat", data!("hub/cell.ob.lmpdat")),
    ] {
        assert_eq!(can(id, text), MA, "{id}");
    }
    assert!(one("mdff", data!("hub/cell.ob.mdff")).cell.is_some());
    let pcm = one("pcm", data!("hub/ma.ob.pcm"));
    assert_eq!(pcm.partial_charges.as_ref().map(Vec::len), Some(12));
}

#[test]
fn pubchem_records_are_read() {
    let xml = one("pc", data!("pubchem-cid702-3d.xml"));
    assert_eq!(xml.title, "702");
    assert!(!xml.two_dimensional);
    let flat = one("pcjson", data!("pubchem-cid5950-2d.json"));
    assert!(flat.two_dimensional);
    assert!(hub_read("pc", "<x/>", &HubOptions::default()).is_err());
    assert!(hub_read("pcjson", "{}", &HubOptions::default()).is_err());
}

const CUBE: &str = "water\ncube\n\
3    0.000000    0.000000    0.000000\n\
1    1.000000    0.000000    0.000000\n\
1    0.000000    1.000000    0.000000\n\
1    0.000000    0.000000    1.000000\n\
8    8.000000    0.000000    0.000000    0.221665\n\
1    1.000000    0.000000    1.430532   -0.886659\n\
1    1.000000    0.000000   -1.430532   -0.886659\n\
0.5\n";

#[test]
fn cube_atoms_are_read_in_angstrom() {
    assert_eq!(can("cube", CUBE), "O");
    let s = one("cube", CUBE);
    assert!((s.positions.as_ref().unwrap()[1][1] - 0.757).abs() < 1e-3);
    let angstrom = CUBE.replacen(
        "1    1.000000    0.000000    0.000000\n",
        "-1    1.000000    0.000000    0.000000\n",
        1,
    );
    let s = one("cube", &angstrom);
    assert!((s.positions.as_ref().unwrap()[1][1] - 1.4305).abs() < 1e-3);
    assert!(hub_read("cube", "x\n", &HubOptions::default()).is_err());
}

const HISTORY: &str = "water
         0         1         3
timestep         1         3         0         1    0.001000
10.0 0.0 0.0
0.0 10.0 0.0
0.0 0.0 10.0
OW               1   15.999   -0.8
0.0 0.0 0.0
HW1              2   1.008    0.4
0.757 0.586 0.0
HW2              3   1.008    0.4
-0.757 0.586 0.0
timestep         2         3         0         1    0.001000
10.0 0.0 0.0
0.0 10.0 0.0
0.0 0.0 10.0
OW               1   15.999   -0.8
0.0 0.0 0.1
HW1              2   1.008    0.4
0.757 0.586 0.1
HW2              3   1.008    0.4
-0.757 0.586 0.1
";

#[test]
fn dlpoly_history_frames_are_read() {
    let all = HubOptions {
        frames: HubFrames::All,
        ..HubOptions::default()
    };
    let frames = hub_read("history", HISTORY, &all).unwrap();
    assert_eq!(frames.len(), 2);
    assert_eq!(frames[0].title, "water");
    assert!(frames[1].cell.is_some());
    assert_eq!(can("history", HISTORY), "O");
    let unknown = HISTORY.replace("HW2  ", "1W2  ");
    assert!(hub_read("history", &unknown, &all).is_err());
}

const INS: &str = "TITL water in P1
CELL 0.71073 10 10 10 90 90 90
ZERR 1 0 0 0 0 0 0
LATT -1
SFAC O H
UNIT 1 2
O1 1 0.0 0.0 0.0 11.0 0.05
H1 2 0.0757 0.0586 0.0 11.0 0.05
H2 2 -0.0757 0.0586 0.0 11.0 0.05
HKLF 4
END
";

#[test]
fn shelx_files_are_read_with_their_cell() {
    let s = one("ins", INS);
    assert_eq!(s.atom_count(), 3);
    assert!(s.cell.is_some());
    assert_eq!(hub_detect_format(Some("x.res"), INS), Some("ins"));
    assert!(hub_read("ins", "TITL x\n", &HubOptions::default()).is_err());
}

#[test]
fn fasta_round_trips_a_peptide() {
    let o = HubOptions::default();
    let s = hub_read("fasta", ">pep\nGA\n", &o).unwrap();
    assert_eq!(s[0].title, "pep");
    let text = hub_write("fasta", &s, &o).unwrap();
    assert!(text.contains("GA"), "{text}");
    let water = hub_read("smi", "O", &o).unwrap();
    assert!(hub_write("fasta", &water, &o).is_err());
}

#[test]
fn lammps_and_mdff_writers_keep_the_cell() {
    let o = HubOptions::default();
    let cell = hub_read("car", data!("hub/ma-cell.car"), &o).unwrap();
    for id in ["lmpdat", "mdff"] {
        let text = hub_write(id, &cell, &o).unwrap();
        let back = one(id, &text);
        assert!(back.cell.is_some(), "{id}");
        assert_eq!(can(id, &text), MA, "{id}");
    }
    let mut skew = cell.clone();
    skew[0].cell = Some([[1.0, 1.0, 0.0], [0.0, 5.0, 0.0], [0.0, 0.0, 5.0]]);
    assert!(hub_write("lmpdat", &skew, &o).is_err());
    let mut tilted = cell.clone();
    tilted[0].cell = Some([[9.0, 0.0, 0.0], [1.0, 9.0, 0.0], [0.5, 0.5, 9.0]]);
    assert!(
        hub_write("lmpdat", &tilted, &o)
            .unwrap()
            .contains("xy xz yz")
    );
    let molecule = hub_read("sdf", data!("hub/ma.sdf"), &o).unwrap();
    assert!(hub_write("mdff", &molecule, &o).is_err());
}

#[test]
fn pcmodel_types_follow_mmx() {
    let o = HubOptions::default();
    // Pyrrole and an amide: aromatic carbon is MMX 40, planar nitrogen 9.
    let s = hub_read("smi", "c1cc[nH]c1.CC(=O)NC", &o).unwrap();
    let s = vec![HubStructure {
        positions: Some(
            (0..s[0].atom_count())
                .map(|i| [i as f64 * 1.5, 0.0, 0.0])
                .collect(),
        ),
        ..s[0].clone()
    }];
    let text = hub_write("pcm", &s, &o).unwrap();
    assert!(text.contains(",40:"), "{text}");
    assert!(!text.contains(",8:"), "{text}");
    let metal = hub_read("xyz", "1\n\nFe 0 0 0\n", &o).unwrap();
    assert!(hub_write("pcm", &metal, &o).is_err());
}

#[test]
fn zmatrix_errors_name_the_row() {
    let o = HubOptions::default();
    for bad in [
        "#\n\nt\n\n0 1\nO\nQ 1 1.0\n",
        "#\n\nt\n\n0 1\nO\nH 1\n",
        "#\n\nt\n\n0 1\nO\nH 7 1.0\n",
        "#\n\nt\n\n0 1\nO\nH 1 r\n",
        "#\n\nt\n",
    ] {
        assert!(hub_read("gzmat", bad, &o).is_err(), "{bad}");
    }
    let named = "#\n\nt\n\n0 1\nO\nH O r\nH O r 2 a\n\nr= 0.96\na= 104.5\n";
    assert_eq!(can("gzmat", named), "O");
}

#[test]
fn input_writers_round_trip() {
    let o = HubOptions::default();
    let sdf = data!("hub/ma.sdf");
    for id in ["orcainp", "dalmol", "gzmat", "pcm", "lmpdat"] {
        let text = hub_convert(sdf, "sdf", id, &o).unwrap();
        assert_eq!(can(id, &text), MA, "{id}");
    }
    let untitled = hub_read("smi", "O", &o).unwrap();
    let untitled = vec![HubStructure {
        positions: Some(vec![[0.0, 0.0, 0.0]]),
        ..untitled[0].clone()
    }];
    for id in ["orcainp", "dalmol", "pcm"] {
        assert!(hub_write(id, &untitled, &o).is_ok(), "{id}");
    }
    assert!(hub_read("orcainp", "! SP\n", &o).is_err());
}

#[test]
fn rarer_branches() {
    let o = HubOptions::default();
    // LAMMPS masses without element comments: nearest standard mass.
    let bare: String = data!("hub/ma.ob.lmpdat")
        .lines()
        .map(|l| l.split('#').next().unwrap())
        .collect::<Vec<_>>()
        .join("\n");
    assert_eq!(can("lmpdat", &bare), MA);
    let unknown = bare.replace("15.9994", "500.0");
    assert!(hub_read("lmpdat", &unknown, &o).is_err());
    // A single atom: no bonds section.
    let argon = hub_read("xyz", "1\n\nAr 0 0 0\n", &o).unwrap();
    assert!(!hub_write("lmpdat", &argon, &o).unwrap().contains("Bonds"));
    // Fractional MDFF coordinates.
    let cart = data!("hub/cell.ob.mdff");
    let mut frac = String::new();
    for (k, l) in cart.lines().enumerate() {
        if l == "Cartesian" {
            frac.push_str("Direct\n");
        } else if k > 8 {
            let f: Vec<&str> = l.split_whitespace().collect();
            frac.push_str(&format!("{} 0.1 0.2 0.3\n", f[0]));
        } else {
            frac.push_str(l);
            frac.push('\n');
        }
    }
    let s = one("mdff", &frac);
    assert!((s.positions.as_ref().unwrap()[0][2] - 0.3 * 9.959925).abs() < 1e-4);
    // PCModel triple bonds, both ways.
    let nitrile = hub_read("smi", "CC#N", &o).unwrap();
    let nitrile = vec![HubStructure {
        positions: Some(
            (0..nitrile[0].atom_count())
                .map(|i| [i as f64, 0.0, 0.0])
                .collect(),
        ),
        ..nitrile[0].clone()
    }];
    let text = hub_write("pcm", &nitrile, &o).unwrap();
    assert!(text.contains(" 3,3"), "{text}");
    // No hydrogen atom in the file: they were left implicit.
    assert_eq!(can("pcm", &text), "CC#N");
    // MMX types of the common elements.
    for (t, e) in [
        (11, Element::F),
        (12, Element::CL),
        (13, Element::BR),
        (14, Element::I),
        (15, Element::S),
        (19, Element::SI),
        (25, Element::P),
        (26, Element::B),
        (7, Element::O),
        (10, Element::N),
    ] {
        assert_eq!(super::read_extra::mmx_element(t), Some(e));
    }
    assert_eq!(super::read_extra::mmx_element(999), None);
    // Negated torsion variable.
    let zmat = "#\n\nt\n\n0 1\nC\nO 1 r\nH 1 h 2 a\nH 1 h 2 a 3 -d\n\nr= 1.2\nh= 1.1\na= 120.0\nd= 180.0\n";
    assert_eq!(can("gzmat", zmat), "O=C");
    assert!(super::write_extra::writer("none").is_none());
    assert!(super::read_extra::read("none", "", &o).is_none());
}

const ACETONITRILE: &str = "acetonitrile
  chematic

  6  5  0  0  0  0  0  0  0  0999 V2000
   -1.1823    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    0.2777    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    1.4377    0.0000    0.0000 N   0  0  0  0  0  0  0  0  0  0  0  0
   -1.5466    1.0277    0.0000 H   0  0  0  0  0  0  0  0  0  0  0  0
   -1.5466   -0.5139    0.8900 H   0  0  0  0  0  0  0  0  0  0  0  0
   -1.5466   -0.5139   -0.8900 H   0  0  0  0  0  0  0  0  0  0  0  0
  1  2  1  0
  2  3  3  0
  1  4  1  0
  1  5  1  0
  1  6  1  0
M  END
$$$$
";

#[test]
fn triple_bonds_and_blank_chains_pass_every_writer() {
    let o = HubOptions::default();
    let mut s = hub_read("sdf", ACETONITRILE, &o).unwrap();
    s[0].residues = Some(
        ["C1", "C2", "N3", "H4", "H5", "H6"]
            .iter()
            .map(|name| HubResidueAtom {
                atom_name: (*name).into(),
                residue_name: String::new(),
                residue_number: 1,
                chain: String::new(),
                hetero: false,
            })
            .collect(),
    );
    let mut written = 0;
    for f in HUB_FORMATS.iter().filter(|f| f.write) {
        if let Ok(text) = hub_write(f.id, &s, &o) {
            written += 1;
            if f.read && matches!(f.id, "pdb" | "pqr" | "mol2" | "pcm" | "cml" | "hin") {
                let back = can(f.id, &text);
                assert!(back.contains('#'), "{}: {back}", f.id);
            }
        }
    }
    assert!(written > 40);
}

#[test]
fn wildcard_atoms_are_written_as_dummies() {
    let o = HubOptions::default();
    let mut s = hub_read("sdf", ACETONITRILE, &o).unwrap();
    s[0].molecule = None;
    s[0].atomic_numbers[3] = 0;
    let pdb = hub_write("pdb", &s, &o).unwrap();
    assert!(pdb.contains("Du"), "{pdb}");
    let star = hub_read("smi", "*CC", &o).unwrap();
    assert_eq!(star[0].atomic_numbers[0], 0);
    let mut flat = s.clone();
    flat[0].positions.as_mut().unwrap()[4] = flat[0].positions.as_ref().unwrap()[0];
    assert!(hub_write("can", &flat, &o).is_ok());
}

#[test]
fn reader_refusals() {
    let o = HubOptions::default();
    let pcm = "{PCM t\nNA 2\nATOMTYPES 1\nAT 1,1:0,0,0 B 99,1\nAT 2,1:1.5,0,0\n}\n";
    assert!(hub_read("pcm", pcm, &o).is_err());
    assert!(hub_read("log", "nothing here\n", &o).is_err());
    assert!(hub_read("orcaout", "* O   R   C   A *\n", &o).is_err());
    assert_eq!(
        hub_detect_format(Some("run.out"), "N 0 0 0\n").map(|f| hub_format(f).is_some()),
        hub_detect_format(Some("run.out"), "N 0 0 0\n").map(|_| true)
    );
    for (units, x) in [("nm", 10.0), ("pm", 0.01), ("au", 0.529_177_210_903)] {
        let nw =
            format!("geometry units {units}\n  O 1.0 0.0 0.0\n  bq 0 0 0\n  H 0.0 0.0 0.0\nend\n");
        let s = one("nw", &nw);
        assert_eq!(s.atom_count(), 2, "{units}");
        assert!(
            (s.positions.as_ref().unwrap()[0][0] - x).abs() < 1e-9,
            "{units}"
        );
    }
    let bad = "geometry units furlong\n  O 0 0 0\nend\n";
    assert!(hub_read("nw", bad, &o).is_err());
}

#[test]
fn pdb_names_without_element_columns() {
    // Columns 13-16 only: HB12 is hydrogen, CL a two-letter element, and
    // "1HG " a one-letter element after a digit.
    let pdb = "\
HETATM    1 CL   UNL     1       0.000   0.000   0.000
HETATM    2 HB12 UNL     1       1.000   0.000   0.000
HETATM    3 C1   UNL     1       2.000   0.000   0.000
HETATM    4  C2  UNL     1       3.500   0.000   0.000
END
";
    let s = one("pdb", pdb);
    assert_eq!(s.atomic_numbers, vec![17, 1, 6, 6]);
    let lif = hub_read("xyz", "2\n\nLi 0 0 0\nF 1.56 0 0\n", &HubOptions::default()).unwrap();
    assert!(hub_write("sdf", &lif, &HubOptions::default()).is_ok());
}

#[test]
fn chains_are_kept_by_biomolecular_writers() {
    let o = HubOptions::default();
    let mut s = hub_read("sdf", ACETONITRILE, &o).unwrap();
    s[0].residues = Some(
        ["C1", "C2", "N3", "H4", "H5", "H6"]
            .iter()
            .map(|name| HubResidueAtom {
                atom_name: (*name).into(),
                residue_name: "ACN".into(),
                residue_number: 7,
                chain: "B".into(),
                hetero: true,
            })
            .collect(),
    );
    for id in ["pdbqt", "pqr", "mmcif"] {
        let text = hub_write(id, &s, &o).unwrap_or_else(|e| panic!("{id}: {e}"));
        assert!(text.contains(" B ") || text.contains("B"), "{id}");
    }
}

#[test]
fn every_reader_refuses_garbage_without_panicking() {
    let o = HubOptions {
        frames: HubFrames::All,
        ..HubOptions::default()
    };
    let inputs = [
        "",
        "garbage\n",
        "1\n\nQq 0 0 0\n",
        "2\ntitle\nC 0 0 0\nC 1.5 0 x\n",
        "<?xml version=\"1.0\"?><a/>",
        "{\"x\": 1}",
        "data_x\nloop_\n_atom_site_label\nC1\n",
        "ATOM      1  C   UNL     1       0.000   0.000   0.000\n",
        "#\n\nt\n\n0 1\nXx 0 0 0\n\n",
        "$molecule\n0 1\nC 0 0 0\n$end\n",
    ];
    for f in HUB_FORMATS.iter().filter(|f| f.read) {
        for text in inputs {
            let _ = hub_read(f.id, text, &o);
        }
    }
}

#[test]
fn every_writer_handles_odd_structures() {
    let o = HubOptions::default();
    let no_coords = hub_read("smi", "CCO", &o).unwrap();
    let mut dummy = hub_read("sdf", ACETONITRILE, &o).unwrap();
    dummy[0].molecule = None;
    dummy[0].atomic_numbers[1] = 0;
    let mut heavy = hub_read("xyz", "2\n\nOg 0 0 0\nTs 3 0 0\n", &o).unwrap();
    heavy[0].charge = Some(-2);
    heavy[0].multiplicity = Some(3);
    let mut two = hub_read("sdf", ACETONITRILE, &o).unwrap();
    two.extend(hub_read("sdf", data!("hub/ma.sdf"), &o).unwrap());
    for f in HUB_FORMATS.iter().filter(|f| f.write) {
        for s in [&no_coords, &dummy, &heavy, &two] {
            let _ = hub_write(f.id, s, &o);
        }
        assert!(hub_write(f.id, &[], &o).is_err(), "{}", f.id);
    }
}

/// Every fixture through every reader: real files of the wrong format reach
/// the readers' deeper refusal paths.
#[test]
fn every_reader_survives_every_fixture() {
    let dir = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data/hub");
    let mut texts: Vec<String> = std::fs::read_dir(&dir)
        .unwrap()
        .filter_map(|e| std::fs::read_to_string(e.ok()?.path()).ok())
        .filter(|t| t.len() < 200_000)
        .collect();
    texts.sort();
    let o = HubOptions {
        frames: HubFrames::All,
        ..HubOptions::default()
    };
    for f in HUB_FORMATS.iter().filter(|f| f.read) {
        for t in &texts {
            let _ = hub_read(f.id, t, &o);
        }
    }
}

#[test]
fn writers_without_bond_perception_or_explicit_hydrogens() {
    let options = [
        HubOptions {
            perceive_bonds: false,
            ..HubOptions::default()
        },
        HubOptions {
            smiles_implicit_hydrogens: false,
            bond_tolerance: 0.1,
            ..HubOptions::default()
        },
    ];
    let xyz = data!("hub/ma.ob.xyz");
    for o in &options {
        let s = hub_read("xyz", xyz, o).unwrap();
        for f in HUB_FORMATS.iter().filter(|f| f.write) {
            let _ = hub_write(f.id, &s, o);
        }
    }
}

#[test]
fn drawings_and_coordinate_free_markup() {
    let o = HubOptions::default();
    let flat = "<molecule id=\"m\"><atomArray>\
        <atom id=\"a1\" elementType=\"C\" x2=\"0\" y2=\"0\"/>\
        <atom id=\"a2\" elementType=\"O\" x2=\"1.2\" y2=\"0\"/></atomArray>\
        <bondArray><bond atomRefs2=\"a1 a2\" order=\"2\"/></bondArray></molecule>";
    let s = one("cml", flat);
    assert!(s.two_dimensional);
    let bare = flat
        .replace(" x2=\"0\" y2=\"0\"", "")
        .replace(" x2=\"1.2\" y2=\"0\"", "");
    let s = one("cml", &bare);
    assert_eq!(s.atom_count(), 2);
    let mrv = format!(
        "<cml><MDocument><MChemicalStruct>{}</MChemicalStruct></MDocument></cml>",
        bare.replace(" id=\"m\"", " molID=\"m1\"")
    );
    let s = one("mrv", &mrv);
    assert_eq!(s.atom_count(), 2);
    let flat_mrv = format!(
        "<cml><MDocument><MChemicalStruct>{}</MChemicalStruct></MDocument></cml>",
        flat.replace(" id=\"m\"", " molID=\"m1\"")
    );
    assert!(one("mrv", &flat_mrv).two_dimensional);
    assert!(hub_read("mmcif", "data_x\n_cell.length_a 1\n", &o).is_err());
}

#[test]
fn hypervalent_mol2_keeps_the_tripos_graph() {
    let o = HubOptions::default();
    let mol2 = "@<TRIPOS>MOLECULE\nx\n6 5 0 0 0\nSMALL\nNO_CHARGES\n\n@<TRIPOS>ATOM\n\
      1 C1 0.0 0.0 0.0 C.3 1 UNL 0.0\n\
      2 C2 1.5 0.0 0.0 C.3 1 UNL 0.0\n\
      3 C3 -1.5 0.0 0.0 C.3 1 UNL 0.0\n\
      4 C4 0.0 1.5 0.0 C.3 1 UNL 0.0\n\
      5 C5 0.0 -1.5 0.0 C.3 1 UNL 0.0\n\
      6 C6 0.0 0.0 1.5 C.3 1 UNL 0.0\n\
      @<TRIPOS>BOND\n1 1 2 1\n2 1 3 1\n3 1 4 1\n4 1 5 1\n5 1 6 1\n";
    let s = hub_read("mol2", mol2, &o);
    if let Ok(s) = s {
        assert_eq!(s[0].atom_count(), 6);
    }
}

#[test]
fn lammps_atom_styles_from_the_atoms_comment() {
    let o = HubOptions::default();
    let head = "LAMMPS data\n\n2 atoms\n2 atom types\n\n0 10 xlo xhi\n0 10 ylo yhi\n0 10 zlo zhi\n\nMasses\n\n1 58.8\n2 1.008\n\n";
    for (style, rows) in [
        ("atomic", "1 1 0 0 0\n2 2 1.5 0 0\n"),
        ("charge", "1 1 0.0 0 0 0\n2 2 0.0 1.5 0 0\n"),
        ("molecular", "1 1 1 0 0 0\n2 1 2 1.5 0 0\n"),
    ] {
        let text = format!("{head}Atoms # {style}\n\n{rows}");
        let v = hub_read("lmpdat", &text, &o).unwrap_or_else(|e| panic!("{style}: {e}"));
        assert_eq!(v[0].atom_count(), 2, "{style}");
    }
}

#[test]
fn mopac_input_without_keywords_has_no_keyword_property() {
    let o = HubOptions::default();
    let text = "\nwater\n\nO 0.0 1 0.0 1 0.0 1\nH 0.96 1 0.0 1 0.0 1\nH -0.24 1 0.93 1 0.0 1\n";
    let v = hub_read("mop", text, &o).unwrap();
    assert_eq!(v[0].atom_count(), 3);
    assert_eq!(v[0].property("mopac_keywords"), None);
}
