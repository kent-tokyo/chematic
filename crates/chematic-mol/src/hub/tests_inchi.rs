//! InChI and InChIKey in the hub.

use super::*;

const ALANINE: &str = "InChI=1S/C3H7NO2/c1-2(4)3(5)6/h2H,4H2,1H3,(H,5,6)/t2-/m0/s1";

/// L-alanine, RDKit 2026.09.3 ETKDG coordinates, hydrogens removed.
const L_ALANINE_3D: &str = "
     RDKit          3D

  6  5  0  0  0  0  0  0  0  0999 V2000
   -1.0370    1.2714   -0.5012 N   0  0  0  0  0  0  0  0  0  0  0  0
   -0.2872    0.2840    0.2235 C   0  0  1  0  0  0  0  0  0  0  0  0
   -0.6819   -1.1322   -0.0836 C   0  0  0  0  0  0  0  0  0  0  0  0
    1.1780    0.3752    0.0240 C   0  0  0  0  0  0  0  0  0  0  0  0
    1.6118    1.2913   -0.7458 O   0  0  0  0  0  0  0  0  0  0  0  0
    2.0659   -0.5119    0.6565 O   0  0  0  0  0  0  0  0  0  0  0  0
  1  2  1  0
  2  3  1  6
  2  4  1  0
  4  5  2  0
  4  6  1  0
M  END
";

fn all() -> HubOptions {
    HubOptions {
        frames: HubFrames::All,
        ..HubOptions::default()
    }
}

#[test]
fn inchi_lines_titles_and_companion_lines() {
    let text = format!(
        "{ALANINE}\tL-alanine\nAuxInfo=1/1/N:1,2,3,4,5,6\nInChIKey=QNAYBMKLOCPYGJ-REOHCLBHSA-N\n\n  InChI=1S/CH4/h1H4\nInChI=1S/ClH.Na/h1H;/q;+1/p-1\n"
    );
    let s = hub_read("inchi", &text, &all()).unwrap();
    assert_eq!(s.len(), 3);
    assert_eq!(s[0].title, "L-alanine");
    assert_eq!(s[1].title, "");
    // Hydrogen counts the valence rules give are not bracketed.
    let smi = hub_write("smi", &s, &all()).unwrap();
    assert!(smi.starts_with("C[C@H](N)C(=O)O\tL-alanine\n"), "{smi}");
    assert_eq!(smi.lines().nth(1), Some("C"));
    assert_eq!(smi.lines().nth(2), Some("[Cl-].[Na+]"));
    assert_eq!(hub_detect_format(None, &text), Some("inchi"));
    assert_eq!(hub_detect_format(Some("x.inchi"), ""), Some("inchi"));
    for (bad, why) in [
        ("", "empty"),
        ("AuxInfo=1/1/N:1\n", "only companion lines"),
        ("CCO\n", "not InChI"),
        ("InChI=1S/C3H7NO2/c1-2(4)3(5\n", "malformed"),
    ] {
        assert!(hub_read("inchi", bad, &all()).is_err(), "{why}");
    }
}

#[cfg(feature = "native-inchi")]
#[test]
fn inchi_and_inchikey_output() {
    let s = hub_read("smi", "N[C@@H](C)C(=O)O L-alanine\nCC\n", &all()).unwrap();
    assert_eq!(
        hub_write("inchi", &s, &all()).unwrap(),
        format!("{ALANINE}\tL-alanine\nInChI=1S/C2H6/c1-2/h1-2H3\n")
    );
    assert_eq!(
        hub_write("inchikey", &s[..1], &all()).unwrap(),
        "QNAYBMKLOCPYGJ-REOHCLBHSA-N\n"
    );
    // The InChI read back is the one written.
    let back = hub_convert(ALANINE, "inchi", "inchi", &all()).unwrap();
    assert_eq!(back.trim(), ALANINE);
    // 3D coordinates reach the library: E-but-2-ene from bare XYZ.
    let xyz = "12\n\nC 1.914632 -0.162951 0.113704\nC 0.461701 -0.045660 0.453121\n\
C -0.460718 -0.003563 -0.502956\nC -1.903677 0.114492 -0.108941\n\
H 2.175730 0.396226 -0.790133\nH 2.434715 0.374094 0.958407\n\
H 2.250140 -1.204109 0.119228\nH 0.191059 0.003454 1.503149\n\
H -0.223251 -0.050407 -1.562010\nH -2.033030 0.478672 0.925169\n\
H -2.345864 0.904560 -0.779459\nH -2.461437 -0.804807 -0.329277\n";
    assert_eq!(
        hub_convert(xyz, "xyz", "inchi", &all()).unwrap().trim(),
        "InChI=1S/C4H8/c1-3-4-2/h3-4H,1-2H3/b4-3+"
    );
    // Errors name the structure when there are several.
    let bad = hub_read("smi", "CC\nc1cccc1\n", &all()).unwrap();
    let e = hub_write("inchikey", &bad, &all()).unwrap_err().to_string();
    assert!(e.contains("structure 2"), "{e}");
    assert!(hub_write("inchi", &bad[1..], &all()).is_err());
}

#[cfg(not(feature = "native-inchi"))]
#[test]
fn inchi_output_needs_the_native_library() {
    let s = hub_read("smi", "CC\n", &all()).unwrap();
    let e = hub_write("inchi", &s, &all()).unwrap_err().to_string();
    assert!(e.contains("native-inchi"), "{e}");
}

/// A stereocentre of a 3D molfile without hydrogens: the hydrogen the InChI
/// library is given must not sit at the origin and decide the parity.
#[cfg(feature = "native-inchi")]
#[test]
fn inchi_of_a_3d_molfile_without_hydrogens() {
    let molfile = L_ALANINE_3D;
    for from in ["mol", "sdf"] {
        let text = if from == "sdf" {
            format!("{molfile}$$$$\n")
        } else {
            molfile.to_string()
        };
        assert_eq!(
            hub_convert(&text, from, "inchi", &all()).unwrap().trim(),
            ALANINE,
            "{from}"
        );
        assert_eq!(
            hub_convert(&text, from, "inchikey", &all()).unwrap().trim(),
            "QNAYBMKLOCPYGJ-REOHCLBHSA-N",
            "{from}"
        );
    }
}

/// The lone pair of a three-coordinate phosphorus is not a hydrogen.
#[cfg(feature = "native-inchi")]
#[test]
fn inchi_does_not_count_a_lone_pair_as_a_hydrogen() {
    // 1,2-Dimethylphosphirane, RDKit 2026.09.3 ETKDG coordinates.
    let molfile = "
     RDKit          3D

 14 14  0  0  0  0  0  0  0  0999 V2000
   -2.1033    0.2720   -0.2722 C   0  0  0  0  0  0  0  0  0  0  0  0
   -0.6885    0.0446    0.1860 C   0  0  0  0  0  0  0  0  0  0  0  0
   -0.1225   -1.2913   -0.2763 C   0  0  0  0  0  0  0  0  0  0  0  0
    0.7228    0.1768   -0.9980 P   0  0  0  0  0  0  0  0  0  0  0  0
    2.3834    0.7068   -0.3647 C   0  0  0  0  0  0  0  0  0  0  0  0
   -2.2836   -0.0188   -1.3251 H   0  0  0  0  0  0  0  0  0  0  0  0
   -2.3541    1.3480   -0.0923 H   0  0  0  0  0  0  0  0  0  0  0  0
   -2.7858   -0.2929    0.4125 H   0  0  0  0  0  0  0  0  0  0  0  0
   -0.5385    0.2813    1.2555 H   0  0  0  0  0  0  0  0  0  0  0  0
    0.3391   -1.8616    0.5403 H   0  0  0  0  0  0  0  0  0  0  0  0
   -0.7634   -1.8369   -0.9943 H   0  0  0  0  0  0  0  0  0  0  0  0
    2.6574    0.1489    0.5630 H   0  0  0  0  0  0  0  0  0  0  0  0
    3.1862    0.5310   -1.0993 H   0  0  0  0  0  0  0  0  0  0  0  0
    2.3510    1.7922   -0.1101 H   0  0  0  0  0  0  0  0  0  0  0  0
  1  2  1  0
  2  3  1  0
  3  4  1  0
  4  5  1  0
  4  2  1  0
  1  6  1  0
  1  7  1  0
  1  8  1  0
  2  9  1  0
  3 10  1  0
  3 11  1  0
  5 12  1  0
  5 13  1  0
  5 14  1  0
M  END
";
    let cml = hub_convert(molfile, "mol", "cml", &all()).unwrap();
    assert_eq!(
        hub_convert(&cml, "cml", "inchi", &all()).unwrap().trim(),
        "InChI=1S/C4H9P/c1-4-3-5(4)2/h4H,3H2,1-2H3/t4-,5-/m0/s1"
    );
}

/// KET and CJSON files with 3D coordinates keep the stereo they show.
#[test]
fn ket_and_cjson_read_stereo_from_3d_coordinates() {
    for to in ["ket", "cjson"] {
        let text = hub_convert(L_ALANINE_3D, "mol", to, &all()).unwrap();
        assert_eq!(
            hub_convert(&text, to, "smi", &all()).unwrap().trim(),
            "N[C@@H](C)C(=O)O",
            "{to}"
        );
    }
}

/// A 3D KET file is read as the 3D molfile it came from: pseudoasymmetric
/// centres are kept, and a double bond drawn "either" gets no E/Z.
#[test]
fn ket_with_3d_coordinates_reads_like_the_molfile() {
    let cis_dimethylcyclobutane = "
     RDKit          3D

  6  6  0  0  0  0  0  0  0  0999 V2000
    2.3338   -0.1807   -0.0771 C   0  0  0  0  0  0  0  0  0  0  0  0
    0.9873   -0.1710   -0.7164 C   0  0  1  0  0  0  0  0  0  0  0  0
   -0.0882   -1.0013   -0.0181 C   0  0  0  0  0  0  0  0  0  0  0  0
   -1.0443    0.0173   -0.6306 C   0  0  1  0  0  0  0  0  0  0  0  0
   -2.3134    0.2551    0.1113 C   0  0  0  0  0  0  0  0  0  0  0  0
    0.0861    1.0111   -0.3757 C   0  0  0  0  0  0  0  0  0  0  0  0
  2  1  1  1
  2  3  1  0
  3  4  1  0
  4  5  1  1
  4  6  1  0
  6  2  1  0
M  END
";
    let either_pentenol = "
     RDKit          3D

  5  4  0  0  0  0  0  0  0  0999 V2000
   -2.0160    0.0666    0.0423 C   0  0  0  0  0  0  0  0  0  0  0  0
   -0.7339   -0.0089   -0.7134 C   0  0  0  0  0  0  0  0  0  0  0  0
    0.3665   -0.2367   -0.0007 C   0  0  0  0  0  0  0  0  0  0  0  0
    1.7246   -0.3405   -0.6015 C   0  0  0  0  0  0  0  0  0  0  0  0
    2.4934    0.6637   -0.0197 O   0  0  0  0  0  0  0  0  0  0  0  0
  1  2  1  0
  2  3  2  3
  3  4  1  0
  4  5  1  0
M  END
";
    for (molfile, smiles) in [
        (cis_dimethylcyclobutane, "C[C@H]1C[C@@H](C)C1"),
        (either_pentenol, "CC=CCO"),
    ] {
        let ket = hub_convert(molfile, "mol", "ket", &all()).unwrap();
        assert_eq!(
            hub_convert(&ket, "ket", "smi", &all()).unwrap().trim(),
            smiles
        );
    }
}
