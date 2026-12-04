//! Amber PREP, Cerius2 MSI and ABINIT output.

use super::*;

macro_rules! data {
    ($name:literal) => {
        include_str!(concat!("../../tests/data/hub/", $name))
    };
}

const CBZ: &str = "[NH3+][C@H](COC(=O)c1ccc(cc1)Cl)C";

fn can(id: &str, text: &str) -> String {
    hub_convert(text, id, "can", &HubOptions::default())
        .unwrap_or_else(|e| panic!("{id}: {e}"))
        .split(['\t', '\n'])
        .next()
        .unwrap_or_default()
        .to_string()
}

#[test]
fn amber_prep_internal_and_cartesian() {
    let o = HubOptions::default();
    for text in [data!("cbz.prepi"), data!("cbz.prepc")] {
        assert_eq!(can("prep", text), CBZ);
        let s = &hub_read("prep", text, &o).unwrap()[0];
        assert_eq!(s.atom_count(), 27);
        assert_eq!(s.charge, Some(1));
        assert_eq!(s.title, "chlorobenzoate");
        let r = s.residues.as_ref().unwrap();
        assert_eq!(
            (r[0].atom_name.as_str(), r[0].residue_name.as_str()),
            ("CL1", "MOL")
        );
        assert!(
            s.partial_charges
                .as_ref()
                .unwrap()
                .iter()
                .any(|&q| q != 0.0)
        );
    }
    assert_eq!(hub_detect_format(Some("x.prepi"), ""), Some("prep"));
}

fn prep_text(rows: &[&str], kind: &str) -> String {
    let mut t =
        format!("    0    0    2\n\nt\nX.res\nX   {kind}  0\nCORRECT     OMIT DU   BEG\n  0.0\n");
    for r in rows {
        t.push_str(r);
        t.push('\n');
    }
    t.push_str("\nDONE\n");
    t
}

const DUMMIES: [&str; 3] = [
    "   1  DUMM  DU    M     0  -1  -2     0.000     0.000     0.000  0.0",
    "   2  DUMM  DU    M     1   0  -1     1.449     0.000     0.000  0.0",
    "   3  DUMM  DU    M     2   1   0     1.522   111.100     0.000  0.0",
];

#[test]
fn amber_prep_types_residues_and_refusals() {
    let o = HubOptions::default();
    // Amber (upper case) and GAFF (lower case) types; ions; two residues.
    let mut rows = DUMMIES.to_vec();
    rows.extend([
        "   4  CA    CT    M     3   2   1     1.540   111.208   180.000  0.0",
        "   5  CL    cl    M     4   3   2     1.770   109.500    60.000 -0.5",
        "   6  NA    Na+   M     4   3   2     2.500   109.500   180.000  0.5",
        "   7  B1    br    M     4   3   2     1.900   109.500   -60.000  0.0",
        "   8  X     ca    M     4   3   2     1.500    80.000   -90.000",
    ]);
    let one = prep_text(&rows, "INT");
    let two = format!("{one}{}STOP\n", &one[17..]);
    let all = HubOptions {
        frames: HubFrames::All,
        ..HubOptions::default()
    };
    let s = hub_read("prep", &two, &all).unwrap();
    assert_eq!(s.len(), 2);
    assert_eq!(s[0].atomic_numbers, [6, 17, 11, 35, 6]);
    assert_eq!(s[0].charge, Some(0));
    assert_eq!(hub_read("prep", &two, &o).unwrap().len(), 1);
    let fractional = rows.clone();
    let mut odd = fractional;
    odd[4] = "   5  CL    cl    M     4   3   2     1.770   109.500    60.000 -0.3";
    assert_eq!(
        hub_read("prep", &prep_text(&odd, "INT"), &o).unwrap()[0].charge,
        None
    );
    for (bad, why) in [
        (prep_text(&rows, "ZMAT"), "kind"),
        (
            prep_text(&[DUMMIES[0], DUMMIES[1], DUMMIES[2]], "INT"),
            "dummies only",
        ),
        (
            prep_text(
                &[&rows[..3], &["   4  Q  qq  M  3 2 1 1.5 109.5 180.0 0.0"]].concat(),
                "INT",
            ),
            "type",
        ),
        (
            prep_text(
                &[&rows[..3], &["   4  C  c3  M  9 2 1 1.5 109.5 180.0 0.0"]].concat(),
                "INT",
            ),
            "forward ref",
        ),
        (
            prep_text(
                &[&rows[..3], &["   x  C  c3  M  3 2 1 1.5 109.5 180.0 0.0"]].concat(),
                "INT",
            ),
            "index",
        ),
        (
            prep_text(
                &[&rows[..3], &["   4  C  c3  M  3 2 1 1.5 abc 180.0 0.0"]].concat(),
                "INT",
            ),
            "number",
        ),
        (
            prep_text(&[&rows[..3], &["   4  C  c3  M  3"]].concat(), "INT"),
            "short row",
        ),
        ("    0    0    2\n\nt\n".to_string(), "truncated"),
        ("    0    0    2\n\nt\n\n\n\n\n".to_string(), "no name"),
        ("    0    0    2\n\nSTOP\n".to_string(), "empty"),
    ] {
        assert!(hub_read("prep", &bad, &o).is_err(), "{why}");
    }
}

#[test]
fn cerius_msi_models() {
    let o = HubOptions::default();
    assert_eq!(can("msi", data!("cbz.msi")), CBZ);
    let s = &hub_read("msi", data!("cbz.msi"), &o).unwrap()[0];
    assert_eq!(s.atom_count(), 27);
    assert!(s.cell.is_none() && s.partial_charges.is_none());
    // Aromatic bonds (Type 8 or Order 1.5), triple (Type 4), cells, charges,
    // labels without ACL numbers, and records that are not atoms or bonds.
    let model = r#"# MSI CERIUS2 DataModel File Version 4 0
(1 Model
  (A I PeriodicType 100)
  (A D A3 (5 0 0))
  (A D B3 (0 6 0))
  (A D C3 (0 0 7))
  (A C SpaceGroup "1 1")
  (2 Atom
    (A C ACL "0 N")
    (A C Label "N")
    (A D XYZ (0 0 0))
    (A F Charge -0.4)
  )
  (3 Atom
    (A C ACL "6 C")
    (A D XYZ (1.16 0 0))
    (A I FormalCharge 0)
  )
  (4 Atom
    (A C ACL "8 O")
    (A D XYZ (3 0 0))
    (A I FormalCharge -1)
  )
  (5 Atom
    (A C ACL "6 C")
    (A D XYZ (2.4 0 0))
  )
  (6 Bond
    (A O Atom1 2)
    (A O Atom2 3)
    (A I Type 4)
  )
  (7 Bond
    (A O Atom1 3)
    (A O Atom2 5)
  )
  (8 Bond
    (A O Atom1 5)
    (A O Atom2 4)
    (A I Type 2)
  )
  (9 Subunit
  )
)
"#;
    let s = &hub_read("msi", model, &o).unwrap()[0];
    assert_eq!(s.atomic_numbers, [7, 6, 8, 6]);
    assert_eq!(s.cell.unwrap()[2], [0.0, 0.0, 7.0]);
    assert_eq!(s.partial_charges.as_ref().unwrap()[0], -0.4);
    let m = s.molecule.as_ref().unwrap();
    assert_eq!(m.atom(chematic_core::AtomIdx(2)).charge, -1);
    let ion = "# MSI CERIUS2 DataModel File Version 4 0\n(1 Model\n  (2 Atom\n    (A C ACL \"17 Cl\")\n    (A D XYZ (0 0 0))\n    (A I FormalCharge -1)\n  )\n)\n";
    assert_eq!(can("msi", ion), "[Cl-]");
    let stop = format!("{}\n\n\n\n\n", data!("cbz.prepi"));
    assert_eq!(hub_read("prep", &stop, &o).unwrap().len(), 1);
    let aromatic = model.replace("(A I Type 2)", "(A F Order 1.5)");
    assert!(hub_read("msi", &aromatic, &o).is_ok());
    let eight = model.replace("(A I Type 2)", "(A I Type 8)");
    assert!(hub_read("msi", &eight, &o).is_ok());
    for (bad, why) in [
        ("(1 Model\n)\n".to_string(), "header"),
        (
            "# MSI CERIUS2 DataModel File Version 4 0\n(1 Model\n)\n".to_string(),
            "no atoms",
        ),
        (model.replace("(A D XYZ (0 0 0))", ""), "no XYZ"),
        (
            model.replace("(A D XYZ (0 0 0))", "(A D XYZ (0 0))"),
            "short XYZ",
        ),
        (
            model.replace("(A O Atom2 3)", "(A O Atom2 9)"),
            "bond to a subunit",
        ),
        (
            model.replace("(A O Atom2 3)", "(A O Atom2 x)"),
            "bad bond atom",
        ),
        (
            model.replace("(A D C3 (0 0 7))", "(A D C3 (0 7))"),
            "short cell",
        ),
        (model.replace("(2 Atom", "(x Atom"), "bad record"),
        (
            model
                .replace("(A C ACL \"0 N\")", "(A C ACL \"0 Q\")")
                .replace("(A C Label \"N\")", ""),
            "no element",
        ),
    ] {
        assert!(hub_read("msi", &bad, &o).is_err(), "{why}");
    }
}

/// An ABINIT-style output echo of two datasets, in the layout ABINIT prints.
const ABINIT: &str = "\
 -outvars: echo values of preprocessed input variables --------
            acell      9.0000000000E+00  9.0000000000E+00  9.0000000000E+00 Bohr
            natom           2
 -outvars: echo values of variables after computation  --------
            acell      1.0200000000E+01  1.0200000000E+01  1.0200000000E+01 Bohr
P           mkmem           1
           jdtset        1    2
            natom1          2
            natom2          1
            rprim      0.0000000000E+00  5.0000000000E-01  5.0000000000E-01
                       5.0000000000E-01  0.0000000000E+00  5.0000000000E-01
                       5.0000000000E-01  5.0000000000E-01  0.0000000000E+00
           etotal1    -7.8000000000E+00
            typat1      1  2
            typat2      2
           xangst1     0.0000000000E+00  0.0000000000E+00  0.0000000000E+00
                       1.3494941502E+00  1.3494941502E+00  1.3494941502E+00
             xred2     2.5000000000E-01  2.5000000000E-01  2.5000000000E-01
            znucl       14.00000   6.00000

================================================================================
";

#[test]
fn abinit_datasets_cells_and_positions() {
    let o = HubOptions::default();
    let all = HubOptions {
        frames: HubFrames::All,
        ..HubOptions::default()
    };
    let s = hub_read("abinit", ABINIT, &all).unwrap();
    assert_eq!(s.len(), 2);
    assert_eq!(s[0].atomic_numbers, [14, 6]);
    assert_eq!(s[1].atomic_numbers, [6]);
    assert_eq!(s[0].energy_hartree, Some(-7.8));
    let a = 10.2 * 0.5 * 0.529_177_210_903;
    let cell = s[0].cell.unwrap();
    assert!((cell[0][1] - a).abs() < 1e-9 && cell[0][0] == 0.0);
    // xred of dataset 2: a quarter of each lattice vector.
    let p = s[1].positions.as_ref().unwrap()[0];
    assert!((p[0] - 0.5 * a).abs() < 1e-9, "{p:?}");
    assert_eq!(hub_read("abinit", ABINIT, &o).unwrap().len(), 1);
    // One dataset, xcart in Bohr, acell in Angstrom, repeated values.
    let single = "\
 -outvars: echo values of variables after computation  --------
            acell      3*5.0 Angstr
            natom           2
            typat      2*1
            xcart      0 0 0
                       1.0 0 0
            znucl        1.00000
====
";
    let s = &hub_read("abinit", single, &o).unwrap()[0];
    assert_eq!(s.cell.unwrap()[1], [0.0, 5.0, 0.0]);
    assert!((s.positions.as_ref().unwrap()[1][0] - 0.529_177_210_903).abs() < 1e-12);
    // Only the preprocessed echo (a run that stopped), with defaults.
    let early = " -outvars: echo values of preprocessed input variables --------\n            natom 1\n            znucl 1\n";
    let s = &hub_read("abinit", early, &o).unwrap()[0];
    assert_eq!(s.positions.as_ref().unwrap()[0], [0.0; 3]);
    let ndtset = single.replace("natom           2", "ndtset 2\n            natom 2");
    assert_eq!(hub_read("abinit", &ndtset, &all).unwrap().len(), 2);
    for (bad, why) in [
        ("no echo".to_string(), "outvars"),
        (single.replace("znucl        1.00000", ""), "znucl"),
        (single.replace("natom           2", ""), "natom"),
        (single.replace("typat      2*1", "typat 1"), "short typat"),
        (
            single.replace("typat      2*1", "typat 2*3"),
            "typat without znucl",
        ),
        (single.replace("3*5.0", "x*5.0"), "repeat count"),
        (single.replace("3*5.0", "3*y"), "repeat value"),
        (single.replace("3*5.0 Angstr", "5.0 5.0"), "short acell"),
    ] {
        assert!(hub_read("abinit", &bad, &o).is_err(), "{why}");
    }
}

#[test]
fn three_coordinate_nitrogen_is_not_a_stereocentre() {
    let chiral = |smiles: &str| {
        let mut m = chematic_smiles::parse(smiles).unwrap();
        super::read_more::clear_invertible_nitrogens(&mut m);
        m.atoms()
            .filter(|(_, a)| a.chirality != chematic_core::Chirality::None)
            .count()
    };
    // An amine nitrogen inverts; an aziridine nitrogen and a carbon do not.
    assert_eq!(chiral("C[N@@](CC)CCC"), 0);
    assert_eq!(chiral("C[N@@]1CC1C"), 1);
    assert_eq!(chiral("C[C@@H](N)O"), 1);
    // From coordinates (an RDKit embed of N-ethyl-N-methylpropylamine).
    let amine = "22\n\nC -0.641743 0.415855 -1.782193\nN -0.581589 0.381487 -0.368986\nC -1.458925 -0.488530 0.311267\nC -2.895737 -0.060953 0.396400\nC 0.665020 0.675365 0.237278\nC 1.639657 -0.489894 0.103002\nC 2.945767 -0.094192 0.776497\nH -0.360046 1.455754 -2.101669\nH 0.148791 -0.243430 -2.196473\nH -1.644577 0.218054 -2.207844\nH -1.117995 -0.682925 1.351962\nH -1.457436 -1.503436 -0.183148\nH -3.115057 0.591645 1.264578\nH -3.273506 0.393290 -0.538695\nH -3.516650 -0.984554 0.580114\nH 1.137934 1.492975 -0.379185\nH 0.624705 1.062483 1.273551\nH 1.278986 -1.372518 0.677713\nH 1.855403 -0.726585 -0.948880\nH 3.580177 -1.001642 0.806292\nH 3.421710 0.736407 0.189646\nH 2.765111 0.225346 1.838481\n";
    assert!(!can("xyz", amine).contains('@'));
}
