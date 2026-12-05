//! VASP POSCAR / CONTCAR. The structures are our own.

use super::*;

const NACL: &str = "\
NaCl rock salt
1.0
  5.64 0.0 0.0
  0.0 5.64 0.0
  0.0 0.0 5.64
Na_pv Cl/7a1b
1 1
Selective dynamics
Direct
  0.0 0.0 0.0 T T T
  0.5 0.5 0.5 F F F

  0.0 0.0 0.0
  0.0 0.0 0.0
";

fn one(text: &str) -> HubStructure {
    hub_read("vasp", text, &HubOptions::default())
        .unwrap()
        .remove(0)
}

fn pos(s: &HubStructure) -> &[[f64; 3]] {
    s.positions.as_deref().unwrap()
}

#[test]
fn vasp5_species_selective_dynamics_and_velocities() {
    let s = one(NACL);
    assert_eq!(s.atomic_numbers, [11, 17]);
    assert_eq!(s.title, "NaCl rock salt");
    assert_eq!(pos(&s)[1], [2.82, 2.82, 2.82]);
    assert_eq!(s.cell.unwrap()[2], [0.0, 0.0, 5.64]);
    assert_eq!(hub_detect_format(Some("run/CONTCAR"), ""), Some("vasp"));
    assert_eq!(hub_detect_format(Some("POSCAR_Si"), ""), Some("vasp"));
    assert_eq!(hub_detect_format(Some("x.poscar"), ""), Some("vasp"));
}

#[test]
fn vasp_scale_factors_and_cartesian_rows() {
    // A negative scale is the cell volume: 2^3 = 8 for a unit cube.
    let volume = NACL.replacen("1.0\n", "-8.0\n", 1).replace("5.64", "1.0");
    assert!((pos(&one(&volume))[1][0] - 1.0).abs() < 1e-12);
    // Three numbers scale each axis, Cartesian rows included.
    let three = NACL
        .replacen("1.0\n", "1.0 2.0 3.0\n", 1)
        .replace("Direct", "Cartesian")
        .replace("0.5 0.5 0.5", "1.0 1.0 1.0");
    let s = one(&three);
    assert_eq!(pos(&s)[1], [1.0, 2.0, 3.0]);
    assert_eq!(s.cell.unwrap()[1], [0.0, 11.28, 0.0]);
}

#[test]
fn vasp4_species_from_the_comment_or_the_rows() {
    let vasp4 = NACL
        .replace("Na_pv Cl/7a1b\n", "")
        .replace("Selective dynamics\n", "");
    // A formula-like comment names the groups.
    assert_eq!(one(&vasp4).atomic_numbers, [11, 17]);
    let unnamed = vasp4.replacen("NaCl rock salt", "salt", 1);
    assert!(hub_read("vasp", &unnamed, &HubOptions::default()).is_err());
    let words = vasp4.replacen("NaCl rock salt", "Na Cl", 1);
    assert_eq!(one(&words).atomic_numbers, [11, 17]);
    let formula = vasp4.replacen("NaCl rock salt", "Na1Cl1", 1);
    assert_eq!(one(&formula).atomic_numbers, [11, 17]);
    let rows = unnamed
        .replace("0.0 0.0 0.0 T T T", "0.0 0.0 0.0 Na")
        .replace("0.5 0.5 0.5 F F F", "0.5 0.5 0.5 Cl");
    assert_eq!(one(&rows).atomic_numbers, [11, 17]);
}

#[test]
fn vasp_wrapped_species_lines() {
    let wrapped = NACL.replace("Na_pv Cl/7a1b\n1 1\n", "Na\nCl\n1\n1\n");
    assert_eq!(one(&wrapped).atomic_numbers, [11, 17]);
}

#[test]
fn vasp_refuses_broken_files() {
    for (bad, why) in [
        ("NaCl\n1.0\n".to_string(), "ends early"),
        (NACL.replacen("1.0\n", "x\n", 1), "scale"),
        (
            NACL.replacen("1.0\n", "-8.0\n", 1).replace("5.64", "0.0"),
            "degenerate",
        ),
        (
            NACL.replacen("  5.64 0.0 0.0", "  5.64 0.0", 1),
            "short lattice",
        ),
        (
            NACL.replacen("  5.64 0.0 0.0", "  5.64 x 0.0", 1),
            "lattice number",
        ),
        (NACL.replace("Na_pv", "Qq"), "species"),
        (NACL.replace("1 1\n", "1\nSelective\n"), "fewer counts"),
        (NACL.replace("1 1\n", "0 0\n"), "no atoms"),
        (NACL.replace("Na_pv Cl/7a1b", "Na Cl O"), "counts mismatch"),
        (NACL.replace("0.5 0.5 0.5 F F F", "0.5 0.5"), "short row"),
    ] {
        assert!(
            hub_read("vasp", &bad, &HubOptions::default()).is_err(),
            "{why}"
        );
    }
}

#[test]
fn vasp_written_grouped_by_element() {
    let o = HubOptions::default();
    let mut s = hub_read("xyz", "3\nmixed\nNa 0 0 0\nCl 1 1 1\nNa 2 2 2\n", &o).unwrap();
    assert!(hub_write("vasp", &s, &o).is_err(), "no cell");
    s[0].cell = Some([[4.0, 0.0, 0.0], [0.0, 4.0, 0.0], [0.0, 0.0, 4.0]]);
    let text = hub_write("vasp", &s, &o).unwrap();
    assert!(text.starts_with("mixed\n"), "{text}");
    let back = one(&text);
    assert_eq!(back.atomic_numbers, [11, 11, 17]);
    assert_eq!(pos(&back)[1], [2.0, 2.0, 2.0]);
    assert_eq!(back.cell, s[0].cell);
    s[0].title.clear();
    assert!(hub_write("vasp", &s, &o).unwrap().starts_with("chematic\n"));
}
