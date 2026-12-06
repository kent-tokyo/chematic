//! Open Babel descriptor and text writers: mna, mpd, fix, txt, nul, box,
//! report.

use super::*;

fn read(id: &str, text: &str) -> Vec<HubStructure> {
    hub_read(id, text, &HubOptions::default()).expect(id)
}

fn write(id: &str, all: &[HubStructure]) -> String {
    hub_write(id, all, &HubOptions::default()).expect(id)
}

const WATER_XYZ: &str = "3\nwater\nO 0.0 0.0 0.0\nH 0.96 0.0 0.0\nH -0.24 0.93 0.0\n";

#[test]
fn mna_lists_level_two_neighbourhoods() {
    let out = write("mna", &read("smi", "CC(=O)O acid\n[Na+].[Cl-] salt\n"));
    let lines: Vec<&str> = out.lines().collect();
    assert_eq!(lines[0], "# Title = acid");
    assert_eq!(lines[1], "-C(-H(-C)-H(-C)-H(-C)-C(-C-O-O))");
    assert_eq!(lines[2], "-C(-C(-H-H-H-C)-O(-C)-O(-H-C))");
    assert!(
        out.contains("$$$$\n# Title = salt\n-Na()\n-Cl()\n"),
        "{out}"
    );
    // Ring atoms carry no dash and come first; a ring-closure partner
    // follows the atom it hangs from, as written.
    let ring = write("mna", &read("smi", "Cc1ccccc1Cl\n"));
    assert!(ring.contains("\nC(C(CC-Cl)C(CC-H)-C(C-H-H-H))\n"), "{ring}");
    // With coordinates, neighbours keep bond order.
    let xyz = write("mna", &read("xyz", WATER_XYZ));
    assert!(xyz.contains("-O(-H(-O)-H(-O))"), "{xyz}");
}

#[test]
fn mpd_counts_types_one_and_two_bonds_away() {
    let out = write("mpd", &read("smi", "CC(=O)O acid\nC1CC1 cp\n"));
    let lines: Vec<&str> = out.lines().collect();
    assert_eq!(
        lines[0],
        "acid\t1;1-1-2;2-2-32;\t2;1-1-1;1-2-32;\t32;1-1-2;2-1-1;2-1-32;\t32;1-1-2;2-1-1;2-1-32;\t"
    );
    // Each two-bond path counts, so in a three-ring the other neighbour
    // is also two bonds away.
    assert_eq!(
        lines[1],
        "cp\t1;1-2-1;2-2-1;\t1;1-2-1;2-2-1;\t1;1-2-1;2-2-1;\t"
    );
    // Explicit hydrogens are left out.
    assert_eq!(write("mpd", &read("xyz", WATER_XYZ)), "water\t8;\t\n");
}

#[test]
fn mpd_numbers_follow_open_babel() {
    use super::ob_types::mpd_number;
    let table = [
        ("C3", 1),
        ("Cac", 2),
        ("Car", 3),
        ("C1", 4),
        ("N3", 5),
        ("N2", 6),
        ("N1", 7),
        ("O3", 8),
        ("O2", 9),
        ("Sac", 10),
        ("Nar", 11),
        ("Pac", 12),
        ("HO", 13),
        ("Br", 14),
        ("Cl", 15),
        ("F", 16),
        ("I", 17),
        ("S2", 18),
        ("Ng+", 19),
        ("Na", 21),
        ("K", 22),
        ("Ca", 23),
        ("Li", 24),
        ("Al", 25),
        ("Xx", 26),
        ("Si", 27),
        ("Nam", 28),
        ("Sox", 29),
        ("So2", 30),
        ("Nox", 31),
        ("O.co2", 32),
        ("C+", 33),
    ];
    for (t, n) in table {
        assert_eq!(mpd_number(t), n, "{t}");
    }
}

#[test]
fn fix_txt_and_nul() {
    let all = read("smi", "OCC=O glycolaldehyde\nc1ccccc1\n");
    assert_eq!(write("fix", &all), "OCC=O\nc1ccccc1\n");
    assert_eq!(write("txt", &all), "glycolaldehyde\n\n");
    assert_eq!(write("nul", &all), "");
}

#[test]
fn box_pads_the_first_structure_by_one_angstrom() {
    let mut all = read("xyz", WATER_XYZ);
    all.extend(read("xyz", WATER_XYZ));
    let out = write("box", &all);
    assert_eq!(out.matches("HEADER").count(), 1);
    let lines: Vec<&str> = out.lines().collect();
    assert_eq!(
        lines[1],
        "REMARK    CENTER (X Y Z)           0.360      0.465      0.000"
    );
    assert_eq!(
        lines[2],
        "REMARK    DIMENSIONS (X Y Z)       3.200      2.930      2.000"
    );
    assert_eq!(
        lines[3],
        "ATOM      1  DUA BOX     1      -1.240  -1.000  -1.000"
    );
    assert_eq!(lines[11], "CONECT    1    2    4    5");
    assert_eq!(lines.len(), 19);
    // Without coordinates the structure is laid out first.
    assert!(write("box", &read("smi", "CCO\n")).starts_with("HEADER    CORNERS OF BOX\n"));
    let empty = HubStructure {
        positions: Some(Vec::new()),
        ..HubStructure::default()
    };
    let out = write("box", &[empty]);
    assert!(
        out.contains("DIMENSIONS (X Y Z)       2.000      2.000      2.000"),
        "{out}"
    );
    let none = super::reports::write("box", &[], &HubOptions::default());
    assert_eq!(none, Some(Ok(String::new())));
}

#[test]
fn report_lists_distances_charges_angles_and_torsions() {
    let out = write("report", &read("xyz", WATER_XYZ));
    assert!(
        out.starts_with("FILENAME: water\nFORMULA: H2O\nMASS: 18.015"),
        "{out}"
    );
    assert!(out.contains("EXACT MASS: 18.0105647\nINTERATOMIC DISTANCES\n\n"));
    assert!(
        out.contains("           O   1      H   2      H   3\n"),
        "{out}"
    );
    assert!(out.contains("   H   2    0.9600     0.0000 \n"));
    assert!(out.contains("\n\n\nATOMIC CHARGES\n   O   1"));
    assert!(
        out.contains("BOND ANGLES\n   2    1    3   HO   O3   HO    104.470\n"),
        "{out}"
    );
    assert!(out.ends_with("TORSION ANGLES\n\n\n"));
    // Seven or more atoms take two blocks; a charged structure has its
    // total charge; a stated multiplicity becomes the spin.
    let mut ion = read("smi", "C[N+](C)(C)CCO choline\n");
    ion[0].multiplicity = Some(2);
    let out = write("report", &ion);
    assert!(out.contains("FORMULA: C5H14NO+\n"), "{out}");
    assert!(out.contains("TOTAL CHARGE: 1\nTOTAL SPIN: 2\n"), "{out}");
    assert!(out.contains("\n              O   7\n              -----------\n"));
    let torsions = out.split("TORSION ANGLES\n").nth(1).unwrap_or_default();
    assert!(
        torsions.lines().filter(|l| !l.is_empty()).count() >= 4,
        "{torsions}"
    );
}

#[test]
fn metal_networks_skip_aromaticity() {
    // Eight sodium atoms all bonded to each other: 28 bonds, 21 rings.
    let mut label = 0;
    let mut digits = vec![String::new(); 8];
    for i in 0..8 {
        for j in i + 1..8 {
            label += 1;
            digits[i].push_str(&format!("%{}", label + 10));
            digits[j].push_str(&format!("%{}", label + 10));
        }
    }
    let smiles: Vec<String> = digits.iter().map(|d| format!("[Na]{d}")).collect();
    let all = read("smi", &format!("{}\n", smiles.join(".")));
    assert!(
        write("mpd", &all).starts_with("\t21;1-7-21;2-42-21;"),
        "{}",
        write("mpd", &all)
    );
    assert!(write("fix", &all).contains("[Na]"));
}
