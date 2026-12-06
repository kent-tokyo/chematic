//! CAChe, XED, Fenske-Hall, MSMS and Culgi formats.

use super::*;

fn read(id: &str, text: &str) -> Vec<HubStructure> {
    hub_read(id, text, &HubOptions::default()).expect(id)
}

fn write(id: &str, all: &[HubStructure]) -> String {
    hub_write(id, all, &HubOptions::default()).expect(id)
}

/// An atom-order-independent identity: standard InChI where the build
/// has it, else formula (with charge) and the charged and aromatic atoms.
#[cfg(feature = "native-inchi")]
fn identity(s: &HubStructure) -> String {
    let mut s = s.clone();
    s.title.clear();
    write("inchi", std::slice::from_ref(&s)).trim().to_string()
}

#[cfg(not(feature = "native-inchi"))]
fn identity(s: &HubStructure) -> String {
    let m = s.molecule.as_ref().expect("graph");
    let mut atoms: Vec<String> = m
        .atoms()
        .map(|(_, a)| format!("{}{}{}", a.element.symbol(), a.charge, a.aromatic))
        .collect();
    atoms.sort();
    format!("{} {atoms:?}", chematic_chem::calc_mol_formula(m))
}

fn same(s: &HubStructure, smiles: &str) {
    assert_eq!(identity(s), identity(&read("smi", smiles)[0]), "{smiles}");
}

const WATER_XYZ: &str = "3\nwater\nO 0.0 0.0 0.0\nH 0.96 0.0 0.0\nH -0.24 0.93 0.0\n";

#[test]
fn g6_matches_c_percent_g() {
    use super::legacy_out::g6;
    assert_eq!(g6(0.0), "0");
    assert_eq!(g6(f64::NAN), "NaN");
    assert_eq!(g6(1.7), "1.7");
    assert_eq!(g6(-0.0389583123), "-0.0389583");
    assert_eq!(g6(123456.0), "123456");
    assert_eq!(g6(1234567.0), "1.23457e+06");
    assert_eq!(g6(0.00001234), "1.234e-05");
}

#[test]
fn cac_lists_atoms_bonds_and_connectors() {
    let out = write("cac", &read("smi", "C#CC=C[NH3+] x\n[Re]$[Re] y\n"));
    assert_eq!(out.matches("molstruct88_Apr_30_1993").count(), 2);
    assert!(out.contains("\nID xyz_coordinates             anum sym\tchrg rflag\n"));
    assert!(out.contains("  7  N  1 0x7052\n"), "{out}");
    assert!(out.contains("  1 0x7005 triple\n  2 0x7005 single\n  3 0x7005 double\n"));
    assert!(out.contains("  1 0x7005 quadruple\n"));
    assert!(out.contains("  1 0xa1 atom bond 1 1\n  2 0xa1 atom bond 2 1\n"));
    assert!(out.ends_with("property_flags:\n"));
    assert_eq!(hub_format("cache").map(|f| f.id), Some("cac"));
}

#[test]
fn xed_types_bonds_and_charges() {
    let mut all = read("smi", "CC(=O)OCCCc1ccccc1 x\n");
    let n = all[0].atom_count();
    all[0].partial_charges = Some(vec![0.25; n]);
    let out = write("xed", &all);
    let lines: Vec<&str> = out.lines().collect();
    assert_eq!(lines[0], "     0.000        13        13");
    assert_eq!(lines[1], "File conversion by Open Babel");
    // 26 bond ends: ten to a line.
    assert_eq!(lines[2].split_whitespace().count(), 10);
    assert_eq!(lines[4].split_whitespace().count(), 6);
    assert!(lines[5].starts_with("     6"));
    assert!(lines[5].ends_with("     1      0.2500"), "{}", lines[5]);
    assert!(lines[6].ends_with("     2      0.2500"));
    assert!(lines[7].ends_with("    11      0.2500"));
    assert!(lines[12].ends_with("     3      0.2500"));
    assert_eq!(
        lines.last(),
        Some(&"    1         0.0000    0         0.0000")
    );
    for (t, n) in [
        ("C+", 2),
        ("C1", 4),
        ("N3+", 5),
        ("Nox", 6),
        ("Nam", 8),
        ("Npl", 9),
        ("O3", 10),
        ("Sox", 12),
        ("S2", 13),
        ("Pac", 14),
        ("HO", 15),
        ("F", 16),
        ("Cl", 17),
        ("Br", 18),
        ("I", 19),
        ("Fe", 20),
        ("N1", 23),
        ("O.co2", 26),
        ("Xe", 0),
    ] {
        assert_eq!(super::legacy_out::xed_type(t), n, "{t}");
    }
}

#[test]
fn fh_writes_a_zmatrix_with_positive_torsions() {
    let sdf = "\n  test\n\n  4  3  0  0  0  0  0  0  0  0999 V2000
    0.0000    0.0000    0.0000 C   0  0
    1.5000    0.0000    0.0000 C   0  0
    2.0000    1.4000    0.0000 C   0  0
    3.5000    1.4000   -0.5000 Cl  0  0
  1  2  1  0
  2  3  1  0
  3  4  1  0
M  END
$$$$
";
    let out = write("fh", &read("sdf", sdf));
    let lines: Vec<&str> = out.lines().collect();
    assert_eq!(lines[0], "");
    assert_eq!(lines[1], "4");
    assert_eq!(lines[2], "C   1");
    assert_eq!(lines[3], "C   1 1.500");
    assert!(lines[4].starts_with("C   2 1.487  1 "), "{out}");
    assert!(lines[5].starts_with("Cl  3 1.581  2 "), "{out}");
    let torsion: f64 = lines[5][25..].trim().parse().expect("torsion");
    assert!((0.0..360.0).contains(&torsion), "{torsion}");
}

#[test]
fn msms_writes_coordinates_and_radii() {
    let out = write("msms", &read("xyz", WATER_XYZ));
    assert_eq!(out, "0\t0\t0\t1.52\n0.96\t0\t0\t1.1\n-0.24\t0.93\t0\t1.1\n");
}

#[test]
fn cof_round_trips_charges_and_aromatic_bonds() {
    let all = read("smi", "C[n+]1ccccc1 mp\nCC#N an\nC=CC(=O)[O-].[Na+] salt\n");
    let out = write("cof", &all);
    assert_eq!(out.matches("@CulgiVersion: 10.0.0").count(), 3);
    assert!(out.contains("molecule\tmp\t0\natom\t0\tC1\tC\tX\t"));
    assert!(out.contains("\tN1\tN\tX\t"));
    assert!(out.contains("bond\t1\t2\t1.5\n"));
    assert!(out.contains("bond\t1\t2\t3.0\n"));
    assert!(out.contains("bond\t0\t1\t2.0\n"));
    assert!(
        out.contains("formalqkeys\n\tatom_index\n\tformal_charge\nend_formalqkeys\n\nmolecule\tmp")
    );
    assert!(out.contains("formalq\t1\t1\nend_molecule"));
    let back = read("cof", &out);
    assert_eq!(back.len(), 3);
    same(&back[0], "C[n+]1ccccc1");
    same(&back[1], "CC#N");
    same(&back[2], "C=CC(=O)[O-].[Na+]");
    assert_eq!(back[0].title, "mp");
    assert!(back[0].partial_charges.is_some());
    // Written again: its own coordinates and partial charges are kept.
    assert_eq!(write("cof", &back), out);
}

#[test]
fn cof_without_formal_charges_infers_them() {
    let strip = |t: String| -> String {
        t.lines()
            .filter(|l| !l.starts_with("formalq"))
            .map(|l| format!("{l}\n"))
            .collect()
    };
    // Pyridinium from what the ring needs; an N-methylpyrrole stays neutral.
    let out = strip(write("cof", &read("smi", "Cn1cccc1.C[n+]1ccccc1 x\n")));
    same(&read("cof", &out)[0], "Cn1cccc1.C[n+]1ccccc1");
    // An ammonium from its valence.
    let out = strip(write("cof", &read("smi", "C[N+](C)(C)C x\n")));
    same(&read("cof", &out)[0], "C[N+](C)(C)C");
    // A ring that cannot be kekulized either way is left as it is.
    let out = strip(write("cof", &read("smi", "c1cccc1 x\n")));
    assert_eq!(read("cof", &out)[0].atom_count(), 5);
}

#[test]
fn cof_errors_name_the_problem() {
    let err = |t: &str| match hub_read("cof", t, &HubOptions::default()) {
        Err(e) => e.to_string(),
        Ok(_) => panic!("{t}"),
    };
    assert!(err("molecule\tx\t0\n").contains("no molecule block"));
    assert!(err("end_molecule\n").contains("end_molecule without molecule"));
    assert!(
        err("molecule\tx\t0\natom\t0\tQ1\tQq\tX\t0\t0\t0\t0\t0\nend_molecule\n")
            .contains("unknown element")
    );
    assert!(err("molecule\tx\t0\natom\t0\n\nend_molecule\n").contains("short atom line"));
    assert!(
        err("molecule\tx\t0\natom\t0\tC1\tC\tX\tq\t0\t0\t0\t0\nend_molecule\n")
            .contains("bad field 6")
    );
    let one = "molecule\tx\t0\natom\t0\tC1\tC\tX\t0\t0\t0\t0\t0\n";
    assert!(err(&format!("{one}bond\t0\t5\t1.0\nend_molecule\n")).contains("out of range"));
    assert!(err(&format!("{one}formalq\t3\t1\nend_molecule\n")).contains("missing atom 3"));
}

#[test]
fn cof_metal_network_and_other_records() {
    // Eight sodium atoms all bonded to each other: no aromaticity pass.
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
    let out = write("cof", &read("smi", &format!("{}\n", smiles.join("."))));
    assert_eq!(out.matches("\nbond\t").count(), 28);
    // Records other than atoms, bonds and charges are skipped.
    let text = "molecule\tx\t0\nangle\t0\t1\t2\natom\t0\tC1\tC\tX\t0\t0\t0\t0\t0\nend_molecule\n";
    assert_eq!(read("cof", text)[0].atom_count(), 1);
}

const CFOUR: &str = "\
     * CFOUR Coupled-Cluster techniques for Computational Chemistry *
  ----------------------------------------------------------------
                    Coordinates used in calculation (QCOMP)
  ----------------------------------------------------------------
  Z-matrix   Atomic            Coordinates (in bohr)
   Symbol    Number           X              Y              Z
  ----------------------------------------------------------------
     O         8         0.00000000     0.00000000    -0.13000000
     X         0         0.00000000     0.00000000     1.00000000
     H         1         0.00000000    -1.49000000     1.03000000
     H         1         0.00000000     1.49000000     1.03000000
  ----------------------------------------------------------------
  Z-matrix   Atomic            Coordinates (in bohr)
   Symbol    Number           X              Y              Z
  ----------------------------------------------------------------
     O         8         0.00000000     0.00000000    -0.12000000
     H         1         0.00000000    -1.43000000     1.02000000
     H         1         0.00000000     1.43000000     1.02000000
  ----------------------------------------------------------------
     E(SCF)=       -76.02000000000              0.1D-10
  The final electronic energy is       -76.026091094 a.u.
";

#[test]
fn cfour_output_reads_every_table_without_dummies() {
    assert_eq!(hub_detect_format(None, CFOUR), Some("acesout"));
    let all = hub_read(
        "acesout",
        CFOUR,
        &HubOptions {
            frames: HubFrames::All,
            ..HubOptions::default()
        },
    )
    .unwrap();
    assert_eq!(all.len(), 2);
    assert_eq!(all[0].atomic_numbers, [8, 1, 1]);
    let last = read("acesout", CFOUR).pop().unwrap();
    assert!((last.positions.unwrap()[1][1] + 1.43 * 0.529_177_210_903).abs() < 1e-9);
    assert_eq!(last.energy_hartree, Some(-76.026091094));
}

#[test]
fn cfour_atom_without_zmatrix_table_uses_the_nuclear_list() {
    let text = "\
    NUCLEAR COORDINATES (IN A.U.) ARE :

    C #1        0.000000000000000        0.000000000000000        0.000000000000000

     E(SCF)=       -37.604542648423688              0.8D-12
";
    let s = read("acesout", text);
    assert_eq!(s[0].atomic_numbers, [6]);
    assert_eq!(s[0].energy_hartree, Some(-37.604_542_648_423_69));
    let broken = "Coordinates (in bohr)\n ---\n QQQ 9 0.0 0.0 0.0\n ---\n";
    assert!(hub_read("acesout", broken, &HubOptions::default()).is_err());
}

#[test]
fn turbomole_output_reads_the_coordinate_table() {
    let text = " dscf (host) : TURBOMOLE rev. V7.4.1
              atomic coordinates              atom shells charge pseudo isotop
          0.00000000    0.00000000    0.24187906    o      3    8.000    0     0
          0.00000000    1.41819042   -0.90906398    h      1    1.000    0     0
          0.00000000   -1.41819042   -0.90906398    h      1    1.000    0     0

                 |  total energy      =    -76.02609109442  |
";
    assert_eq!(hub_detect_format(None, text), Some("aoforce"));
    let s = read("aoforce", text);
    assert_eq!(s[0].atomic_numbers, [8, 1, 1]);
    assert!((s[0].positions.as_ref().unwrap()[1][1] - 1.41819042 * 0.529_177_210_903).abs() < 1e-9);
    assert_eq!(s[0].energy_hartree, Some(-76.02609109442));
}
