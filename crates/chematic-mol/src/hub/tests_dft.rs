//! SIESTA and GULP output. The texts follow the layout of SIESTA 5 and
//! GULP 6 outputs; the structures are our own.

use super::*;

const BOHR: f64 = 0.529_177_210_903;

fn all() -> HubOptions {
    HubOptions {
        frames: HubFrames::All,
        ..HubOptions::default()
    }
}

fn positions(s: &HubStructure) -> &[[f64; 3]] {
    s.positions.as_deref().unwrap()
}

const SIESTA: &str = "\
Siesta Version  : 5.0.0
Species number:   1 Atomic number:    8 Label: O
Species number:   2 Atomic number:    1 Label: H
Species number:   3 Label: Bessel (floating Bessel functions)
Species number:   4 Atomic number:   -1 Label: Hghost (floating PAOs)

siesta: Atomic coordinates (Bohr) and species
siesta:      0.00000   0.00000   0.00000  1        1
siesta:      1.43052   1.10738   0.00000  2        2

outcell: Unit cell vectors (Ang):
       10.000000    0.000000    0.000000
        0.000000   10.000000    0.000000
        0.000000    0.000000   10.000000

outcoor: Atomic coordinates (Ang):
    0.00000000    0.00000000    0.00000000   1       1  O
    0.75700000    0.58600000    0.00000000   2       2  H
   -0.75700000    0.58600000    0.00000000   2       3  H
    0.37850000    0.29300000    0.00000000   3       4  Bessel
    0.10000000    0.10000000    0.00000000   4       5  Hghost

outcoor: Relaxed atomic coordinates (fractional):
    0.00000000    0.00000000    0.00000000   1       1  O
    0.07600000    0.05900000    0.00000000   2       2  H
   -0.07600000    0.05900000    0.00000000   2       3  H

siesta: Final energy (eV):
siesta:         Total =    -466.191200
";

#[test]
fn siesta_frames_units_and_floating_sites() {
    let s = hub_read("siesta", SIESTA, &all()).unwrap();
    assert_eq!(s.len(), 2);
    // Floating Bessel and ghost sites are not atoms.
    assert_eq!(s[0].atomic_numbers, [8, 1, 1]);
    assert_eq!(positions(&s[0])[1], [0.757, 0.586, 0.0]);
    assert!((positions(&s[1])[1][0] - 0.76).abs() < 1e-9);
    assert_eq!(s[1].cell.unwrap()[2], [0.0, 0.0, 10.0]);
    assert!((s[1].energy_hartree.unwrap() * 27.211_386_245_988 + 466.1912).abs() < 1e-6);
    assert_eq!(
        hub_read("siesta", SIESTA, &HubOptions::default())
            .unwrap()
            .len(),
        1
    );
    // A fractional block printed before its cell takes the next cell.
    let before = SIESTA.replacen(
        "outcell: Unit cell vectors (Ang):",
        "outcoor: Atomic coordinates (fractional):\n    0.1 0.0 0.0   1   1  O\n\noutcell: Unit cell vectors (Ang):",
        1,
    );
    assert!((positions(&hub_read("siesta", &before, &all()).unwrap()[0])[0][0] - 1.0).abs() < 1e-9);
    // Bohr blocks; and only the initial Bohr echo of a single point.
    let bohr = "Species number:   1 Atomic number:    1 Label: H\noutcoor: Atomic coordinates (Bohr):\n 0 0 0 1 1 H\n 0 0 1.4 1 2 H\n";
    assert!(
        (positions(&hub_read("siesta", bohr, &all()).unwrap()[0])[1][2] - 1.4 * BOHR).abs() < 1e-12
    );
    let single: String = SIESTA.split("\noutcell").next().unwrap().to_string();
    let s = &hub_read("siesta", &single, &all()).unwrap()[0];
    assert_eq!(s.atom_count(), 2);
    assert!(s.cell.is_none() && s.energy_hartree.is_none());
}

const FDF_RUN: &str = "\
LatticeConstant       2.0 Bohr   # comment
AtomicCoordinatesFormat  FORMAT
%block AtomicCoordinatesAndAtomicSpecies
 0.000  0.000  0.000  1
 0.500  0.000  0.000  2
%endblock AtomicCoordinatesAndAtomicSpecies
Species number:   1 Atomic number:    8 Label: O
Species number:   2 Atomic number:    1 Label: H
L=0  Nkbl=1  erefs: 0.17977+309
";

#[test]
fn siesta_run_that_stopped_early_keeps_its_input_block() {
    let x = |format: &str, extra: &str| -> Result<f64, HubError> {
        let text = format!("{extra}{}", FDF_RUN.replace("FORMAT", format));
        Ok(positions(&hub_read("siesta", &text, &all())?[0])[1][0])
    };
    assert_eq!(x("Ang", "").unwrap(), 0.5);
    assert_eq!(x("NotScaledCartesianAng", "").unwrap(), 0.5);
    assert!((x("Bohr", "").unwrap() - 0.5 * BOHR).abs() < 1e-12);
    assert!((x("ScaledCartesian", "").unwrap() - BOHR).abs() < 1e-12);
    let cell = "outcell: Unit cell vectors (Ang):\n 4 0 0\n 0 4 0\n 0 0 4\n";
    assert_eq!(x("Fractional", cell).unwrap(), 2.0);
    // No format line: SIESTA's default is Bohr.
    let default = FDF_RUN.replace("AtomicCoordinatesFormat  FORMAT\n", "");
    let p = positions(&hub_read("siesta", &default, &all()).unwrap()[0])[1][0];
    assert!((p - 0.5 * BOHR).abs() < 1e-12);
    assert!(x("Fractional", "").is_err(), "fractional without a cell");
    assert!(x("Furlongs", "").is_err(), "unknown format");
    let ang = FDF_RUN
        .replace("FORMAT", "ScaledCartesian")
        .replace("2.0 Bohr", "2.0 Ang");
    assert_eq!(
        positions(&hub_read("siesta", &ang, &all()).unwrap()[0])[1][0],
        1.0
    );
    let unscaled = FDF_RUN
        .replace("FORMAT", "ScaledCartesian")
        .replace("LatticeConstant       2.0 Bohr   # comment\n", "");
    assert!(
        hub_read("siesta", &unscaled, &all()).is_err(),
        "no lattice constant"
    );
    for (bad, why) in [
        ("no species".to_string(), "species"),
        ("Species number:   1 Atomic number:    8 Label: O\n".to_string(), "coordinates"),
        (
            "Species number:   3 Label: Bessel (floating)\nSpecies number:   1 Atomic number:    8 Label: O\noutcoor: Atomic coordinates (Ang):\n 0 0 0 3 1 Bessel\n".to_string(),
            "only floating sites",
        ),
    ] {
        assert!(hub_read("siesta", &bad, &all()).is_err(), "{why}");
    }
}

const GULP: &str = "\
*                       GENERAL UTILITY LATTICE PROGRAM                        *
*                                 GULP 6.1                                     *
  Cartesian lattice vectors (Angstroms) :

        4.000000    0.000000    0.000000
        0.000000    4.000000    0.000000
        0.000000    0.000000    4.000000

  Fractional coordinates of asymmetric unit :

--------------------------------------------------------------------------------
   No.  Atomic       x           y          z         Charge      Occupancy
        Label      (Frac)      (Frac)     (Frac)        (e)         (Frac)
--------------------------------------------------------------------------------
      1 Mg    c    0.000000    0.000000    0.000000     2.00000    1.000000
      2 O1    c    0.500000 *  0.000000 *  0.000000 *   0.86902    1.000000
      3 O1    s    0.500000 *  0.000000 *  0.000000 *  -2.86902    1.000000
--------------------------------------------------------------------------------
*  Output for configuration   1                                                *
  Final energy =     -41.07700000 eV
  Final fractional coordinates of atoms :

--------------------------------------------------------------------------------
   No.  Atomic        x           y          z          Radius
        Label       (Frac)      (Frac)     (Frac)       (Angs)
--------------------------------------------------------------------------------
     1  Mg    c     0.000000    0.000000    0.000000    0.000000
     2  O1    c     0.510000    0.000000    0.000000    0.000000
     3  O1    s     0.520000    0.000000    0.000000    0.000000
--------------------------------------------------------------------------------
";

#[test]
fn gulp_cores_cells_and_configurations() {
    let s = &hub_read("got", GULP, &all()).unwrap()[0];
    // Shells are not atoms; the final fractional table wins.
    assert_eq!(s.atomic_numbers, [12, 8]);
    assert!((positions(s)[1][0] - 2.04).abs() < 1e-9);
    assert_eq!(s.cell.unwrap()[1], [0.0, 4.0, 0.0]);
    assert!((s.energy_hartree.unwrap() * 27.211_386_245_988 + 41.077).abs() < 1e-6);
    assert_eq!(hub_detect_format(Some("x.gout"), ""), Some("got"));
    // Final Cartesian coordinates and lattice vectors beat everything else.
    let cart = format!(
        "{GULP}  Final Cartesian coordinates :\n\n----\n No. Label x y z\n----\n     1  Mg    c     0.1    0.0    0.0    2.0    1.0\n----\n  Final Cartesian lattice vectors (Angstroms) :\n\n 5 0 0\n 0 5 0\n 0 0 5\n"
    );
    let s = &hub_read("got", &cart, &all()).unwrap()[0];
    assert_eq!((s.atom_count(), positions(s)[0][0]), (1, 0.1));
    assert_eq!(s.cell.unwrap()[0], [5.0, 0.0, 0.0]);
    // A run that stopped before any configuration output: the input unit.
    let input = GULP.split("*  Output").next().unwrap();
    assert_eq!(
        positions(&hub_read("got", input, &all()).unwrap()[0])[1][0],
        2.0
    );
    // Two configurations, each with its own final table.
    let part = GULP.split("*  Output").nth(1).unwrap();
    let two = format!("{GULP}*  Output{part}");
    assert_eq!(hub_read("got", &two, &all()).unwrap().len(), 2);
    let cluster = "GULP\n  Cartesian coordinates of cluster :\n\n----\n No. Label x y z\n----\n 1 Na c 0 0 0 1 1\n 2 Cl c 2.8 0 0 -1 1\n----\n";
    assert_eq!(
        hub_read("got", cluster, &all()).unwrap()[0].atomic_numbers,
        [11, 17]
    );
    let no_cell = GULP.replace("Cartesian lattice vectors (Angstroms) :", "Lattice:");
    for (bad, why) in [
        ("not this program".to_string(), "not GULP"),
        ("GULP\n".to_string(), "no coordinates"),
        (no_cell, "fractional without lattice"),
        (cluster.replace(" 1 Na c", " 1 Qq c"), "label"),
        (
            cluster.replace(" 2 Cl c 2.8 0 0 -1 1", " 2 Cl c 2.8"),
            "short row",
        ),
        (
            cluster.replace(" 2 Cl c 2.8 0 0", " 2 Cl c 2.8 x 0"),
            "number",
        ),
        (
            cluster
                .replace(" 1 Na c", " 1 Na s")
                .replace(" 2 Cl c", " 2 Cl bs"),
            "shells only",
        ),
    ] {
        assert!(hub_read("got", &bad, &all()).is_err(), "{why}");
    }
}
