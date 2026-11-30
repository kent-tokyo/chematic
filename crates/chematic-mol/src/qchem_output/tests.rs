use super::*;

const LOG: &str = "\
                  Welcome to Q-Chem
 Q-Chem 5.4 (devel), Q-Chem, Inc., Pleasanton, CA (2021)
$molecule
 -1 2
 O 0.0 0.0 0.0
$end
             Standard Nuclear Orientation (Angstroms)
    I     Atom           X                Y                Z
 ----------------------------------------------------------------
    1      O       0.0000000000     0.0000000000     0.0000000000
    2      H       0.9700000000     0.0000000000     0.0000000000
 ----------------------------------------------------------------
 Total energy in the final basis set =      -75.1000000000
 Total energy in the final basis set =      -75.2000000000
             Standard Nuclear Orientation (Bohr)
    I     Atom           X                Y                Z
 ----------------------------------------------------------------
    1      O       0.0000000000     0.0000000000     0.0000000000
    2      H       2.0000000000     0.0000000000     0.0000000000
 ----------------------------------------------------------------
 Final energy is   -75.20000000000000
 **  OPTIMIZATION CONVERGED  **
        *  Thank you very much for using Q-Chem.  Have a nice day.  *
";

#[test]
fn reads_frames_energies_and_input() {
    let out = parse_qchem_output(LOG).unwrap();
    assert_eq!(out.version.as_deref(), Some("5.4 (devel)"));
    assert_eq!((out.charge, out.multiplicity), (Some(-1), Some(2)));
    assert_eq!(out.frames.len(), 2);
    assert_eq!(out.frames[0].elements, [Element::O, Element::H]);
    assert_eq!(out.frames[0].energy, Some(-75.2));
    assert_eq!(out.frames[1].energy, None);
    assert!((out.frames[1].positions[1][0] - 2.0 * QCHEM_BOHR_ANGSTROM).abs() < 1e-12);
    assert_eq!(out.scf_energies, [-75.1, -75.2]);
    assert_eq!(out.final_energy, Some(-75.2));
    assert!(out.optimization_converged && out.finished);
    assert_eq!(out.to_json()["frames"][0]["atomic_numbers"][1], 1);
}

#[test]
fn refuses_malformed_input() {
    assert!(parse_qchem_output("hello\n").is_err());
    let read = LOG.replace(" -1 2\n", " read\n");
    assert_eq!(parse_qchem_output(&read).unwrap().charge, None);
    let bad = LOG.replace(" -1 2\n", " -1\n");
    assert_eq!(parse_qchem_output(&bad).unwrap_err().line, 4);
    let unknown = LOG.replace("2      H       0.97", "2      Qq      0.97");
    assert!(
        parse_qchem_output(&unknown)
            .unwrap_err()
            .message
            .contains("'Qq'")
    );
    let units = LOG.replace("Orientation (Bohr)", "Orientation (furlongs)");
    assert!(parse_qchem_output(&units).is_err());
    let energy = LOG.replace("-75.1000000000", "nan");
    assert_eq!(parse_qchem_output(&energy).unwrap_err().line, 13);
    let limits = QchemLimits {
        max_frames: 1,
        ..QchemLimits::default()
    };
    assert!(parse_qchem_output_with_limits(LOG, &limits).is_err());
}

#[test]
fn errors_display_their_line() {
    assert_eq!(error(0, "x").to_string(), "Q-Chem output: x");
    assert_eq!(error(3, "y").to_string(), "Q-Chem output line 3: y");
    let limits = QchemLimits {
        max_input_bytes: 10,
        ..QchemLimits::default()
    };
    assert!(parse_qchem_output_with_limits(LOG, &limits).is_err());
    let limits = QchemLimits {
        max_atoms: 1,
        ..QchemLimits::default()
    };
    assert!(parse_qchem_output_with_limits(LOG, &limits).is_err());
    let empty = LOG.replace(
        "    1      O       0.0000000000     0.0000000000     0.0000000000\n    2      H       0.9700000000     0.0000000000     0.0000000000\n",
        "",
    );
    assert!(parse_qchem_output(&empty).is_err());
}
