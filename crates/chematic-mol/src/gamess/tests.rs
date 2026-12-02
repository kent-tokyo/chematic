use super::*;

const LOG: &str = "\
          *         GAMESS VERSION = 30 SEP 2018 (R3)         *
 ATOM      ATOMIC                      COORDINATES (BOHR)
           CHARGE         X                   Y                   Z
 O           8.0     0.0000000000        0.0000000000        0.0000000000
 H           1.0     1.8897261250        0.0000000000        0.0000000000

 CHARGE OF MOLECULE                           =    0
 SPIN MULTIPLICITY                            =    2
 FINAL UHF ENERGY IS      -75.1000000000 AFTER  10 ITERATIONS
 COORDINATES OF ALL ATOMS ARE (ANGS)
   ATOM   CHARGE       X              Y              Z
 ------------------------------------------------------------
 O           8.0   0.0000000000   0.0000000000   0.0000000000
 H           1.0   0.9800000000   0.0000000000   0.0000000000
 FINAL UHF ENERGY IS      -75.2000000000 AFTER   8 ITERATIONS
 ***** EQUILIBRIUM GEOMETRY LOCATED *****
 COORDINATES OF ALL ATOMS ARE (ANGS)
   ATOM   CHARGE       X              Y              Z
 ------------------------------------------------------------
 O           8.0   0.0000000000   0.0000000000   0.0000000000
 H           1.0   0.9800000000   0.0000000000   0.0000000000
 EXECUTION OF GAMESS TERMINATED NORMALLY
";

#[test]
fn reads_input_steps_and_energies() {
    let out = parse_gamess_output(LOG).unwrap();
    assert_eq!(out.program, "GAMESS");
    assert_eq!(out.version.as_deref(), Some("30 SEP 2018 (R3)"));
    assert_eq!(out.labels, ["O", "H"]);
    assert_eq!(out.elements, [Element::O, Element::H]);
    assert_eq!((out.charge, out.multiplicity), (Some(0), Some(2)));
    assert!(out.terminated_normally);
    let sources: Vec<_> = out.frames.iter().map(|f| f.source).collect();
    assert_eq!(
        sources,
        [
            GamessFrameSource::Input,
            GamessFrameSource::Step,
            GamessFrameSource::Equilibrium
        ]
    );
    assert!((out.frames[0].positions[1][0] - 1.889_726_125 * GAMESS_BOHR_ANGSTROM).abs() < 1e-12);
    assert_eq!(out.frames[0].energy, Some(-75.1));
    assert_eq!(out.frames[1].energy, Some(-75.2));
    assert_eq!(out.frames[2].energy, None);
    assert_eq!(out.energies[1].method, "UHF");
    let json = out.to_json();
    assert_eq!(json["frames"][2]["source"], "equilibrium");
    assert_eq!(json["atomic_numbers"][0], 8);
}

#[test]
fn refuses_malformed_input() {
    assert!(parse_gamess_output("hello\n").is_err());
    let bad_z = LOG.replace(" H           1.0     1.88", " H           0.5     1.88");
    assert_eq!(parse_gamess_output(&bad_z).unwrap_err().line, 5);
    let swapped = LOG.replace(" H           1.0   0.98", " H           2.0   0.98");
    assert!(
        parse_gamess_output(&swapped)
            .unwrap_err()
            .message
            .contains("differs")
    );
    let energy = LOG.replace("-75.2000000000", "**************");
    assert_eq!(parse_gamess_output(&energy).unwrap_err().line, 15);
    let short = LOG.replace(
        "0.9800000000   0.0000000000   0.0000000000\n FINAL",
        "0.98\n FINAL",
    );
    assert!(parse_gamess_output(&short).is_err());
    let limits = GamessLimits {
        max_frames: 2,
        ..GamessLimits::default()
    };
    assert!(parse_gamess_output_with_limits(LOG, &limits).is_err());
}

#[test]
fn errors_display_their_line() {
    assert_eq!(error(0, "x").to_string(), "GAMESS output: x");
    assert_eq!(error(3, "y").to_string(), "GAMESS output line 3: y");
    let firefly = LOG.replace(
        "GAMESS VERSION = 30 SEP 2018 (R3)",
        "Firefly version 8.0.1, build number 8540",
    );
    let out = parse_gamess_output(&firefly).unwrap();
    assert_eq!(out.program, "Firefly");
    assert_eq!(out.version.as_deref(), Some("8.0.1, build number 8540"));
    let limits = GamessLimits {
        max_input_bytes: 10,
        ..GamessLimits::default()
    };
    assert!(parse_gamess_output_with_limits(LOG, &limits).is_err());
    let limits = GamessLimits {
        max_atoms: 1,
        ..GamessLimits::default()
    };
    assert!(parse_gamess_output_with_limits(LOG, &limits).is_err());
}

#[test]
fn table_and_header_refusals_name_their_cause() {
    let message = |text: &str| parse_gamess_output(text).unwrap_err().message;
    // No banner: the program defaults to GAMESS.
    let bare: String = LOG
        .lines()
        .filter(|l| !l.contains("GAMESS VERSION"))
        .map(|l| format!("{l}\n"))
        .collect();
    let out = parse_gamess_output(&bare).unwrap();
    assert_eq!((out.program.as_str(), out.version), ("GAMESS", None));
    // A table header on the last line.
    let header = " ATOM      ATOMIC                      COORDINATES (BOHR)\n";
    assert_eq!(message(header), "unexpected end of file");
    assert_eq!(
        message(&LOG.replace(
            "SPIN MULTIPLICITY                            =    2",
            "SPIN MULTIPLICITY = two"
        )),
        "invalid multiplicity 'two'"
    );
    assert_eq!(
        message(&LOG.replace(
            " H           1.0     1.8897261250",
            " H           1.0     1.8897261250 9"
        )),
        "expected 'label charge x y z'"
    );
    let empty = format!("{header}           CHARGE         X\n\n");
    assert_eq!(message(&empty), "empty coordinate table");
    let step_first = LOG.split_once(" CHARGE OF MOLECULE").unwrap().1;
    let step_first = format!(
        " COORDINATES OF ALL ATOMS ARE (ANGS){}",
        step_first
            .split_once(" COORDINATES OF ALL ATOMS ARE (ANGS)")
            .unwrap()
            .1
    );
    assert_eq!(message(&step_first), "coordinates before the input table");
}
