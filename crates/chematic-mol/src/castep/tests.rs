use super::*;

const RUN: &str = "\
 +-------------------------------------------------+
 | Welcome to Academic Release CASTEP version 23.1 |
 +-------------------------------------------------+
                                      Unit Cell
        Real Lattice(A)                      Reciprocal Lattice(1/A)
   5.0000000   0.0000000   0.0000000        1.2566371   0.0000000   0.0000000
   0.0000000   5.0000000   0.0000000        0.0000000   1.2566371   0.0000000
   0.0000000   0.0000000   5.0000000        0.0000000   0.0000000   1.2566371

                         Total number of ions in cell =    2

            xxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxx
            x  Element    Atom        Fractional coordinates of atoms  x
            x            Number           u          v          w      x
            x----------------------------------------------------------x
            x  H            1         0.000000   0.000000   0.000000   x
            x  H:D          2         0.300000   0.000000   0.000000   x
            xxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxx

Final energy, E             =  -31.10000000     eV
Final energy, E             =  -31.20000000     eV
Final free energy (E-TS)    =  -31.30000000     eV

 ******************************** Constrained Forces ********************************
 *                                                                                  *
 *                           Cartesian components (eV/A)                            *
 * -------------------------------------------------------------------------------- *
 *                         x                    y                    z              *
 *                                                                                  *
 * H               1     -1.00000(cons'd)      0.00000              0.00000         *
 * H:D             2      1.00000              0.00000              0.00000         *
 *                                                                                  *
 ************************************************************************************

 ***************** Stress Tensor *****************
 *                                               *
 *          Cartesian components (GPa)           *
 * --------------------------------------------- *
 *             x             y             z     *
 *                                               *
 *  x     -1.000000      0.000000      0.000000  *
 *  y      0.000000     -2.000000      0.000000  *
 *  z      0.000000      0.000000     -3.000000  *
 *                                               *
 *  Pressure:    2.0000                          *
 *                                               *
 *************************************************

 BFGS: starting iteration         1 with trial guess (lambda=  1.000000)

            x  Element    Atom        Fractional coordinates of atoms  x
            x            Number           u          v          w      x
            x----------------------------------------------------------x
            x  H            1         0.010000   0.000000   0.000000   x
            x  H:D          2         0.290000   0.000000   0.000000   x

Final energy, E             =  -31.40000000     eV

 Finalisation time   =      0.01 s
";

#[test]
fn reads_steps_with_their_results() {
    let out = parse_castep_output(RUN).unwrap();
    assert_eq!(out.runs.len(), 1);
    let run = &out.runs[0];
    assert_eq!(run.version.as_deref(), Some("23.1"));
    assert!(run.finished);
    assert_eq!(run.frames.len(), 2);
    let first = &run.frames[0];
    assert_eq!(first.labels, ["H", "H:D"]);
    assert_eq!(first.elements, [Element::H, Element::H]);
    assert_eq!(first.positions[1], [1.5, 0.0, 0.0]);
    assert_eq!(first.energy("Final energy, E"), Some(-31.2));
    assert_eq!(first.energy("Final free energy (E-TS)"), Some(-31.3));
    assert_eq!(first.forces[0].title, "Constrained Forces");
    assert_eq!(first.forces[0].values[0], [-1.0, 0.0, 0.0]);
    assert_eq!(first.forces[0].constrained[0], [true, false, false]);
    assert_eq!(first.stress.unwrap()[2][2], -3.0);
    assert_eq!(first.pressure, Some(2.0));
    // The second step keeps the cell, gets new positions and only its own results.
    let second = &run.frames[1];
    assert_eq!(second.line, 49);
    assert_eq!(second.cell, first.cell);
    assert!((second.positions[0][0] - 0.05).abs() < 1e-12);
    assert_eq!(second.energies, [("Final energy, E".to_string(), -31.4)]);
    assert!(second.forces.is_empty() && second.stress.is_none());
    let json = out.to_json();
    assert_eq!(
        json["runs"][0]["frames"][0]["energies"]["Final energy, E"],
        -31.2
    );
    assert_eq!(
        json["runs"][0]["frames"][0]["forces"][0]["constrained"][0][0],
        true
    );
}

#[test]
fn appended_runs_are_kept_apart() {
    let two = format!("{RUN}{RUN}");
    let out = parse_castep_output(&two).unwrap();
    assert_eq!(out.runs.len(), 2);
    assert_eq!(out.runs[1].line, RUN.lines().count() + 2);
}

#[test]
fn refuses_malformed_input() {
    assert!(
        parse_castep_output("hello\n")
            .unwrap_err()
            .message
            .contains("no CASTEP run")
    );
    let early = RUN.replace(
        "                                      Unit Cell",
        " BFGS: starting iteration 0",
    );
    assert!(parse_castep_output(&early).is_err());
    let bad = RUN.replace("0.300000   0.000000", "0.3x0000   0.000000");
    assert_eq!(parse_castep_output(&bad).unwrap_err().line, 17);
    let unknown = RUN.replace("x  H:D ", "x  Qq  ");
    assert!(
        parse_castep_output(&unknown)
            .unwrap_err()
            .message
            .contains("'Qq'")
    );
    let count = RUN.replace("cell =    2", "cell =    0");
    assert!(parse_castep_output(&count).is_err());
    let stress = RUN.replace(" *  y      0.000000", " *  q      0.000000");
    assert!(parse_castep_output(&stress).is_err());
    let force = RUN.replace(
        "1.00000              0.00000              0.00000         *",
        "1.0 *",
    );
    assert!(parse_castep_output(&force).is_err());
    let limits = CastepLimits {
        max_frames: 1,
        ..CastepLimits::default()
    };
    assert!(parse_castep_output_with_limits(RUN, &limits).is_err());
}

#[test]
fn errors_display_their_line() {
    assert_eq!(error(0, "x").to_string(), ".castep: x");
    assert_eq!(error(3, "y").to_string(), ".castep line 3: y");
    let limits = CastepLimits {
        max_input_bytes: 10,
        ..CastepLimits::default()
    };
    assert!(parse_castep_output_with_limits(RUN, &limits).is_err());
    let limits = CastepLimits {
        max_atoms: 1,
        ..CastepLimits::default()
    };
    assert!(parse_castep_output_with_limits(RUN, &limits).is_err());
    let changed = format!(
        "{}\n                         Total number of ions in cell =    3\n",
        RUN.split(" Finalisation").next().unwrap()
    );
    assert!(
        parse_castep_output(&changed)
            .unwrap_err()
            .message
            .contains("changed")
    );
}

#[test]
fn header_and_table_refusals_name_their_cause() {
    let message = |text: &str| parse_castep_output(text).unwrap_err().message;
    // A second banner line before the structure keeps the first version.
    let twice = RUN.replacen(
        " | Welcome to Academic Release CASTEP version 23.1 |\n",
        " | Welcome to CASTEP |\n | Welcome to Academic Release CASTEP version 23.1 |\n",
        1,
    );
    let runs = parse_castep_output(&twice).unwrap().runs;
    assert_eq!(runs.len(), 1);
    assert_eq!(runs[0].version.as_deref(), Some("23.1"));
    assert_eq!(
        message(&RUN.replace("cell =    2", "cell =    two")),
        "invalid ion count 'two'"
    );
    assert_eq!(
        message(&RUN.replace(
            "                         Total number of ions in cell =    2\n",
            ""
        )),
        "table before 'Total number of ions in cell'"
    );
    assert_eq!(
        message(&RUN.replace(
            "   0.0000000   5.0000000   0.0000000        0.0000000   1.2566371   0.0000000",
            "   0.0000000"
        )),
        "expected three numbers"
    );
    assert_eq!(
        message(&RUN.replacen(
            "            x  H:D          2         0.300000   0.000000   0.000000   x",
            "            y  H:D          2         0.300000   0.000000   0.000000   x",
            1
        )),
        "expected 'x label n u v w x'"
    );
    let cut = &RUN[..RUN
        .find("            x  H:D          2         0.300000")
        .unwrap()];
    assert_eq!(message(cut), "unexpected end of file");
}
