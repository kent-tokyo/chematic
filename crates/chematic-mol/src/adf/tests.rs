use super::*;

const LOG: &str = "\
 *   Amsterdam Density Functional  (ADF)         2013.01   April 2, 2013       *
 Net Charge: 0 (Nuclei minus Electrons)

 ATOMS
 =====                            X Y Z                    CHARGE
                                (Angstrom)             Nucl     +Core       At.Mass
                       --------------------------    ----------------       -------
    1  O               0.0000    0.0000    0.0000      8.00      8.00       15.9949
    2  H.dz            0.9600    0.0000    0.0000      1.00      1.00        1.0078

 Net Charge: 1 (Nuclei minus Electrons)
 Spin polar: -2 (Spin_A minus Spin_B electrons)
 Coordinates (Cartesian)
 =======================

     Atom                    bohr                                 angstrom
                   X           Y           Z              X           Y           Z
 -------------------------------------------------------------------------------------
     1 O       0.000000    0.000000    0.000000       0.000000    0.000000    0.000000
     2 H       1.814137    0.000000    0.000000       0.960000    0.000000    0.000000
 Energy  old :         -5.14170647
         new :         -5.15951374
current energy                               -5.16285186 Hartree
Geometry Convergence after Step   5       ** CONVERGED **
                                                *  Final Geometry  *
 Coordinates (Cartesian)
 =======================

     Atom                    bohr                                 angstrom
                   X           Y           Z              X           Y           Z
 -------------------------------------------------------------------------------------
     1 O       0.000000    0.000000    0.000000       0.000000    0.000000    0.000000
     2 H       1.833034    0.000000    0.000000       0.970000    0.000000    0.000000
Total Bonding Energy:               -5.162850967929664       -140.4883
  Total Bonding Energy:             -5.162850967929650       -140.4883
 <Feb19-2014> <05:50:16>  NORMAL TERMINATION
";

/// `LOG` with its 1-based line `n` replaced by `text`.
fn with_line(n: usize, text: &str) -> String {
    let mut lines: Vec<&str> = LOG.lines().collect();
    lines[n - 1] = text;
    lines.join("\n") + "\n"
}

#[test]
fn reads_atoms_steps_energies() {
    let out = parse_adf_output(LOG).unwrap();
    assert_eq!(out.version.as_deref(), Some("2013.01"));
    assert_eq!(out.labels, ["O", "H.dz"]);
    assert_eq!(out.elements, [Element::O, Element::H]);
    assert_eq!(out.nuclear_charges, [8.0, 1.0]);
    assert_eq!((out.charge, out.multiplicity), (Some(1), Some(3)));
    assert!(out.geometry_converged && out.finished);
    let sources: Vec<_> = out.frames.iter().map(|f| f.source).collect();
    assert_eq!(
        sources,
        [
            AdfFrameSource::Atoms,
            AdfFrameSource::Step,
            AdfFrameSource::Final
        ]
    );
    assert_eq!(out.frames[0].line, 4);
    assert_eq!(out.frames[2].positions[1], [0.97, 0.0, 0.0]);
    assert_eq!(out.step_energies, [(22, -5.15951374), (23, -5.16285186)]);
    assert_eq!(out.bonding_energies, [(34, -5.162850967929664)]);
    let json = out.to_json();
    assert_eq!(json["frames"][0]["source"], "atoms");
    assert_eq!(json["frames"][1]["source"], "step");
    assert_eq!(json["frames"][2]["source"], "final");
    assert_eq!(json["step_energies"][0]["line"], 22);
    assert_eq!(json["bonding_energies"][0]["line"], 34);
    let closed = with_line(12, "");
    assert_eq!(parse_adf_output(&closed).unwrap().multiplicity, Some(1));
    let old = LOG.replace(
        "Geometry Convergence after Step   5       ** CONVERGED **",
        "                            Geometry CONVERGED",
    );
    assert!(parse_adf_output(&old).unwrap().geometry_converged);
}

#[test]
fn refuses_malformed_input() {
    let cases = [
        (
            8,
            "    1  O               0.0000    0.0000    0.0000      8.00",
        ),
        (
            8,
            "    1  Qq              0.0000    0.0000    0.0000      8.00      8.00       1.0",
        ),
        (
            8,
            "    1  O               0.000x    0.0000    0.0000      8.00      8.00       1.0",
        ),
        (11, " Net Charge: x (Nuclei minus Electrons)"),
        (12, " Spin polar: x (Spin_A minus Spin_B electrons)"),
        (19, "     1 O       0.000000    0.000000"),
        (
            19,
            "     1 N       0.000000    0.000000    0.000000       0.0   0.0   0.0",
        ),
        (
            19,
            "     1 O       0.000000    0.000000    0.000000       0.0   0.0   0.x",
        ),
        (22, "         new :         -5.1x"),
        (
            23,
            "current energy                               nan Hartree",
        ),
        (34, "Total Bonding Energy:               x"),
    ];
    for (line, text) in cases {
        let err = parse_adf_output(&with_line(line, text)).unwrap_err();
        assert_eq!(err.line, line, "{text}: {err}");
    }
    assert!(parse_adf_output("hello\n").is_err());
    assert!(parse_adf_output(&LOG[..LOG.find("    1  O").unwrap()]).is_err());
    assert_eq!(parse_adf_output(&with_line(8, "")).unwrap_err().line, 4);
}

#[test]
fn limits_and_errors_display() {
    assert_eq!(error(0, "x").to_string(), "ADF output: x");
    assert_eq!(error(3, "y").to_string(), "ADF output line 3: y");
    for limits in [
        AdfLimits {
            max_input_bytes: 10,
            ..AdfLimits::default()
        },
        AdfLimits {
            max_atoms: 1,
            ..AdfLimits::default()
        },
        AdfLimits {
            max_atoms: 3,
            ..AdfLimits::default()
        },
        AdfLimits {
            max_frames: 2,
            ..AdfLimits::default()
        },
    ] {
        assert!(parse_adf_output_with_limits(LOG, &limits).is_err());
    }
}
