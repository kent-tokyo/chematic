use super::*;

const LOG: &str = "\
              Northwest Computational Chemistry Package (NWChem) 7.0.0

                             Geometry \"geometry\" -> \"\"
                             -------------------------

 Output coordinates in angstroms (scale by  1.889725989 to convert to a.u.)

  No.       Tag          Charge          X              Y              Z
 ---- ---------------- ---------- -------------- -------------- --------------
    1 O                    8.0000     0.00000000     0.00000000     0.00000000
    2 H1                   1.0000     0.96000000     0.00000000     0.00000000
    3 bqH                  0.0000     0.00000000     0.96000000     0.00000000

  charge          =   0.00
  open shells     =     1
         Total SCF energy =    -75.100000000000
          Step   1

                         Geometry \"geometry\" -> \"geometry\"
                         -------------------------------------

 Output coordinates in a.u. (scale by  1.000000000 to convert to a.u.)

  No.       Tag          Charge          X              Y              Z
 ---- ---------------- ---------- -------------- -------------- --------------
    1 O                    8.0000     0.00000000     0.00000000     0.00000000
    2 H1                   1.0000     1.88972599     0.00000000     0.00000000
    3 bqH                  0.0000     0.00000000     1.88972599     0.00000000

         Total SCF energy =    -75.200000000000
         Total SCF energy =    -75.250000000000
                         RHF ENERGY GRADIENTS

    atom               coordinates                        gradient
                 x          y          z           x          y          z
   1 O       0.000000   0.000000   0.000000    0.001000   0.000000   0.000000
   2 H1      1.889726   0.000000   0.000000   -0.001000   0.000000   0.000000
   3 bqH     0.000000   1.889726   0.000000    0.000000   0.000000   0.000000

          Total MP2 energy           -75.300000000000
 CCSD(T) total energy / hartree       =       -75.400000000000
      Optimization converged
 Total times  cpu:        0.1s     wall:        0.3s
";

#[test]
fn reads_frames_energies_and_gradients() {
    let out = parse_nwchem_output(LOG).unwrap();
    assert_eq!(out.version.as_deref(), Some("7.0.0"));
    assert_eq!((out.charge, out.multiplicity), (Some(0), Some(3)));
    assert!(out.optimization_converged && out.finished);
    assert_eq!(out.frames.len(), 2);
    let f = &out.frames[0];
    assert_eq!((f.line, f.name.as_str(), f.step), (3, "geometry", None));
    assert_eq!(f.labels, ["O", "H1", "bqH"]);
    assert_eq!(f.elements, [Some(Element::O), Some(Element::H), None]);
    assert_eq!(f.nuclear_charges, [8.0, 1.0, 0.0]);
    assert_eq!(f.energy, Some(-75.1));
    let g = &out.frames[1];
    assert_eq!(g.step, Some(1));
    assert!((g.positions[1][0] - 1.0).abs() < 1e-8);
    assert_eq!(g.energy, Some(-75.2));
    let methods: Vec<_> = out.energies.iter().map(|e| e.method.as_str()).collect();
    assert_eq!(methods, ["SCF", "SCF", "SCF", "MP2", "CCSD(T)"]);
    assert_eq!(out.energies[4].hartree, -75.4);
    assert_eq!(out.gradients.len(), 1);
    assert_eq!(out.gradients[0].method, "RHF");
    assert_eq!(out.gradients[0].gradient[1][0], -0.001);
    assert!((out.gradients[0].positions[1][0] - 1.0).abs() < 1e-6);
    let json = out.to_json();
    assert_eq!(json["frames"][0]["atomic_numbers"][2], 0);
    assert_eq!(json["gradients"][0]["method"], "RHF");
}

#[test]
fn dft_charge_lines_and_tags() {
    let dft = LOG
        .replace(
            "  charge          =   0.00",
            "          Charge           :    -1",
        )
        .replace(
            "  open shells     =     1",
            "          Spin multiplicity : doublet",
        );
    let out = parse_nwchem_output(&dft).unwrap();
    assert_eq!((out.charge, out.multiplicity), (Some(-1), Some(2)));
    let ignored = with_line(14, "  Charge of the frog").replace(
        "          Total MP2",
        " Charges : 5\n Total energy =    -1.0\n          Total MP2",
    );
    let out = parse_nwchem_output(&ignored).unwrap();
    assert_eq!(out.charge, None);
    assert_eq!(out.energies.len(), 5);
    assert_eq!(nwchem_tag_element("Ca2"), Some(Some(Element::CA)));
    assert_eq!(nwchem_tag_element("c"), Some(Some(Element::C)));
    assert_eq!(nwchem_tag_element("Xe"), Some(Some(Element::XE)));
    assert_eq!(nwchem_tag_element("X1"), Some(None));
    assert_eq!(nwchem_tag_element("Bq"), Some(None));
    assert_eq!(nwchem_tag_element("1"), None);
    assert_eq!(nwchem_tag_element("Qq"), None);
}

/// `LOG` with its 1-based line `n` replaced by `text`.
fn with_line(n: usize, text: &str) -> String {
    let mut lines: Vec<&str> = LOG.lines().collect();
    lines[n - 1] = text;
    lines.join("\n") + "\n"
}

#[test]
fn refuses_malformed_input() {
    let cases = [
        (
            11,
            "    2 H1                   1.0000     0.96000000     0.00000000",
        ),
        (
            11,
            "    2 H1                   1.0000     0.9x000000     0.0     0.0",
        ),
        (
            11,
            "    x H1                   1.0000     0.96000000     0.0     0.0",
        ),
        (
            11,
            "    2 Qq                   1.0000     0.96000000     0.0     0.0",
        ),
        (16, "         Total SCF energy =    -75.1x"),
        (
            36,
            "   2 H1      1.889726   0.000000   0.000000   -0.00x   0.0   0.0",
        ),
        (36, "   2 H1      1.889726   0.000000"),
        (22, " Output coordinates in furlongs"),
        (15, "  open shells     =     x"),
        (15, "  Spin multiplicity : many"),
    ];
    for (line, text) in cases {
        let err = parse_nwchem_output(&with_line(line, text)).unwrap_err();
        assert_eq!(err.line, line, "{text}: {err}");
    }
    assert!(parse_nwchem_output("hello\n").is_err());
    let truncated = &LOG[..LOG.find("  No.").unwrap()];
    assert!(parse_nwchem_output(truncated).is_err());
    let empty = LOG.replace(
        "    1 O                    8.0000     0.00000000     0.00000000     0.00000000\n    2 H1                   1.0000     0.96000000     0.00000000     0.00000000\n    3 bqH                  0.0000     0.00000000     0.96000000     0.00000000\n",
        "",
    );
    assert_eq!(parse_nwchem_output(&empty).unwrap_err().line, 3);
    let no_gradient = LOG.replace(
        "   1 O       0.000000   0.000000   0.000000    0.001000   0.000000   0.000000\n   2 H1      1.889726   0.000000   0.000000   -0.001000   0.000000   0.000000\n   3 bqH     0.000000   1.889726   0.000000    0.000000   0.000000   0.000000\n",
        "",
    );
    assert_eq!(parse_nwchem_output(&no_gradient).unwrap_err().line, 32);
}

#[test]
fn limits_and_errors_display() {
    assert_eq!(error(0, "x").to_string(), "NWChem output: x");
    assert_eq!(error(3, "y").to_string(), "NWChem output line 3: y");
    for limits in [
        NwchemOutputLimits {
            max_input_bytes: 10,
            ..NwchemOutputLimits::default()
        },
        NwchemOutputLimits {
            max_atoms: 4,
            ..NwchemOutputLimits::default()
        },
        NwchemOutputLimits {
            max_atoms: 6,
            ..NwchemOutputLimits::default()
        },
        NwchemOutputLimits {
            max_frames: 1,
            ..NwchemOutputLimits::default()
        },
    ] {
        assert!(parse_nwchem_output_with_limits(LOG, &limits).is_err());
    }
    let one_frame = NwchemOutputLimits {
        max_frames: 0,
        ..NwchemOutputLimits::default()
    };
    assert!(parse_nwchem_output_with_limits(LOG, &one_frame).is_err());
}
