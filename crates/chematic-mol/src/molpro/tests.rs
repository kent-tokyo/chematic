use super::*;

const LOG: &str = "\
                                    Version 2012.1 linked 19 Sep 2013 14:11:18
 ATOMIC COORDINATES

 NR  ATOM    CHARGE       X              Y              Z

   1  O       8.00    0.000000000    0.000000000    0.000000000
   2  H1      1.00    1.889726125    0.000000000    0.000000000
   3  CL      17.00   0.000000000    3.779452250    0.000000000

 NUMBER OF ELECTRONS:      13+   12-    SPACE SYMMETRY=1    SPIN SYMMETRY: Doublet
 !UHF STATE 1.1 Energy               -535.100000000000
 !MP2 total energy                   -535.200000000000
 END OF GEOMETRY OPTIMIZATION.    TOTAL CPU:       245.0 SEC
 Current geometry (xyz format, in Angstrom)

    3
 UHF/STO-3G  ENERGY=-535.10000000
 O          0.0000000000        0.0000000000        0.0000000000
 H          1.0000000000        0.0000000000        0.0000000000
 Cl         0.0000000000        2.0000000000        0.0000000000
 Variable memory released
";

/// `LOG` with its 1-based line `n` replaced by `text`.
fn with_line(n: usize, text: &str) -> String {
    let mut lines: Vec<&str> = LOG.lines().collect();
    lines[n - 1] = text;
    lines.join("\n") + "\n"
}

#[test]
fn reads_frames_energies_charge_and_multiplicity() {
    let out = parse_molpro_output(LOG).unwrap();
    assert_eq!(out.version.as_deref(), Some("2012.1"));
    assert_eq!((out.charge, out.multiplicity), (Some(1), Some(2)));
    assert!(out.optimization_complete && out.finished);
    assert_eq!(out.frames.len(), 2);
    let f = &out.frames[0];
    assert_eq!(
        (f.source, f.line),
        (MolproFrameSource::AtomicCoordinates, 2)
    );
    assert_eq!(f.labels, ["O", "H1", "CL"]);
    assert_eq!(f.elements, [Element::O, Element::H, Element::CL]);
    assert_eq!(f.nuclear_charges, [8.0, 1.0, 17.0]);
    assert!((f.positions[1][0] - 1.889_726_125 * MOLPRO_BOHR_ANGSTROM).abs() < 1e-12);
    let g = &out.frames[1];
    assert_eq!(g.source, MolproFrameSource::CurrentGeometry);
    assert_eq!(g.energy, Some(-535.1));
    assert_eq!(g.positions[2], [0.0, 2.0, 0.0]);
    assert_eq!(out.energies[0].method, "UHF");
    assert_eq!(out.energies[0].state.as_deref(), Some("1.1"));
    assert_eq!(out.energies[1].state, None);
    let json = out.to_json();
    assert_eq!(json["frames"][0]["source"], "atomic_coordinates");
    assert_eq!(json["frames"][1]["source"], "current_geometry");
    assert_eq!(json["energies"][1]["method"], "MP2");
    let no_energy = with_line(17, " UHF/STO-3G");
    assert_eq!(
        parse_molpro_output(&no_energy).unwrap().frames[1].energy,
        None
    );
    let early = LOG.replacen(
        " NUMBER OF ELECTRONS:      13+   12-    SPACE SYMMETRY=1    SPIN SYMMETRY: Doublet\n",
        "",
        1,
    );
    let early = format!(" NUMBER OF ELECTRONS:      1+   1-\n{early}");
    assert_eq!(parse_molpro_output(&early).unwrap().charge, None);
    let terminated = LOG.replace("Variable memory released", "Molpro calculation terminated");
    assert!(parse_molpro_output(&terminated).unwrap().finished);
}

#[test]
fn refuses_malformed_input() {
    let cases = [
        (6, "   1  O       8.00    0.000000000    0.000000000"),
        (6, "   1  Qq      8.00    0.000000000    0.000000000    0.0"),
        (6, "   1  O       8.0x    0.000000000    0.000000000    0.0"),
        (10, " NUMBER OF ELECTRONS:      14    13-"),
        (11, " !UHF STATE 1.1 Energy               -535.1x"),
        (16, "    x"),
        (17, " UHF/STO-3G  ENERGY=-535.1x"),
        (18, " O          0.0000000000        0.0000000000"),
        (18, " Qq          0.0000000000        0.0000000000      0.0"),
        (18, " O          0.0000000000        0.0000000000      0.0x"),
    ];
    for (line, text) in cases {
        let err = parse_molpro_output(&with_line(line, text)).unwrap_err();
        assert_eq!(err.line, line, "{text}: {err}");
    }
    assert!(parse_molpro_output("hello\n").is_err());
    assert!(parse_molpro_output(&LOG[..LOG.find(" NR").unwrap()]).is_err());
    let empty = with_line(6, "");
    assert_eq!(parse_molpro_output(&empty).unwrap_err().line, 2);
}

#[test]
fn limits_and_errors_display() {
    assert_eq!(error(0, "x").to_string(), "Molpro output: x");
    assert_eq!(error(3, "y").to_string(), "Molpro output line 3: y");
    for limits in [
        MolproLimits {
            max_input_bytes: 10,
            ..MolproLimits::default()
        },
        MolproLimits {
            max_atoms: 2,
            ..MolproLimits::default()
        },
        MolproLimits {
            max_atoms: 4,
            ..MolproLimits::default()
        },
        MolproLimits {
            max_frames: 1,
            ..MolproLimits::default()
        },
    ] {
        assert!(parse_molpro_output_with_limits(LOG, &limits).is_err());
    }
}
