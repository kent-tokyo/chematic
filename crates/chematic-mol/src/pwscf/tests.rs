use super::*;

const RELAX: &str = "\
     Program PWSCF v.7.3 starts on  1Jan2026 at 10: 0: 0

     lattice parameter (alat)  =      12.0000  a.u.
     number of atoms/cell      =            2
     celldm(1)=  12.000000  celldm(2)=   0.000000  celldm(3)=   0.000000

     crystal axes: (cart. coord. in units of alat)
               a(1) = (   1.000000   0.000000   0.000000 )
               a(2) = (   0.000000   1.000000   0.000000 )
               a(3) = (   0.000000   0.000000   1.000000 )

     site n.     atom                  positions (alat units)
         1           C   tau(   1) = (   0.1880000   0.0000000   0.0000000  )
         2           O1  tau(   2) = (   0.0000000   0.0000000   0.0000000  )

!    total energy              =     -43.09625738 Ry

     Forces acting on atoms (cartesian axes, Ry/au):

     atom    1 type  2   force =    -0.21576369    0.00000000    0.00000000
     atom    2 type  1   force =     0.21576369    0.00000000    0.00000000

          total   stress  (Ry/bohr**3)                   (kbar)     P=       -1.00
  -0.00001000   0.00000000   0.00000000           -1.00        0.00        0.00
   0.00000000  -0.00001000   0.00000000            0.00       -1.00        0.00
   0.00000000   0.00000000  -0.00001000            0.00        0.00       -1.00

CELL_PARAMETERS (alat= 12.00000000)
   1.010000000   0.000000000   0.000000000
   0.000000000   1.000000000   0.000000000
   0.000000000   0.000000000   1.000000000

ATOMIC_POSITIONS (crystal)
C             0.5000000000        0.0000000000        0.0000000000
O1            0.0000000000        0.0000000000        0.0000000000    0   0   0

!    total energy              =     -43.10000000 Ry
!!   total energy              =     -43.20000000 Ry

     Final energy   =     -43.2000000000 Ry
Begin final coordinates
ATOMIC_POSITIONS (angstrom)
C             1.0000000000        0.0000000000        0.0000000000
O1            0.0000000000        0.0000000000        0.0000000000
End final coordinates

     JOB DONE.
";

#[test]
fn reads_every_configuration_and_its_results() {
    let out = parse_pwscf_output(RELAX).unwrap();
    assert_eq!(out.runs.len(), 1);
    let run = &out.runs[0];
    assert_eq!(run.version.as_deref(), Some("v.7.3"));
    assert_eq!(run.alat_bohr, 12.0);
    assert!(run.job_done);
    assert_eq!(run.final_energy_ry, Some(-43.2));
    let sources: Vec<_> = run.frames.iter().map(|f| f.source).collect();
    assert_eq!(
        sources,
        [
            PwscfFrameSource::Header,
            PwscfFrameSource::Step,
            PwscfFrameSource::Final
        ]
    );
    let alat = 12.0 * PWSCF_BOHR_ANGSTROM;
    let first = &run.frames[0];
    assert_eq!(first.labels, ["C", "O1"]);
    assert_eq!(first.elements, [Element::C, Element::O]);
    assert!((first.positions[0][0] - 0.188 * alat).abs() < 1e-12);
    assert_eq!(first.energy_ry, Some(-43.09625738));
    assert_eq!(first.forces.as_ref().unwrap()[1], [0.21576369, 0.0, 0.0]);
    assert_eq!(first.stress.unwrap()[2][2], -0.00001);
    assert!(first.has_results());
    // Crystal coordinates use the new cell; the last total energy wins.
    let step = &run.frames[1];
    assert!((step.cell[0][0] - 1.01 * alat).abs() < 1e-12);
    assert!((step.positions[0][0] - 0.505 * alat).abs() < 1e-12);
    assert_eq!(step.energy_ry, Some(-43.2));
    let last = &run.frames[2];
    assert_eq!(last.positions[0], [1.0, 0.0, 0.0]);
    assert_eq!(last.cell, step.cell);
    assert!(!last.has_results());
    let json = out.to_json();
    assert_eq!(json["runs"][0]["frames"][2]["source"], "final");
    assert_eq!(json["runs"][0]["frames"][0]["atomic_numbers"][1], 8);
}

#[test]
fn labels_map_to_elements() {
    for (label, symbol) in [
        ("Fe1", "Fe"),
        ("O_up", "O"),
        ("Hx", "H"),
        ("SI", "Si"),
        ("Co2", "Co"),
    ] {
        assert_eq!(
            pwscf_label_element(label).unwrap().symbol(),
            symbol,
            "{label}"
        );
    }
    assert_eq!(pwscf_label_element("1X"), None);
}

#[test]
fn refuses_malformed_input() {
    assert!(
        parse_pwscf_output("hello\n")
            .unwrap_err()
            .message
            .contains("no 'Program PWSCF'")
    );
    let cut = RELAX.split("     site n.").next().unwrap();
    assert!(
        parse_pwscf_output(cut)
            .unwrap_err()
            .message
            .contains("no atomic positions")
    );
    let bad = RELAX.replace("-43.09625738 Ry", "********** Ry");
    let err = parse_pwscf_output(&bad).unwrap_err();
    assert_eq!(err.line, 16);
    let unknown = RELAX.replace("O1  tau", "Q1  tau");
    assert!(
        parse_pwscf_output(&unknown)
            .unwrap_err()
            .message
            .contains("'Q1'")
    );
    let short = RELAX.replace(
        "C             0.5000000000        0.0000000000        0.0000000000\n",
        "C             0.5\n",
    );
    assert!(parse_pwscf_output(&short).is_err());
    let limits = PwscfLimits {
        max_frames: 2,
        ..PwscfLimits::default()
    };
    assert!(parse_pwscf_output_with_limits(RELAX, &limits).is_err());
    let sg = RELAX.replace(
        "ATOMIC_POSITIONS (crystal)",
        "ATOMIC_POSITIONS (crystal_sg)",
    );
    assert!(parse_pwscf_output(&sg).is_err());
}

#[test]
fn cell_units_and_enthalpy() {
    for (card, scale) in [
        ("CELL_PARAMETERS (bohr)", PWSCF_BOHR_ANGSTROM),
        ("CELL_PARAMETERS (angstrom)", 1.0),
        ("CELL_PARAMETERS (alat)", 12.0 * PWSCF_BOHR_ANGSTROM),
    ] {
        let text = RELAX.replace("CELL_PARAMETERS (alat= 12.00000000)", card);
        let out = parse_pwscf_output(&text).unwrap();
        assert!(
            (out.runs[0].frames[1].cell[0][0] - 1.01 * scale).abs() < 1e-12,
            "{card}"
        );
    }
    let text = RELAX.replace("ATOMIC_POSITIONS (angstrom)", "ATOMIC_POSITIONS (bohr)");
    let out = parse_pwscf_output(&text).unwrap();
    assert!((out.runs[0].frames[2].positions[0][0] - PWSCF_BOHR_ANGSTROM).abs() < 1e-12);
    let text = RELAX.replace("ATOMIC_POSITIONS (angstrom)", "ATOMIC_POSITIONS (alat)");
    let out = parse_pwscf_output(&text).unwrap();
    assert!((out.runs[0].frames[2].positions[0][0] - 12.0 * PWSCF_BOHR_ANGSTROM).abs() < 1e-12);
    let text = RELAX.replace("     Final energy   =", "     Final enthalpy =");
    assert_eq!(
        parse_pwscf_output(&text).unwrap().runs[0].final_enthalpy_ry,
        Some(-43.2)
    );
    let two = format!("{RELAX}{RELAX}");
    assert_eq!(parse_pwscf_output(&two).unwrap().runs.len(), 2);
}

#[test]
fn block_errors_name_the_line() {
    let err = parse_pwscf_output("hello\n").unwrap_err();
    assert_eq!(err.to_string(), "pw.x output: no 'Program PWSCF' run found");
    let cases = [
        ("CELL_PARAMETERS (alat= 12.00000000)", "CELL_PARAMETERS"),
        ("ATOMIC_POSITIONS (crystal)", "ATOMIC_POSITIONS"),
        (
            "     atom    2 type  1   force =     0.21576369",
            "     bad",
        ),
        (
            "   0.00000000   0.00000000  -0.00001000            0.00        0.00       -1.00",
            "1 2 3",
        ),
        (
            "number of atoms/cell      =            2",
            "number of atoms/cell      =            0",
        ),
        (
            "number of atoms/cell      =            2",
            "number of atoms/cell      =            x",
        ),
        ("     celldm(1)=  12.000000", "     celldm(1)=  abc"),
        (
            "     lattice parameter (alat)  =      12.0000  a.u.\n",
            "     Program PWSCF v.7.3 starts\n",
        ),
    ];
    for (from, to) in cases {
        let text = RELAX.replacen(from, to, 1);
        let err = parse_pwscf_output(&text).unwrap_err();
        assert!(err.line > 0, "{to}: {err}");
        assert!(err.to_string().starts_with("pw.x output line"));
    }
    let no_axes = RELAX.replace("     crystal axes:", "     axes:");
    assert!(
        parse_pwscf_output(&no_axes)
            .unwrap_err()
            .message
            .contains("crystal axes")
    );
    let cut = &RELAX[..RELAX.find("   0.000000000   1.000000000").unwrap()];
    assert!(
        parse_pwscf_output(cut)
            .unwrap_err()
            .message
            .contains("end of file")
    );
    let limits = PwscfLimits {
        max_input_bytes: 10,
        ..PwscfLimits::default()
    };
    assert!(parse_pwscf_output_with_limits(RELAX, &limits).is_err());
}
