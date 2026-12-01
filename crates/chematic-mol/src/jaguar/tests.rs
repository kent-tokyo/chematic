use super::*;

const LOG: &str = "\
  |  Jaguar version 8.3, release  13                                   |
  net molecular charge:    0
  multiplicity:            1

 Input geometry:
                                   angstroms
  atom               x                 y                 z
  O1            0.0000000000      0.0000000000      0.0000000000
  H2            0.9600000000      0.0000000000      0.0000000000
  Cl3           0.0000000000      1.7000000000      0.0000000000

 SCFE: SCF energy: DFT(b3lyp)      -535.10000000000 hartrees   iterations:   7
  new geometry:
                                   angstroms
  atom               x                 y                 z
  O1            0.0000000000      0.0000000000      0.0000000000
  H2            0.9700000000      0.0000000000      0.0000000000
  Cl3           0.0000000000      1.7100000000      0.0000000000

 SCFE: SCF energy: DFT(b3lyp)      -535.20000000000 hartrees   iterations:   5
 SCFE: SCF energy: HF      -535.30000000000 hartrees   iterations:   5
 Total LMP2 Energy....... -535.40000000000
  **           Geometry optimization complete           **
  final geometry:
                                   angstroms
  atom               x                 y                 z
  O1            0.0000000000      0.0000000000      0.0000000000
  H2            0.9700000000      0.0000000000      0.0000000000
  Cl3           0.0000000000      1.7100000000      0.0000000000

 Total elapsed time:    32 seconds
";

/// `LOG` with its 1-based line `n` replaced by `text`.
fn with_line(n: usize, text: &str) -> String {
    let mut lines: Vec<&str> = LOG.lines().collect();
    lines[n - 1] = text;
    lines.join("\n") + "\n"
}

#[test]
fn reads_frames_and_energies() {
    let out = parse_jaguar_output(LOG).unwrap();
    assert_eq!(out.version.as_deref(), Some("8.3, release 13"));
    assert_eq!((out.charge, out.multiplicity), (Some(0), Some(1)));
    assert!(out.optimization_complete && out.finished);
    let sources: Vec<_> = out.frames.iter().map(|f| f.source).collect();
    assert_eq!(
        sources,
        [
            JaguarFrameSource::Input,
            JaguarFrameSource::New,
            JaguarFrameSource::Final
        ]
    );
    let f = &out.frames[0];
    assert_eq!(f.line, 5);
    assert_eq!(f.labels, ["O1", "H2", "Cl3"]);
    assert_eq!(f.elements, [Element::O, Element::H, Element::CL]);
    assert_eq!(f.energy, Some(-535.1));
    assert_eq!(out.frames[1].energy, Some(-535.2));
    assert_eq!(out.frames[2].energy, None);
    let methods: Vec<_> = out.energies.iter().map(|e| e.method.as_str()).collect();
    assert_eq!(methods, ["DFT(b3lyp)", "DFT(b3lyp)", "HF", "LMP2"]);
    assert_eq!(out.energies[3].hartree, -535.4);
    let json = out.to_json();
    assert_eq!(json["frames"][2]["source"], "final");
    assert_eq!(json["frames"][0]["atomic_numbers"][2], 17);
    let sym = LOG.replace(" Input geometry:", " Symmetrized geometry:");
    let out = parse_jaguar_output(&sym).unwrap();
    assert_eq!(out.frames[0].source, JaguarFrameSource::Symmetrized);
    assert_eq!(out.to_json()["frames"][1]["source"], "new");
    assert_eq!(
        parse_jaguar_output(&LOG.replace(" Input geometry:", " x"))
            .unwrap()
            .to_json()["frames"][0]["source"],
        "new"
    );
}

#[test]
fn refuses_malformed_input() {
    let cases = [
        (2, "  net molecular charge:    x"),
        (3, "  multiplicity:            x"),
        (6, "                                   bohrs"),
        (8, "  O1            0.0000000000      0.0000000000"),
        (8, "  Q1            0.0000000000      0.0000000000      0.0"),
        (
            8,
            "  O1            0.0000000000      0.0000000000      0.0x",
        ),
        (12, " SCFE: SCF energy: DFT(b3lyp)      -535.1x hartrees"),
        (12, " SCFE: SCF energy: -535.1 nothing"),
        (22, " Total LMP2 Energy....... nan"),
    ];
    for (line, text) in cases {
        let err = parse_jaguar_output(&with_line(line, text)).unwrap_err();
        assert_eq!(err.line, line, "{text}: {err}");
    }
    assert!(parse_jaguar_output("hello\n").is_err());
    assert!(parse_jaguar_output(&LOG[..LOG.find("  atom").unwrap()]).is_err());
    let empty = with_line(8, "").replace(
        "  H2            0.9600000000      0.0000000000      0.0000000000\n",
        "",
    );
    let err = parse_jaguar_output(&empty).unwrap_err();
    assert_eq!(err.line, 5, "{err}");
}

#[test]
fn limits_and_errors_display() {
    assert_eq!(error(0, "x").to_string(), "Jaguar output: x");
    assert_eq!(error(3, "y").to_string(), "Jaguar output line 3: y");
    for limits in [
        JaguarLimits {
            max_input_bytes: 10,
            ..JaguarLimits::default()
        },
        JaguarLimits {
            max_atoms: 4,
            ..JaguarLimits::default()
        },
        JaguarLimits {
            max_frames: 2,
            ..JaguarLimits::default()
        },
    ] {
        assert!(parse_jaguar_output_with_limits(LOG, &limits).is_err());
    }
}
