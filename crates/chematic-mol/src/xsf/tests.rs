use chematic_core::Element;

use super::*;

fn el(symbol: &str) -> Element {
    Element::from_symbol(symbol).unwrap()
}

const CRYSTAL: &str = "\
# NaCl primitive cell
CRYSTAL
PRIMVEC
 0.00000000000000 2.82000000000000 2.82000000000000
 2.82000000000000 0.00000000000000 2.82000000000000
 2.82000000000000 2.82000000000000 0.00000000000000
CONVVEC
 5.64 0 0
 0 5.64 0
 0 0 5.64
PRIMCOORD
 2 1
 11     0.00000000000000     0.00000000000000     0.00000000000000
 Cl     2.82000000000000     0.00000000000000     0.00000000000000
BEGIN_BLOCK_DATAGRID_3D
 density
 BEGIN_DATAGRID_3D_rho
  2 2 2
  0 0 0
  1 0 0
  0 1 0
  0 0 1
  0.1 0.2 0.3 0.4 0.5 0.6 0.7 0.8
 END_DATAGRID_3D
END_BLOCK_DATAGRID_3D
";

const ANIMATED: &str = "\
ANIMSTEPS 2
CRYSTAL
PRIMVEC 1
 3 0 0
 0 3 0
 0 0 3
PRIMCOORD 1
 1 1
 1 0.0 0.0 0.0 0.1 0.0 -0.1
PRIMVEC 2
 3.1 0 0
 0 3.1 0
 0 0 3.1
PRIMCOORD 2
 1 1
 1 0.5 0.0 0.0 0.0 0.0 0.0
";

const MOLECULE: &str = "\
ATOMS
  8     0.0  0.0  0.119262
  1     0.0  0.763239 -0.477047
  1     0.0 -0.763239 -0.477047
";

#[test]
fn reads_crystal_with_cells_species_and_blocks() {
    let record = parse_xsf(CRYSTAL).unwrap();
    assert_eq!(record.comments, [" NaCl primitive cell"]);
    assert_eq!(record.periodicity, Some(XsfPeriodicity::Crystal));
    assert_eq!(record.frames.len(), 1);
    assert_eq!(record.blocks.len(), 1);
    assert_eq!(record.blocks[0].len(), 11);
    let geometry = record.frame_geometry(0).unwrap();
    assert_eq!(geometry.elements, [el("Na"), el("Cl")]);
    assert_eq!(geometry.positions[1], [2.82, 0.0, 0.0]);
    assert_eq!(geometry.cell.unwrap()[0], [0.0, 2.82, 2.82]);
    assert_eq!(geometry.forces, None);
    assert_eq!(record.frames[0].atoms[0].position[0], "0.00000000000000");
}

#[test]
fn reads_animation_with_per_step_cells_and_forces() {
    let record = parse_xsf(ANIMATED).unwrap();
    assert_eq!(record.animsteps, Some(2));
    assert_eq!(record.frames.len(), 2);
    assert_eq!(record.frames[1].step, Some(2));
    let first = record.frame_geometry(0).unwrap();
    assert_eq!(first.forces, Some(vec![[0.1, 0.0, -0.1]]));
    assert_eq!(
        record.frame_geometry(1).unwrap().cell.unwrap()[0],
        [3.1, 0.0, 0.0]
    );
}

#[test]
fn reads_molecule_atoms() {
    let record = parse_xsf(MOLECULE).unwrap();
    assert_eq!(record.periodicity, None);
    assert_eq!(record.frames[0].coordinates, XsfCoordinates::Atoms);
    let geometry = record.frame_geometry(0).unwrap();
    assert_eq!(geometry.elements, [el("O"), el("H"), el("H")]);
    assert_eq!(geometry.cell, None);
}

#[test]
fn write_then_read_gives_the_same_record() {
    for text in [CRYSTAL, ANIMATED, MOLECULE] {
        let record = parse_xsf(text).unwrap();
        let written = write_xsf(&record).unwrap();
        assert_eq!(parse_xsf(&written).unwrap(), record, "{written}");
        let json = serde_json::to_string(&record).unwrap();
        assert_eq!(
            parse_xsf_json(&json, &XsfLimits::default()).unwrap(),
            record
        );
    }
}

#[test]
fn malformed_input_is_refused_with_lines() {
    let short = CRYSTAL.replace(" 2 1\n", " 3 1\n");
    assert_eq!(parse_xsf(&short).unwrap_err().line, 15);
    let bad = CRYSTAL.replace("Cl     2.82", "Cl     2.8x");
    assert_eq!(parse_xsf(&bad).unwrap_err().line, 14);
    let truncated = "PRIMCOORD\n 2 1\n 1 0 0 0\n";
    assert!(parse_xsf(truncated).unwrap_err().message.contains("1 of 2"));
    assert!(
        parse_xsf("FOO\n")
            .unwrap_err()
            .message
            .contains("unknown keyword")
    );
    assert!(parse_xsf("PRIMVEC 3\n 1 0 0\n 0 1 0\n 0 0 1\n").is_err());
    let open_block = "BEGIN_INFO\n x\n";
    assert!(parse_xsf(open_block).is_err());
    let nan = MOLECULE.replace("0.119262", "NaN");
    assert!(parse_xsf(&nan).is_err());
    let limits = XsfLimits {
        max_atoms: 2,
        ..XsfLimits::default()
    };
    assert!(parse_xsf_with_limits(MOLECULE, &limits).is_err());
}

#[test]
fn writer_refuses_unwritable_records() {
    let mut record = parse_xsf(MOLECULE).unwrap();
    record.frames[0].atoms[0].species = "Qq".into();
    assert!(write_xsf(&record).is_err());
    let mut record = parse_xsf(MOLECULE).unwrap();
    record.frames[0].atoms[0].position[0] = "inf".into();
    assert!(write_xsf(&record).is_err());
    let mut record = parse_xsf(CRYSTAL).unwrap();
    record.blocks[0].pop();
    assert!(write_xsf(&record).is_err());
}

#[test]
fn periodicities_and_parse_errors() {
    for (word, kind) in [
        ("MOLECULE", XsfPeriodicity::Molecule),
        ("POLYMER", XsfPeriodicity::Polymer),
        ("SLAB", XsfPeriodicity::Slab),
        ("CRYSTAL", XsfPeriodicity::Crystal),
    ] {
        assert_eq!(kind.keyword(), word);
        let text = CRYSTAL.replace("CRYSTAL\n", &format!("{word}\n\n# comment\n"));
        let record = parse_xsf(&text).unwrap();
        assert_eq!(record.periodicity, Some(kind));
        let again = parse_xsf(&write_xsf(&record).unwrap()).unwrap();
        assert_eq!(again, record);
    }
    let cases = [
        CRYSTAL.replace("CRYSTAL\n", "CRYSTAL extra\n"),
        CRYSTAL.replace("CRYSTAL\n", "CRYSTAL\nSLAB\n"),
        CRYSTAL.replace(
            "CONVVEC\n 5.64 0 0\n 0 5.64 0\n 0 0 5.64\n",
            "PRIMVEC\n 1 0 0\n 0 1 0\n 0 0 1\n",
        ),
        CRYSTAL.replace("PRIMVEC\n", "PRIMVEC 3\n"),
        CRYSTAL.replace(" 2 1\n", " 2000000000 1\n"),
        CRYSTAL.replace("END_BLOCK_DATAGRID_3D\n", ""),
        CRYSTAL.replace(" 5.64 0 0", " 1e999 0 0"),
        CRYSTAL.replace(" 5.64 0 0", " 1e-999 0 0"),
        ANIMATED.replace("ANIMSTEPS 2", "ANIMSTEPS 2000000000"),
    ];
    for text in &cases {
        let err = parse_xsf(text).unwrap_err();
        assert!(err.to_string().starts_with("xsf"), "{err}");
    }
    let limits = XsfLimits {
        max_input_bytes: 10,
        ..XsfLimits::default()
    };
    assert!(parse_xsf_with_limits(CRYSTAL, &limits).is_err());
    assert!(parse_xsf_json(CRYSTAL, &limits).is_err());
    let limits = XsfLimits {
        max_frames: 1,
        ..XsfLimits::default()
    };
    assert!(parse_xsf_with_limits(ANIMATED, &limits).is_err());
    assert!(write_xsf_with_limits_check(ANIMATED, &limits));
}

/// Whether the writer refuses `text`'s record under `limits`.
fn write_xsf_with_limits_check(text: &str, limits: &XsfLimits) -> bool {
    let record = parse_xsf(text).unwrap();
    let json = serde_json::to_string(&record).unwrap();
    parse_xsf_json(&json, limits).is_err()
}

#[test]
fn writer_refuses_more_unwritable_records() {
    let record = parse_xsf(CRYSTAL).unwrap();
    let mut bad = record.clone();
    bad.comments.push("a\nb".into());
    assert!(write_xsf(&bad).is_err());
    let mut bad = record.clone();
    bad.frames[0].primvec = bad.primvec.clone();
    assert!(write_xsf(&bad).is_err());
    let mut bad = record.clone();
    bad.frames[0].coordinates = XsfCoordinates::Primcoord { flag: "1 2".into() };
    assert!(write_xsf(&bad).is_err());
    let mut bad = record.clone();
    bad.frames[0].coordinates = XsfCoordinates::Atoms;
    bad.frames[0].atoms.clear();
    assert!(write_xsf(&bad).is_err());
    let mut bad = record.clone();
    bad.blocks.push(Vec::new());
    assert!(write_xsf(&bad).is_err());
    let mut bad = record.clone();
    bad.blocks[0].push("x\ny".into());
    assert!(write_xsf(&bad).is_err());
    let mut many = record.clone();
    many.frames[0].atoms = vec![many.frames[0].atoms[0].clone(); 3];
    let limits = XsfLimits {
        max_atoms: 2,
        ..XsfLimits::default()
    };
    let json = serde_json::to_string(&many).unwrap();
    assert!(parse_xsf_json(&json, &limits).is_err());
}

#[test]
fn keyword_and_block_refusals_name_the_cause() {
    let message = |text: &str| parse_xsf(text).unwrap_err().message;
    assert_eq!(message("CRYSTAL 1 2\n"), "unexpected text after CRYSTAL");
    assert_eq!(message("CRYSTAL 1\n"), "CRYSTAL takes no number");
    assert_eq!(
        message("CRYSTAL\nPRIMVEC\n 1 0 0\n"),
        "file ends inside a lattice vector block"
    );
    assert_eq!(
        message("CRYSTAL\nPRIMVEC\n 1 0\n"),
        "a lattice vector needs three numbers"
    );
    // Comments and blank lines inside blocks are skipped.
    let commented = CRYSTAL.replace("PRIMVEC\n", "PRIMVEC\n\n# a\n");
    let commented = commented.replace("PRIMCOORD\n 2 1\n", "PRIMCOORD\n 2 1\n# b\n");
    assert_eq!(parse_xsf(&commented).unwrap(), parse_xsf(CRYSTAL).unwrap());
    assert_eq!(
        message(&CRYSTAL.replace("PRIMCOORD\n 2 1\n", "PRIMCOORD\n 2\n")),
        "PRIMCOORD count line needs 'natoms flag'"
    );
    assert_eq!(
        message(&CRYSTAL.replace("PRIMCOORD\n 2 1\n", "PRIMCOORD\n x 1\n")),
        "invalid atom count"
    );
    // Animated CONVVEC with a step number lands on that step's cell.
    let animated = ANIMATED.replace(
        "PRIMVEC 2\n",
        "CONVVEC 2\n 3.1 0 0\n 0 3.1 0\n 0 0 3.1\nPRIMVEC 2\n",
    );
    let record = parse_xsf(&animated).unwrap();
    assert!(record.frames[1].convvec.is_some());
    let limits = XsfLimits {
        max_frames: 1,
        ..XsfLimits::default()
    };
    assert_eq!(
        parse_xsf_with_limits(&ANIMATED.replace("ANIMSTEPS 2\n", ""), &limits)
            .unwrap_err()
            .message,
        "frame limit exceeded"
    );
}
