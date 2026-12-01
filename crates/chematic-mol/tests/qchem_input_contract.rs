use chematic_mol::{QchemAtom, QchemInput, write_qchem_input};

#[test]
fn writes_cartesian_atoms_and_rem_in_order() {
    let input = QchemInput {
        charge: 0,
        multiplicity: 1,
        atoms: vec![
            QchemAtom {
                atomic_number: 8,
                position: [0.0, 0.0, 0.0],
            },
            QchemAtom {
                atomic_number: 1,
                position: [0.96, 0.0, 0.0],
            },
            QchemAtom {
                atomic_number: 1,
                position: [-0.24, 0.93, 0.0],
            },
        ],
        comment: None,
        rem: vec!["method hf".into(), "basis sto-3g".into()],
    };
    assert_eq!(
        write_qchem_input(&input).unwrap(),
        "$molecule\n0 1\n8 0 0 0\n1 0.96 0 0\n1 -0.24 0.93 0\n$end\n\n$rem\nmethod hf\nbasis sto-3g\n$end\n"
    );
    let mut invalid = input;
    invalid.rem.push("$end".into());
    assert!(write_qchem_input(&invalid).is_err());
}

#[test]
fn rejects_rem_unit_override_and_section_breakout() {
    let mut input = QchemInput {
        charge: 0,
        multiplicity: 1,
        atoms: vec![QchemAtom {
            atomic_number: 1,
            position: [0.0; 3],
        }],
        comment: None,
        rem: vec!["INPUT_BOHR=TRUE".into()],
    };
    assert!(write_qchem_input(&input).is_err());
    input.rem = vec!["input_bohr TRUE".into()];
    assert!(write_qchem_input(&input).is_err());
    input.rem = vec!["INPUT_BOHR,TRUE".into()];
    assert!(write_qchem_input(&input).is_err());
    input.rem = vec!["method hf\n$end".into()];
    assert!(write_qchem_input(&input).is_err());
    input.rem = vec!["method hf # comment".into()];
    assert!(write_qchem_input(&input).is_err());
    input.rem = vec!["method hf".into()];
    assert!(write_qchem_input(&input).unwrap().contains("method hf\n"));
}

#[test]
fn reads_open_babel_qchem_comments_and_cartesian_symbols() {
    let text = "$comment\nwater sample\n$end\n\n$molecule\n0 1\nO 0 0 0\nH 0.96 0 0\nH -0.24 0.93D0 0\n$end\n\n$rem\nmethod hf\nbasis sto-3g\n$end\n";
    let record = chematic_mol::parse_qchem_input(text).unwrap();
    assert_eq!(record.comment, Some(vec!["water sample".into()]));
    assert_eq!(record.atoms[0].atomic_number, 8);
    assert_eq!(record.atoms[2].position, [-0.24, 0.93, 0.0]);
    assert_eq!(
        chematic_mol::parse_qchem_input(&write_qchem_input(&record).unwrap()).unwrap(),
        record
    );
    assert!(
        chematic_mol::parse_qchem_input(&text.replace("method hf", "INPUT_BOHR true")).is_err()
    );
    assert!(chematic_mol::parse_qchem_input(&format!("{text}$basis\n$end\n")).is_err());
    assert!(chematic_mol::parse_qchem_input(&text.replace("H 0.96 0 0", "H 0.96 0")).is_err());
    assert!(chematic_mol::parse_qchem_input(&text.replace("H 0.96 0 0", "H NaN 0 0")).is_err());
    assert!(chematic_mol::parse_qchem_input(&format!("{text}$rem\n$end\n")).is_err());
}

#[test]
fn reads_cartesian_comma_and_equals_separators() {
    let input = "$molecule\n0,1\n8=0.0, 0.0, -0.212195\nH,1.370265,0,0.848778\nH,-1.370265,0,0.848778\n$end\n$rem\nmethod,hf\n$end\n";
    let record = chematic_mol::parse_qchem_input(input).unwrap();
    assert_eq!((record.charge, record.multiplicity), (0, 1));
    assert_eq!(record.atoms[0].atomic_number, 8);
    assert_eq!(record.atoms[1].position, [1.370265, 0.0, 0.848778]);
    assert_eq!(record.atoms[2].position, [-1.370265, 0.0, 0.848778]);
    assert_eq!(
        chematic_mol::parse_qchem_input(&write_qchem_input(&record).unwrap()).unwrap(),
        record
    );
    assert!(chematic_mol::parse_qchem_input(&input.replace("0,1", "0,1,2")).is_err());
}

#[test]
fn qchem_element_symbols_are_case_insensitive() {
    let input = "$molecule\n0 2\nCL 0 0 0\n$end\n$rem\nmethod hf\n$end\n";
    for symbol in ["CL", "cl", "Cl", "cL"] {
        let record = chematic_mol::parse_qchem_input(&input.replace("CL", symbol)).unwrap();
        assert_eq!(record.atoms[0].atomic_number, 17, "{symbol}");
        assert_eq!(
            chematic_mol::parse_qchem_input(&write_qchem_input(&record).unwrap()).unwrap(),
            record
        );
    }
    for symbol in ["Cfoo", "Xx", "0", "é"] {
        assert!(
            chematic_mol::parse_qchem_input(&input.replace("CL", symbol)).is_err(),
            "{symbol}"
        );
    }
}

#[test]
fn accepts_explicit_angstrom_bohr_false_without_unit_ambiguity() {
    let source = "$molecule\n0 1\nO 0 0 0\nH 0.96 0 0\nH -0.24 0.93 0\n$end\n$rem\nINPUT_BOHR=VALUE\nmethod hf\n$end\n";
    for value in ["FALSE", "false", "0"] {
        let record = chematic_mol::parse_qchem_input(&source.replace("VALUE", value)).unwrap();
        assert_eq!(record.atoms[1].position, [0.96, 0.0, 0.0]);
        assert_eq!(
            chematic_mol::parse_qchem_input(&write_qchem_input(&record).unwrap()).unwrap(),
            record
        );
    }
    for value in ["TRUE", "1", "yes", "false true", ""] {
        assert!(
            chematic_mol::parse_qchem_input(&source.replace("VALUE", value)).is_err(),
            "accepted {value}"
        );
    }
    let duplicate = source
        .replace("method hf", "INPUT_BOHR TRUE")
        .replace("VALUE", "FALSE");
    assert!(chematic_mol::parse_qchem_input(&duplicate).is_err());
}

#[test]
fn reads_open_babel_qchem_generated_from_pubchem_3d_records() {
    // Open Babel 3.2.1: obabel -ipcjson <fixture> -oqcin.
    for (cid, pubchem, qchem) in [
        (
            702,
            include_str!("data/pubchem-cid702-3d.json"),
            include_str!("data/qchem-openbabel-cid702.in"),
        ),
        (
            2519,
            include_str!("data/pubchem-cid2519-3d.json"),
            include_str!("data/qchem-openbabel-cid2519.in"),
        ),
    ] {
        let source = chematic_mol::parse_pubchem_json(pubchem).unwrap().remove(0);
        let record = chematic_mol::parse_qchem_input(qchem).unwrap();
        assert_eq!(source.cid, Some(cid));
        assert_eq!(record.comment.as_ref().unwrap(), &[cid.to_string()]);
        assert_eq!((record.charge, record.multiplicity), (0, 1));
        let mut expected: Vec<_> = source
            .atoms
            .iter()
            .zip(&source.conformers[0].positions)
            .map(|(atom, position)| (atom.atomic_number.unwrap(), *position))
            .collect();
        assert_eq!(expected.len(), record.atoms.len());
        for atom in &record.atoms {
            let index = expected
                .iter()
                .position(|entry| *entry == (atom.atomic_number, atom.position))
                .expect("Open Babel output differs from source atom/coordinates");
            expected.swap_remove(index);
        }
        assert!(expected.is_empty());
        assert_eq!(
            chematic_mol::parse_qchem_input(&write_qchem_input(&record).unwrap()).unwrap(),
            record
        );
    }
}
