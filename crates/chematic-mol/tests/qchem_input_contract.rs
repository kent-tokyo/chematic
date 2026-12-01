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
        rem: vec!["INPUT_BOHR=TRUE".into()],
    };
    assert!(write_qchem_input(&input).is_err());
    input.rem = vec!["input_bohr TRUE".into()];
    assert!(write_qchem_input(&input).is_err());
    input.rem = vec!["method hf\n$end".into()];
    assert!(write_qchem_input(&input).is_err());
    input.rem = vec!["method hf # comment".into()];
    assert!(write_qchem_input(&input).is_err());
    input.rem = vec!["method hf".into()];
    assert!(write_qchem_input(&input).unwrap().contains("method hf\n"));
}
