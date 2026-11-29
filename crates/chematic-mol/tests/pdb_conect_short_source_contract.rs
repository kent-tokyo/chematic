//! Strict PDB CONECT reading refuses a truncated CONECT source field and
//! displays wrapped atom-record errors with the atom reader's message.
use chematic_mol::{PdbConectError, parse_pdb_conect};

const TEXT: &str = include_str!("../../../validation/rdkit_issues/pdb-conect/sulfur.pdb");

#[test]
fn conect_record_without_a_full_source_field_is_invalid() {
    let text = TEXT.replace("END", "CONECT  1\nEND");
    let error = parse_pdb_conect(&text).err().unwrap();
    assert!(
        matches!(
            error,
            PdbConectError::InvalidRecord {
                field: "CONECT source",
                ..
            }
        ),
        "{error:?}"
    );
}

#[test]
fn wrapped_atom_record_errors_display_the_atom_reader_message() {
    let text = TEXT.replacen("0.000   0.000   0.000", "0.000   x.xxx   0.000", 1);
    let error = parse_pdb_conect(&text).err().unwrap();
    let PdbConectError::Atoms(inner) = &error else {
        panic!("expected an atom-record error, got {error:?}");
    };
    assert_eq!(error.to_string(), inner.to_string());
}
