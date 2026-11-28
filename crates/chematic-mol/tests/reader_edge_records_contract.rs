//! Reader edge records: duplicate-key-checked JSON values, MOL2 Kekule
//! errors, CONECT multiplicity, RXN block limits and PDB TER serials.
use chematic_mol::{
    Mol2KekuleError, PdbConectError, RxnFileParseLimits, RxnParseError, kekulize_mol2_record,
    parse_cjson_record, parse_pdb_conect, parse_rxn_file_with_limits, select_pdb_atoms,
};

const CJSON: &str = include_str!("../../../validation/cjson_preservation/charged.cjson");
const PDB: &str = include_str!("../../../validation/openbabel_issues/pdb-selection/rich.pdb");

#[test]
fn cjson_opaque_values_of_every_json_type_are_kept() {
    let source = CJSON.replacen(
        '{',
        r#"{"zz": {"u": 18446744073709551615, "i": -3, "f": 1.5, "s": "x\ny", "n": null, "b": true, "a": [1, "t"]},"#,
        1,
    );
    let record = parse_cjson_record(&source).unwrap();
    assert!(record.opaque_fields().iter().any(|f| f == "/zz"));
}

#[test]
fn cjson_duplicate_keys_inside_opaque_values_are_rejected() {
    let source = CJSON.replacen('{', r#"{"zz": {"k": 1, "k": 2},"#, 1);
    assert!(parse_cjson_record(&source).is_err());
}

#[test]
fn mol2_kekule_errors_have_messages() {
    let error = kekulize_mol2_record("garbage").unwrap_err();
    assert!(matches!(error, Mol2KekuleError::Parse(_)));
    assert!(error.to_string().contains("@<TRIPOS>MOLECULE"), "{error}");
    assert_eq!(
        Mol2KekuleError::Unsupported("x".into()).to_string(),
        "MOL2 Kekule profile: x"
    );
}

#[test]
fn conect_multiplicity_above_three_is_rejected() {
    let atoms = "HETATM    1  C1  LIG A   1       0.000   0.000   0.000  1.00  0.00           C\n\
                 HETATM    2  C2  LIG A   1       1.300   0.000   0.000  1.00  0.00           C\n";
    let text =
        format!("{atoms}CONECT    1    2    2    2    2\nCONECT    2    1    1    1    1\nEND\n");
    let Err(error) = parse_pdb_conect(&text) else {
        panic!("quadruple CONECT multiplicity was accepted");
    };
    assert!(
        matches!(error, PdbConectError::Multiplicity { .. }),
        "{error}"
    );
}

fn mol_block() -> &'static str {
    "
  test
  prog

  1  0  0  0  0  0  0  0  0  0999 V2000\n    0.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\nM  END\n"
}

#[test]
fn rxn_blocks_beyond_the_molecule_limit_are_rejected() {
    let text = format!("$RXN\n\n\n\n  1  0\n$MOL{}$MOL{}", mol_block(), mol_block());
    let limits = RxnFileParseLimits {
        max_molecules: 1,
        ..RxnFileParseLimits::default()
    };
    match parse_rxn_file_with_limits(&text, limits) {
        Err(RxnParseError::ResourceLimit {
            resource,
            actual,
            limit,
        }) => {
            assert_eq!((resource, actual, limit), ("molecules", 2, 1));
        }
        other => panic!("unexpected {:?}", other.map(|r| r.reactants.len())),
    }
}

#[test]
fn ter_serial_reusing_an_atom_serial_is_rejected() {
    let text =
        PDB.replacen("ATOM      5", "ATOM      3", 1)
            .replacen("ANISOU    5", "ANISOU    3", 1);
    let error = select_pdb_atoms(&text, None, false).unwrap_err();
    assert!(error.to_string().contains("TER serial collides"), "{error}");
}
