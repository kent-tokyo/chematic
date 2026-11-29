use chematic_mol::{Mol2SourceReader, Mol2StreamError};

#[test]
fn malformed_record_error_names_its_record_index() {
    let input = "@<TRIPOS>MOLECULE\nbroken\n";
    let error = Mol2SourceReader::new(input)
        .find_map(Result::err)
        .expect("malformed MOL2 record must fail");
    assert!(matches!(
        error,
        Mol2StreamError::Parse {
            record_index: 0,
            ..
        }
    ));
    assert!(error.to_string().starts_with("MOL2 record 0: "), "{error}");
}
