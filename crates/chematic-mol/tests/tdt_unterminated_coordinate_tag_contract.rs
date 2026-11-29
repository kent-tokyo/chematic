use chematic_mol::{TdtError, TdtReaderOptions, TdtRecordReader};

#[test]
fn coordinate_tag_without_opening_bracket_is_unterminated() {
    let input = "$SMI<CCO>\n2D\n|\n";
    let mut reader = TdtRecordReader::new(input.as_bytes(), TdtReaderOptions::default());
    match reader.next() {
        Some(Err(TdtError::UnterminatedTag { tag_name, .. })) => assert_eq!(tag_name, "2D"),
        other => panic!(
            "expected unterminated 2D tag, got {:?}",
            other.map(|r| r.is_ok())
        ),
    }
}
