use chematic_chem::substruct_edit::ReplaceSubstructsError;

#[test]
fn replace_substructs_error_displays_its_message() {
    let error = ReplaceSubstructsError("query has no atoms".to_string());
    assert_eq!(error.to_string(), "query has no atoms");
    let boxed: Box<dyn std::error::Error> = Box::new(error);
    assert_eq!(boxed.to_string(), "query has no atoms");
}
