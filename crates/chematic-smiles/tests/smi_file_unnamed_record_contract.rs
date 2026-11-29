use chematic_smiles::{parse, write_smi_file};

#[test]
fn unnamed_records_omit_the_tab() {
    let mol = parse("CO").unwrap();
    assert_eq!(write_smi_file(&[(mol, "")]), "CO\n");
}
