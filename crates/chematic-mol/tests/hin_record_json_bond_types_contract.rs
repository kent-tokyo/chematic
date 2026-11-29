//! `HinRecord::to_json` reports each HIN bond type with its source letter.
use chematic_mol::parse_hin_record;

#[test]
fn single_double_and_triple_bonds_keep_their_hin_letters_in_json() {
    let source = "mol 1 \"chain\"\n\
        atom 1 C1 C ** - 0 0 0 0 1 2 s\n\
        atom 2 C2 C ** - 0 1.5 0 0 2 1 s 3 d\n\
        atom 3 C3 C ** - 0 2.8 0 0 2 2 d 4 t\n\
        atom 4 N1 N ** - 0 4.0 0 0 1 3 t\n\
        endmol 1\n";
    let record = parse_hin_record(source).unwrap();
    let json = record.to_json();
    let types: Vec<&str> = json["bonds"]
        .as_array()
        .unwrap()
        .iter()
        .map(|bond| bond["bond_type"].as_str().unwrap())
        .collect();
    assert_eq!(types, ["s", "d", "t"]);
}
