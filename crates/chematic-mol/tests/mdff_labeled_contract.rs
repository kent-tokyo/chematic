use chematic_mol::{
    parse_mdff, parse_mdff_labeled, parse_mdff_labeled_with_ions, write_mdff_labeled,
    write_mdff_labeled_with_ions,
};

const SOURCE: &str = "3\ncustom\n4 0 0\n1 5 0\n0 1 6\n2\nA O1\n1 2\nCartesian\nA 1 2 3 0.1 0.2 0.3 -1 -2 -3\nO1 4 5 6 1 2 3 4 5 6\nO1 7 8 9 7 8 9 10 11 12\n";
const IONS: &str = "! A O1\nmass=1.1d0 2.2d0\n! A O1\nqch=-0.2d0 0.1d0\n";

#[test]
fn labeled_mdff_retains_custom_types_and_all_extra_values() {
    assert!(parse_mdff(SOURCE).is_err());
    let record = parse_mdff_labeled_with_ions(SOURCE, Some(IONS)).unwrap();
    assert_eq!(record.types, ["A", "O1"]);
    assert_eq!(
        record
            .atoms
            .iter()
            .map(|a| a.type_index)
            .collect::<Vec<_>>(),
        [0, 1, 1]
    );
    assert_eq!(record.atoms[0].extra_values, [0.1, 0.2, 0.3, -1., -2., -3.]);
    assert_eq!(record.masses.as_deref(), Some([1.1, 2.2].as_slice()));
    assert_eq!(record.charges.as_deref(), Some([-0.2, 0.1].as_slice()));
    assert!(write_mdff_labeled(&record).is_err());
    let (geometry, ions) = write_mdff_labeled_with_ions(&record).unwrap();
    assert_eq!(
        parse_mdff_labeled_with_ions(&geometry, ions.as_deref()).unwrap(),
        record
    );
    let no_ions = parse_mdff_labeled(SOURCE).unwrap();
    assert_eq!(
        parse_mdff_labeled(&write_mdff_labeled(&no_ions).unwrap()).unwrap(),
        no_ions
    );
}

#[test]
fn labeled_mdff_refuses_mismatches_and_unrepresented_columns() {
    assert!(parse_mdff_labeled(&SOURCE.replace("A 1 2 3", "B 1 2 3")).is_err());
    assert!(parse_mdff_labeled(&SOURCE.replace("-1 -2 -3", "-1 -2")).is_err());
    assert!(parse_mdff_labeled(&SOURCE.replace("-1 -2 -3", "-1 -2 NaN")).is_err());
    assert!(parse_mdff_labeled_with_ions(SOURCE, Some(&IONS.replace("! A O1", "! O1 A"))).is_err());
    let mut record = parse_mdff_labeled(SOURCE).unwrap();
    record.atoms[0].extra_values.pop();
    assert!(write_mdff_labeled(&record).is_err());
    record.atoms[0].extra_values.push(0.0);
    record.types[0] = "A\n1".into();
    assert!(write_mdff_labeled(&record).is_err());
}
