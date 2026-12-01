use chematic_mol::{MdffAtom, MdffRecord, parse_mdff, write_mdff};

#[test]
fn mdff_round_trip_cartesian_and_fractional() {
    let record = MdffRecord {
        title: "water".into(),
        cell: [[10., 0., 0.], [0., 10., 0.], [0., 0., 10.]],
        types: vec![8, 1, 8],
        fractional: false,
        atoms: vec![
            MdffAtom {
                type_index: 0,
                position: [0., 0., 0.],
            },
            MdffAtom {
                type_index: 1,
                position: [1., 0., 0.],
            },
            MdffAtom {
                type_index: 2,
                position: [2., 0., 0.],
            },
        ],
    };
    let text = write_mdff(&record).unwrap();
    assert_eq!(parse_mdff(&text).unwrap(), record, "{}", text);
    let mut fractional = record.clone();
    fractional.fractional = true;
    assert_eq!(
        parse_mdff(&write_mdff(&fractional).unwrap()).unwrap(),
        fractional
    );
    assert!(parse_mdff(&text.replace("Cartesian", "Unknown")).is_err());
}
