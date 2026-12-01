use chematic_mol::{MdffAtom, MdffRecord, parse_mdff, write_mdff};

#[test]
fn mdff_round_trip_cartesian_and_fractional() {
    let record = MdffRecord {
        title: "water".into(),
        cell: [[10., 0., 0.], [0., 10., 0.], [0., 0., 10.]],
        types: vec![8, 1, 8],
        fractional: false,
        masses: None,
        charges: None,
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
    let mut interleaved = record;
    interleaved.atoms.swap(0, 1);
    assert!(write_mdff(&interleaved).is_err());
}

#[test]
fn mdff_companion_preserves_type_charges_and_rejects_ambiguous_output() {
    let record = MdffRecord {
        title: "water".into(),
        cell: [[10., 0., 0.], [0., 10., 0.], [0., 0., 10.]],
        types: vec![8, 1],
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
        ],
        charges: Some(vec![-0.8, 0.4]),
        masses: Some(vec![15.999, 1.008]),
    };
    assert!(write_mdff(&record).is_err());
    let (text, ions) = chematic_mol::write_mdff_with_ions(&record).unwrap();
    let parsed = chematic_mol::parse_mdff_with_ions(&text, ions.as_deref()).unwrap();
    assert_eq!(parsed, record);
    assert!(chematic_mol::parse_mdff_with_ions(&text, Some("! O H\nqch = 0\n")).is_err());
    assert!(chematic_mol::parse_mdff_with_ions(&text, Some("! O H\nqch = NaN 0.4\n")).is_err());
}
