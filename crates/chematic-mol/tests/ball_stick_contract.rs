use chematic_mol::{parse_ball_stick, write_ball_stick};

#[test]
fn ethanol_openbabel_matches_pubchem_atoms_coordinates_and_connectivity() {
    let doc = parse_ball_stick(include_str!("data/ball-stick-openbabel-ethanol.bs")).unwrap();
    let src: serde_json::Value =
        serde_json::from_str(include_str!("data/pubchem-cid702-3d.json")).unwrap();
    let mol = &src["PC_Compounds"][0];
    let coords = &mol["coords"][0]["conformers"][0];
    let mut expected = vec![Vec::<usize>::new(); 9];
    for i in 0..mol["bonds"]["aid1"].as_array().unwrap().len() {
        let a = mol["bonds"]["aid1"][i].as_u64().unwrap() as usize;
        let b = mol["bonds"]["aid2"][i].as_u64().unwrap() as usize;
        expected[a - 1].push(b);
        expected[b - 1].push(a);
    }
    assert_eq!(doc.atoms.len(), 9);
    for (i, atom) in doc.atoms.iter().enumerate() {
        assert_eq!(
            u64::from(atom.atomic_number),
            mol["atoms"]["element"][i].as_u64().unwrap()
        );
        for (j, axis) in ["x", "y", "z"].iter().enumerate() {
            assert!((atom.position[j] - coords[axis][i].as_f64().unwrap()).abs() < 1e-6);
        }
        let mut neighbors = atom.neighbors.clone();
        neighbors.sort();
        expected[i].sort();
        assert_eq!(neighbors, expected[i]);
    }
    assert_eq!(
        parse_ball_stick(&write_ball_stick(&doc).unwrap()).unwrap(),
        doc
    );
}

#[test]
fn refuses_invalid_records_and_retains_neighbor_order() {
    let source = include_str!("data/ball-stick-openbabel-benzene.bs");
    let doc = parse_ball_stick(source).unwrap();
    assert_eq!(doc.atoms[0].neighbors, [6, 2]);
    assert_eq!(
        parse_ball_stick(&write_ball_stick(&doc).unwrap()).unwrap(),
        doc
    );
    for bad in [
        source.replace(" 6     2", " 7     2"),
        source.replace(" 6     2", " 1     2"),
        source.replace("0.0000", "NaN"),
        format!("{source}EXTRA\n"),
    ] {
        assert!(parse_ball_stick(&bad).is_err(), "accepted: {bad}");
    }
    let ethene = parse_ball_stick(include_str!("data/ball-stick-openbabel-ethene.bs")).unwrap();
    assert_eq!(ethene.atoms[0].neighbors, [2]);
    assert_eq!(
        parse_ball_stick(&write_ball_stick(&ethene).unwrap()).unwrap(),
        ethene
    );
}
