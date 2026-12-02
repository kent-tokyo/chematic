use chematic_mol::{parse_pqs, write_pqs};

#[test]
fn openbabel_water_roundtrips_coordinates_and_title() {
    let input = include_str!("data/pqs-openbabel-water.pqs");
    let record = parse_pqs(input).unwrap();
    assert_eq!(record.title, "water");
    assert_eq!(
        record
            .atoms
            .iter()
            .map(|a| a.atomic_number)
            .collect::<Vec<_>>(),
        [8, 1, 1]
    );
    assert_eq!(record.atoms[2].position, [-0.24, 0.93, 0.0]);
    assert_eq!(parse_pqs(&write_pqs(&record).unwrap()).unwrap(), record);
}

#[test]
fn pqs_rejects_unrepresented_cards_and_invalid_values() {
    let source = include_str!("data/pqs-openbabel-water.pqs");
    for bad in [
        source.replace("GEOM=PQS", "GEOM=PQS BOHR"),
        source.replace("GEOM=PQS", "GEOM=PQS FILE=x"),
        format!("{source}SCF\n"),
        source.replace("0.960000", "NaN"),
        source.replace("H            -0.240000", "H2           -0.240000"),
    ] {
        assert!(parse_pqs(&bad).is_err(), "accepted: {bad}");
    }
    let mut record = parse_pqs(source).unwrap();
    record.atoms[0].position[0] = 1e-200;
    assert_eq!(parse_pqs(&write_pqs(&record).unwrap()).unwrap(), record);
    record.title = "broken\nGEOM=BOHR".into();
    assert!(write_pqs(&record).is_err());
}

#[test]
fn openbabel_ethanol_matches_pubchem_3d_atoms_and_positions() {
    let record = parse_pqs(include_str!("data/pqs-openbabel-ethanol.pqs")).unwrap();
    let source: serde_json::Value =
        serde_json::from_str(include_str!("data/pubchem-cid702-3d.json")).unwrap();
    let compound = &source["PC_Compounds"][0];
    let conformer = &compound["coords"][0]["conformers"][0];
    assert_eq!(record.atoms.len(), 9);
    for (i, atom) in record.atoms.iter().enumerate() {
        assert_eq!(
            u64::from(atom.atomic_number),
            compound["atoms"]["element"][i].as_u64().unwrap()
        );
        for (axis, name) in ["x", "y", "z"].iter().enumerate() {
            assert!((atom.position[axis] - conformer[name][i].as_f64().unwrap()).abs() < 1e-6);
        }
    }
    assert_eq!(parse_pqs(&write_pqs(&record).unwrap()).unwrap(), record);
}
