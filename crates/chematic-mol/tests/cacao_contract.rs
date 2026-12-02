use chematic_mol::{parse_cacao, write_cacao};

#[test]
fn openbabel_ethanol_matches_pubchem_coordinates() {
    let doc = parse_cacao(include_str!("data/cacao-openbabel-ethanol.caccrt")).unwrap();
    let reference: serde_json::Value =
        serde_json::from_str(include_str!("data/pubchem-cid702-3d.json")).unwrap();
    let molecule = &reference["PC_Compounds"][0];
    let xyz = &molecule["coords"][0]["conformers"][0];
    assert_eq!(doc.title, "702");
    assert_eq!(doc.cell, [1.0, 1.0, 1.0, 90.0, 90.0, 90.0]);
    assert_eq!(doc.atoms.len(), 9);
    for (i, atom) in doc.atoms.iter().enumerate() {
        assert_eq!(
            u64::from(atom.atomic_number),
            molecule["atoms"]["element"][i].as_u64().unwrap()
        );
        for (j, axis) in ["x", "y", "z"].iter().enumerate() {
            assert!((atom.position[j] - xyz[axis][i].as_f64().unwrap()).abs() < 1e-6);
        }
    }
    assert_eq!(parse_cacao(&write_cacao(&doc).unwrap()).unwrap(), doc);
}

#[test]
fn cacao_preserves_cell_and_rejects_unsupported_content() {
    let input = include_str!("data/cacao-openbabel-ethanol.caccrt");
    let mut doc = parse_cacao(input).unwrap();
    doc.cell = [5.5, 6.0, 7.0, 75.0, 85.0, 100.0];
    doc.atoms[0].position[0] = 1e-200;
    assert_eq!(parse_cacao(&write_cacao(&doc).unwrap()).unwrap(), doc);
    for bad in [
        input.replace("DIST  0  0  0", "DIST 1 0 0"),
        input.replace("DIST", "FRACTIONAL"),
        input.replace("CELL 1.", "CELL NaN"),
        format!("{input}BOND 1 2\n"),
        input.replace("0.2997", "NaN"),
    ] {
        assert!(parse_cacao(&bad).is_err(), "accepted: {bad}");
    }
}
