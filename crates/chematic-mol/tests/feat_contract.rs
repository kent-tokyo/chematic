use chematic_mol::{parse_feat, write_feat};

#[test]
fn openbabel_feat_ethanol_matches_pubchem_xyz() {
    let doc = parse_feat(include_str!("data/feat-openbabel-ethanol.feat")).unwrap();
    let json: serde_json::Value =
        serde_json::from_str(include_str!("data/pubchem-cid702-3d.json")).unwrap();
    let c = &json["PC_Compounds"][0];
    let xyz = &c["coords"][0]["conformers"][0];
    assert_eq!(doc.title, "702");
    assert_eq!(doc.atoms.len(), 9);
    for (i, a) in doc.atoms.iter().enumerate() {
        assert_eq!(
            u64::from(a.atomic_number),
            c["atoms"]["element"][i].as_u64().unwrap()
        );
        for (j, axis) in ["x", "y", "z"].iter().enumerate() {
            assert!((a.position[j] - xyz[axis][i].as_f64().unwrap()).abs() < 1e-6);
        }
    }
    assert_eq!(parse_feat(&write_feat(&doc).unwrap()).unwrap(), doc);
    let water = parse_feat(include_str!("data/feat-openbabel-water.feat")).unwrap();
    assert_eq!(water.atoms.len(), 3);
    assert_eq!(parse_feat(&write_feat(&water).unwrap()).unwrap(), water);
}

#[test]
fn feat_rejects_extra_columns_frames_and_nonfinite_values() {
    let source = include_str!("data/feat-openbabel-water.feat");
    for bad in [
        format!("{source}{source}"),
        source.replace("O   ", "O extra "),
        source.replace("0.96000", "NaN"),
        source.replacen("3\n", "4\n", 1),
    ] {
        assert!(parse_feat(&bad).is_err(), "accepted {bad}");
    }
    let mut doc = parse_feat(source).unwrap();
    doc.atoms[0].position[0] = 1e-200;
    doc.title = "water = H2O".into();
    assert_eq!(parse_feat(&write_feat(&doc).unwrap()).unwrap(), doc);
}
