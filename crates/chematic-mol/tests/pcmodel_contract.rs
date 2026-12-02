use chematic_mol::{parse_pcmodel, write_pcmodel};

#[test]
fn openbabel_ethanol_coordinates_and_bonds_match_pubchem() {
    let doc = parse_pcmodel(include_str!("data/pcmodel-openbabel-ethanol.pcm")).unwrap();
    let reference: serde_json::Value =
        serde_json::from_str(include_str!("data/pubchem-cid702-3d.json")).unwrap();
    let c = &reference["PC_Compounds"][0];
    let xyz = &c["coords"][0]["conformers"][0];
    let mut expected = vec![Vec::<(u32, u32)>::new(); 9];
    for i in 0..c["bonds"]["aid1"].as_array().unwrap().len() {
        let a = c["bonds"]["aid1"][i].as_u64().unwrap() as u32;
        let b = c["bonds"]["aid2"][i].as_u64().unwrap() as u32;
        let o = c["bonds"]["order"][i].as_u64().unwrap() as u32;
        expected[a as usize - 1].push((b, o));
        expected[b as usize - 1].push((a, o));
    }
    assert_eq!(doc.title, "702");
    assert_eq!(doc.atoms.len(), 9);
    assert_eq!(doc.atoms[0].atom_type, 6);
    assert!((doc.atoms[0].partial_charge - -0.395277).abs() < 1e-12);
    for (i, a) in doc.atoms.iter().enumerate() {
        for (j, axis) in ["x", "y", "z"].iter().enumerate() {
            assert!((a.position[j] - xyz[axis][i].as_f64().unwrap()).abs() < 1e-6);
        }
        let mut actual: Vec<_> = a.bonds.iter().map(|b| (b.atom, b.order)).collect();
        actual.sort();
        expected[i].sort();
        assert_eq!(actual, expected[i]);
    }
    assert_eq!(parse_pcmodel(&write_pcmodel(&doc).unwrap()).unwrap(), doc);
}

#[test]
fn pcmodel_roundtrip_bonds_charge_and_validation() {
    for input in [
        include_str!("data/pcmodel-openbabel-ethene.pcm"),
        include_str!("data/pcmodel-openbabel-benzene.pcm"),
        include_str!("data/pcmodel-openbabel-ammonium.pcm"),
    ] {
        let doc = parse_pcmodel(input).unwrap();
        assert_eq!(parse_pcmodel(&write_pcmodel(&doc).unwrap()).unwrap(), doc);
    }
    let ethene = parse_pcmodel(include_str!("data/pcmodel-openbabel-ethene.pcm")).unwrap();
    assert_eq!(ethene.atoms[0].bonds[0].order, 2);
    let source = include_str!("data/pcmodel-openbabel-ethanol.pcm");
    for bad in [
        source.replace("ATOMTYPES 1", "ATOMTYPES 2"),
        source.replace("B 2,1 9,1", "B 2,1 99,1"),
        source.replace("AT 2,1:", "AT 1,1:"),
        source.replace(" C -0.395277", " Q -0.395277"),
        format!("{source}EXTRA\n"),
    ] {
        assert!(parse_pcmodel(&bad).is_err(), "accepted: {bad}");
    }
    assert_eq!(ethene.atoms[0].bonds[0].order, 2);
    let ammonium = parse_pcmodel(include_str!("data/pcmodel-openbabel-ammonium.pcm")).unwrap();
    assert_eq!(ammonium.atoms[0].partial_charge, 1.0);
    let mut special_bond = ethene.clone();
    special_bond.atoms[0].bonds[0].order = 9;
    assert_eq!(
        parse_pcmodel(&write_pcmodel(&special_bond).unwrap())
            .unwrap()
            .atoms[0]
            .bonds[0]
            .order,
        9
    );
    let mut doc = ethene;
    doc.atoms[0].position[0] = 1e-200;
    assert_eq!(parse_pcmodel(&write_pcmodel(&doc).unwrap()).unwrap(), doc);
}
