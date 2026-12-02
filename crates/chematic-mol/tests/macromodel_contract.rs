use chematic_mol::{parse_macromodel, write_macromodel};

#[test]
fn openbabel_ethanol_positions_and_connections_match_pubchem() {
    let doc = parse_macromodel(include_str!("data/macromodel-openbabel-ethanol.mmd")).unwrap();
    let src: serde_json::Value =
        serde_json::from_str(include_str!("data/pubchem-cid702-3d.json")).unwrap();
    let mol = &src["PC_Compounds"][0];
    let coords = &mol["coords"][0]["conformers"][0];
    let mut expected = vec![Vec::<u32>::new(); 9];
    for i in 0..mol["bonds"]["aid1"].as_array().unwrap().len() {
        let a = mol["bonds"]["aid1"][i].as_u64().unwrap() as u32;
        let b = mol["bonds"]["aid2"][i].as_u64().unwrap() as u32;
        expected[a as usize - 1].push(b);
        expected[b as usize - 1].push(a);
    }
    assert_eq!(doc.atoms.len(), 9);
    assert_eq!(doc.atoms[0].atom_type, 16);
    assert!((doc.atoms[0].partial_charge - -0.39528).abs() < 1e-8);
    for (i, atom) in doc.atoms.iter().enumerate() {
        for (j, axis) in ["x", "y", "z"].iter().enumerate() {
            assert!((atom.position[j] - coords[axis][i].as_f64().unwrap()).abs() < 1e-6);
        }
        let mut neighbors: Vec<_> = atom
            .connections
            .iter()
            .filter(|c| c.atom > 0)
            .map(|c| {
                assert_eq!(c.order, 1);
                c.atom
            })
            .collect();
        neighbors.sort();
        expected[i].sort();
        assert_eq!(neighbors, expected[i]);
    }
    assert_eq!(
        write_macromodel(&doc).unwrap(),
        include_str!("data/macromodel-openbabel-ethanol.mmd")
    );
    assert_eq!(
        parse_macromodel(&write_macromodel(&doc).unwrap()).unwrap(),
        doc
    );
}

#[test]
fn rejects_invalid_slots_and_unrepresentable_precision() {
    let source = include_str!("data/macromodel-openbabel-ethanol.mmd");
    let doc = parse_macromodel(source).unwrap();
    let mut wrong = doc.clone();
    wrong.atoms[0].connections[0].atom = 10;
    assert!(write_macromodel(&wrong).is_err());
    wrong = doc.clone();
    wrong.atoms[0].connections[0].atom = 0;
    assert!(write_macromodel(&wrong).is_err());
    wrong = doc.clone();
    wrong.atoms[0].partial_charge = f64::NAN;
    assert!(write_macromodel(&wrong).is_err());
    wrong = doc.clone();
    wrong.header_rest = "bad".into();
    assert!(write_macromodel(&wrong).is_err());
    wrong = doc.clone();
    wrong.atoms[0].connections[0].order = 10;
    assert!(write_macromodel(&wrong).is_err());
    wrong = doc;
    wrong.atoms[0].position[0] = 1e-200;
    assert!(write_macromodel(&wrong).is_err());
    assert!(parse_macromodel(&format!("{source}EXTRA\n")).is_err());
}

#[test]
fn openbabel_bond_orders_and_charged_atom_data_roundtrip() {
    let ethene = parse_macromodel(include_str!("data/macromodel-openbabel-ethene.mmd")).unwrap();
    assert_eq!(ethene.atoms[0].connections[0].order, 2);
    let benzene = parse_macromodel(include_str!("data/macromodel-openbabel-benzene.mmd")).unwrap();
    assert!(
        benzene
            .atoms
            .iter()
            .flat_map(|a| a.connections.iter())
            .any(|c| c.order == 2)
    );
    let charged = parse_macromodel(include_str!("data/macromodel-openbabel-ammonium.mmd")).unwrap();
    assert_eq!(charged.atoms[0].partial_charge, 1.0);
    for doc in [ethene, benzene, charged] {
        assert_eq!(
            parse_macromodel(&write_macromodel(&doc).unwrap()).unwrap(),
            doc
        );
    }
}
