use chematic_mol::{parse_crk, write_crk};

#[test]
fn openbabel_crk_2d_and_3d_match_pubchem_graph_and_coordinates() {
    let reference: serde_json::Value =
        serde_json::from_str(include_str!("data/pubchem-cid702-3d.json")).unwrap();
    let c = &reference["PC_Compounds"][0];
    let xyz = &c["coords"][0]["conformers"][0];
    for (input, is_3d) in [
        (include_str!("data/crk-openbabel-ethanol-2d.xml"), false),
        (include_str!("data/crk-openbabel-ethanol-3d.xml"), true),
    ] {
        let doc = parse_crk(input).unwrap();
        assert_eq!(doc.is_3d, is_3d);
        assert_eq!(doc.atoms.len(), 9);
        assert_eq!(doc.bonds.len(), 8);
        for (i, atom) in doc.atoms.iter().enumerate() {
            assert_eq!(atom.id as u64, c["atoms"]["aid"][i].as_u64().unwrap());
            assert_eq!(
                u64::from(atom.atomic_number),
                c["atoms"]["element"][i].as_u64().unwrap()
            );
            for (axis, name) in ["x", "y", "z"].iter().enumerate() {
                assert!((atom.position[axis] - xyz[name][i].as_f64().unwrap()).abs() < 1e-6);
            }
        }
        for (i, bond) in doc.bonds.iter().enumerate() {
            assert_eq!(
                u64::from(bond.from),
                c["bonds"]["aid1"][i].as_u64().unwrap()
            );
            assert_eq!(u64::from(bond.to), c["bonds"]["aid2"][i].as_u64().unwrap());
            assert_eq!(bond.order, c["bonds"]["order"][i].as_f64().unwrap());
        }
        assert_eq!(parse_crk(&write_crk(&doc).unwrap()).unwrap(), doc);
    }
}

#[test]
fn aromatic_orders_and_group_charge_are_retained() {
    let benzene = parse_crk(include_str!("data/crk-openbabel-benzene.xml")).unwrap();
    assert_eq!(benzene.bonds.len(), 6);
    assert!(benzene.bonds.iter().all(|b| b.order == 1.5));
    assert_eq!(parse_crk(&write_crk(&benzene).unwrap()).unwrap(), benzene);
    let ammonium = parse_crk(include_str!("data/crk-openbabel-ammonium.xml")).unwrap();
    assert_eq!(ammonium.charge, 1);
    assert_eq!(parse_crk(&write_crk(&ammonium).unwrap()).unwrap(), ammonium);
}

#[test]
fn refuses_unknown_or_unrepresentable_content() {
    let source = include_str!("data/crk-openbabel-ethanol-3d.xml");
    for bad in [
        source.replace("Spin=\"0\"", "Spin=\"0\" Extra=\"1\""),
        source.replace("<Style>0</Style>", "<Style>0</Style><Extra>1</Extra>"),
        source.replace("<To>2</To>", "<To>99</To>"),
        source.replace("<X>-1.1712</X>", "<X>NaN</X>"),
        source.replace("ID=\"2\"", "ID=\"1\""),
    ] {
        assert!(parse_crk(&bad).is_err(), "accepted {bad}");
    }
}

#[test]
fn crk_refuses_blank_values_and_more_than_the_atom_limit() {
    let source = include_str!("data/crk-openbabel-ethanol-3d.xml");
    let blank = source.replacen("<Element>O</Element>", "<Element> </Element>", 1);
    assert_ne!(blank, source);
    assert!(parse_crk(&blank).is_err());

    let atom = "<Atom ID=\"1\"><X>0</X><Y>0</Y><Z>0</Z><Element>C</Element></Atom>";
    let many = format!(
        "<Property Type=\"ModelStructure\"><Structure3D><Group Charge=\"0\" Spin=\"0\">{}</Group></Structure3D></Property>",
        atom.repeat(100_001)
    );
    assert!(
        parse_crk(&many)
            .unwrap_err()
            .contains("atom limit exceeded")
    );
}
