use chematic_mol::{write_adf_atoms, write_molpro_geometry, write_openbabel_adf};

#[test]
fn open_babel_jaguar_roundtrip_drops_molecular_state_in_this_probe() {
    let input = include_str!("data/jaguar-chematic-oxygen-anion.jin");
    let original = chematic_mol::parse_jaguar_input(input).unwrap();
    assert_eq!((original.charge, original.multiplicity), (-1, 2));
    assert_eq!(chematic_mol::write_jaguar_input(&original).unwrap(), input);

    // Open Babel 3.2.1 converted the input through -ijin -ojin. Its output
    // omitted both state keywords; Jaguar's default state is neutral singlet.
    let rewritten = include_str!("data/jaguar-openbabel-oxygen-anion.jin");
    assert!(!rewritten.to_ascii_lowercase().contains("molchg"));
    assert!(!rewritten.to_ascii_lowercase().contains("multip"));
    let parsed = chematic_mol::parse_jaguar_input(rewritten).unwrap();
    assert_eq!((parsed.charge, parsed.multiplicity), (0, 1));
    assert_eq!(parsed.atoms, original.atoms);
    let xyz =
        chematic_mol::parse_xyz(include_str!("data/jaguar-openbabel-oxygen-anion.xyz")).unwrap();
    assert_eq!(xyz.atoms.len(), 1);
    assert_eq!(xyz.atoms[0].element.atomic_number(), 8);
    assert_eq!(
        [xyz.atoms[0].x, xyz.atoms[0].y, xyz.atoms[0].z],
        [1.0, 2.0, 3.0]
    );
}

#[test]
fn writes_water_and_rejects_invalid_coordinates() {
    let atoms = [(8, [0.0, 0.0, 0.0]), (1, [0.96, 0.0, 0.0])];
    assert_eq!(
        write_adf_atoms(&atoms).unwrap(),
        "Atoms\n  O 0 0 0\n  H 0.96 0 0\nEnd\n"
    );
    assert_eq!(
        write_molpro_geometry(&atoms).unwrap(),
        "geomtyp=xyz\nangstrom\ngeometry={\n2\nCartesian geometry\nO 0 0 0\nH 0.96 0 0\n}\n"
    );
    assert!(
        write_openbabel_adf(&atoms, 0, 1)
            .unwrap()
            .contains("CHARGE 0 0")
    );
    assert!(write_openbabel_adf(&atoms, 0, 0).is_err());
    assert!(write_adf_atoms(&[(0, [0.0; 3])]).is_err());
    assert!(write_molpro_geometry(&[(1, [f64::INFINITY, 0.0, 0.0])]).is_err());
}

#[test]
fn molpro_xyz_writer_retains_pubchem_atom_order_and_coordinates() {
    // Public PUG REST 3D records; the emitted geometry uses the documented
    // GEOMTYP=XYZ, ANGSTROM and XYZ atom-count/title layout.
    for (source, external) in [
        (
            include_str!("data/pubchem-cid702-3d.json"),
            include_str!("data/molpro-openbabel-cid702.xyz"),
        ),
        (
            include_str!("data/pubchem-cid2519-3d.json"),
            include_str!("data/molpro-openbabel-cid2519.xyz"),
        ),
    ] {
        let compound = chematic_mol::parse_pubchem_json(source).unwrap().remove(0);
        let atoms: Vec<_> = compound
            .atoms
            .iter()
            .zip(&compound.conformers[0].positions)
            .map(|(atom, position)| (atom.atomic_number.unwrap(), *position))
            .collect();
        let output = write_molpro_geometry(&atoms).unwrap();
        let xyz = output
            .strip_prefix("geomtyp=xyz\nangstrom\ngeometry={\n")
            .unwrap()
            .strip_suffix("}\n")
            .unwrap();
        let frame = chematic_mol::parse_xyz(xyz).unwrap();
        assert_eq!(frame.atoms.len(), atoms.len());
        for (written, (number, position)) in frame.atoms.iter().zip(&atoms) {
            assert_eq!(written.element.atomic_number(), *number);
            assert_eq!([written.x, written.y, written.z], *position);
        }
        let obabel = chematic_mol::parse_xyz(external).unwrap();
        assert_eq!(obabel.atoms.len(), atoms.len());
        for (written, (number, position)) in obabel.atoms.iter().zip(&atoms) {
            assert_eq!(written.element.atomic_number(), *number);
            for (actual, expected) in [written.x, written.y, written.z].iter().zip(position) {
                assert!((actual - expected).abs() < 0.000006);
            }
        }
    }
}

#[test]
fn pubchem_writer_preserves_source_and_refuses_noncoordinate_edits() {
    let input = r#"{\"PC_Compounds\":[{\"id\":{\"id\":{\"cid\":123}},\"atoms\":{\"aid\":[2,1],\"element\":[8,1]},\"coords\":[{\"type\":[1],\"aid\":[1,2],\"conformers\":[{\"x\":[1,2],\"y\":[3,4]}]}],\"props\":[{\"value\":\"preserve me\"}]}]}"# .replace("\\\"", "\"");
    let mut compound = chematic_mol::parse_pubchem_json(&input).unwrap().remove(0);
    compound.conformers[0].positions[0] = [9.0, 7.0, 0.0];
    let output = chematic_mol::write_pubchem_json(&[compound.clone()]).unwrap();
    let decoded: serde_json::Value = serde_json::from_str(&output).unwrap();
    assert_eq!(
        decoded["PC_Compounds"][0]["coords"][0]["conformers"][0]["x"],
        serde_json::json!([1.0, 9.0])
    );
    assert_eq!(
        decoded["PC_Compounds"][0]["props"][0]["value"],
        "preserve me"
    );
    compound.atoms[0].charge = 1;
    assert!(chematic_mol::write_pubchem_json(&[compound]).is_err());
}

#[test]
fn pubchem_writer_accepts_absent_conformer_list() {
    let input = r#"{"atoms":{"aid":[1],"element":[8]},"coords":[{"type":[1],"aid":[1]}]}"#;
    let compound = chematic_mol::parse_pubchem_json(input).unwrap().remove(0);
    assert!(
        chematic_mol::write_pubchem_json(&[compound]).is_ok(),
        "{:?}",
        chematic_mol::write_pubchem_json(&[chematic_mol::parse_pubchem_json(input)
            .unwrap()
            .remove(0)])
    );
}

#[test]
fn jaguar_sections_roundtrip_and_reject_unknown_controls() {
    let input = chematic_mol::JaguarInput {
        title: None,
        atom_labels: None,
        charge: 0,
        multiplicity: 1,
        atoms: vec![
            chematic_mol::JaguarAtom {
                atomic_number: 8,
                position: [0., 0., 0.],
            },
            chematic_mol::JaguarAtom {
                atomic_number: 1,
                position: [0.96, 0., 0.],
            },
            chematic_mol::JaguarAtom {
                atomic_number: 1,
                position: [-0.24, 0.93, 0.],
            },
        ],
    };
    let text = chematic_mol::write_jaguar_input(&input).unwrap();
    assert_eq!(chematic_mol::parse_jaguar_input(&text).unwrap(), input);
    assert!(chematic_mol::parse_jaguar_input(&text.replace("iunit=1", "iunit=0")).is_err());
}

#[test]
fn jaguar_rejects_duplicate_keywords_and_constraints() {
    let input = chematic_mol::JaguarInput {
        title: None,
        atom_labels: None,
        charge: 0,
        multiplicity: 1,
        atoms: vec![chematic_mol::JaguarAtom {
            atomic_number: 8,
            position: [0., 0., 0.],
        }],
    };
    let text = chematic_mol::write_jaguar_input(&input).unwrap();
    assert!(
        chematic_mol::parse_jaguar_input(&text.replace("molchg=0", "molchg=0 MOLCHG=1")).is_err()
    );
    assert!(chematic_mol::parse_jaguar_input(&text.replace("O1", "O1#")).is_err());
    assert!(
        chematic_mol::parse_jaguar_input(&text.replace("O1 0 0 0", "O1 0 0 0 # constraint"))
            .is_err()
    );
    assert!(chematic_mol::parse_jaguar_input(&format!("# comment\n{text}")).is_ok());
}

#[test]
fn reads_and_preserves_open_babel_jaguar_title() {
    let text = "water\n\n&gen\n&\n&zmat\n  O1      0.0000000     0.0000000     0.0000000\n  H2      0.9600000     0.0000000     0.0000000\n  H3     -0.2400000     0.9300000     0.0000000\n&\n";
    let input = chematic_mol::parse_jaguar_input(text).unwrap();
    assert_eq!(input.title.as_deref(), Some("water"));
    assert_eq!(
        chematic_mol::parse_jaguar_input(&chematic_mol::write_jaguar_input(&input).unwrap())
            .unwrap(),
        input
    );
    assert!(chematic_mol::parse_jaguar_input(&format!("water\nsecond title\n{text}")).is_err());
    let mut bad = input;
    bad.title = Some("title\n&zmat".into());
    assert!(chematic_mol::write_jaguar_input(&bad).is_err());
}

#[test]
fn jaguar_preserves_noncanonical_atom_labels() {
    let input = "water\n&gen\n&\n&zmat\nO9 0 0 0\nH7 0.96 0 0\nH4 -0.24 0.93 0\n&\n";
    let mut record = chematic_mol::parse_jaguar_input(input).unwrap();
    assert_eq!(
        record.atom_labels.as_deref(),
        Some(["O9".into(), "H7".into(), "H4".into()].as_slice())
    );
    let output = chematic_mol::write_jaguar_input(&record).unwrap();
    assert_eq!(chematic_mol::parse_jaguar_input(&output).unwrap(), record);
    record.atom_labels.as_mut().unwrap()[1] = "O7".into();
    assert!(chematic_mol::write_jaguar_input(&record).is_err());
    record.atom_labels.as_mut().unwrap()[1] = "H4".into();
    assert!(chematic_mol::write_jaguar_input(&record).is_err());
}

#[test]
fn jaguar_labels_resolve_whole_case_insensitive_element_symbol() {
    let input = "chlorine\n&gen\nmultip=2\n&\n&zmat\nCL1 0 0 0\n&\n";
    let record = chematic_mol::parse_jaguar_input(input).unwrap();
    assert_eq!(record.atoms[0].atomic_number, 17);
    assert_eq!(
        record.atom_labels.as_deref(),
        Some(["CL1".into()].as_slice())
    );
    assert_eq!(
        chematic_mol::parse_jaguar_input(&chematic_mol::write_jaguar_input(&record).unwrap())
            .unwrap(),
        record
    );
    for label in ["Cfoo1", "C1foo", "Xx1", "1C"] {
        assert!(chematic_mol::parse_jaguar_input(&input.replace("CL1", label)).is_err());
    }
}
