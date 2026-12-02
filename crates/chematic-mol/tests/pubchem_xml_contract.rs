use chematic_mol::{parse_pubchem_json, parse_pubchem_xml};

#[test]
fn pubchem_xml_ethanol_matches_frozen_json_structure() {
    let xml = include_str!("data/pubchem-cid702-3d.xml");
    let parsed = parse_pubchem_xml(xml).unwrap();
    assert_eq!(parsed.source_xml, xml);
    assert_eq!(parsed.compounds.len(), 1);
    let actual = &parsed.compounds[0];
    let expected = parse_pubchem_json(include_str!("data/pubchem-cid702-3d.json")).unwrap();
    assert_eq!(actual.cid, Some(702));
    assert_eq!(actual.atoms, expected[0].atoms);
    assert_eq!(actual.bonds, expected[0].bonds);
    assert_eq!(
        actual.conformers[0].positions,
        expected[0].conformers[0].positions
    );
    assert_eq!(actual.conformers[0].two_d, expected[0].conformers[0].two_d);
    assert_eq!(actual.conformers[0].coordinate_types, [2, 5, 10]);
}

#[test]
fn pubchem_xml_retains_charges_isotopes_and_2d() {
    let ammonium = parse_pubchem_xml(include_str!("data/pubchem-cid223-2d.xml")).unwrap();
    let c = &ammonium.compounds[0];
    assert_eq!(c.cid, Some(223));
    assert_eq!(c.total_charge, Some(1));
    assert_eq!(c.atoms[0].charge, 1);
    assert!(c.conformers[0].two_d);
    let water = parse_pubchem_xml(include_str!("data/pubchem-cid24602-2d.xml")).unwrap();
    assert_eq!(
        water.compounds[0]
            .atoms
            .iter()
            .filter(|a| a.isotope == Some(2))
            .count(),
        2
    );
}

#[test]
fn pubchem_xml_refuses_ambiguous_or_malformed_structures() {
    let source = include_str!("data/pubchem-cid702-3d.xml");
    for (index, bad) in [
        source.replace(
            "<PC-Atoms_aid_E>2</PC-Atoms_aid_E>",
            "<PC-Atoms_aid_E>1</PC-Atoms_aid_E>",
        ),
        source.replace(
            "<PC-Bonds_aid2_E>2</PC-Bonds_aid2_E>",
            "<PC-Bonds_aid2_E>999</PC-Bonds_aid2_E>",
        ),
        source.replace(
            "<PC-CoordinateType value=\"threed\">2",
            "<PC-CoordinateType value=\"threed\">1",
        ),
        source
            .replace("<PC-Conformer_z>", "<PC-Conformer_z_other>")
            .replace("</PC-Conformer_z>", "</PC-Conformer_z_other>"),
    ]
    .into_iter()
    .enumerate()
    {
        assert!(
            parse_pubchem_xml(&bad).is_err(),
            "accepted malformed XML case {index}"
        );
    }
}

#[test]
fn pubchem_xml_caffeine_matches_json_structure() {
    let doc = parse_pubchem_xml(include_str!("data/pubchem-cid2519-3d.xml")).unwrap();
    let expected = parse_pubchem_json(include_str!("data/pubchem-cid2519-3d.json")).unwrap();
    assert_eq!(doc.compounds[0].atoms, expected[0].atoms);
    assert_eq!(doc.compounds[0].bonds, expected[0].bonds);
    assert_eq!(
        doc.compounds[0].conformers[0].positions,
        expected[0].conformers[0].positions
    );
}

#[test]
fn refuses_mixed_namespace_and_unknown_array_elements() {
    let source = include_str!("data/pubchem-cid702-3d.xml");
    let mixed = source.replace(
        "<PC-Atoms_aid_E>1</PC-Atoms_aid_E>",
        "<PC-Atoms_aid_E xmlns=\"urn:other\">1</PC-Atoms_aid_E>",
    );
    assert!(parse_pubchem_xml(&mixed).is_err());
    let unknown = source.replace("<PC-Atoms_aid_E>1</PC-Atoms_aid_E>", "<extra>1</extra>");
    assert!(parse_pubchem_xml(&unknown).is_err());
}

#[test]
fn multiple_compounds_and_conformers_preserve_order_and_types() {
    let source = include_str!("data/pubchem-cid702-3d.xml");
    let start = source.find("<PC-Conformer>").unwrap();
    let end = source.find("</PC-Conformer>").unwrap() + "</PC-Conformer>".len();
    let doubled = source.replacen(
        "</PC-Coordinates_conformers>",
        &format!("{}\n</PC-Coordinates_conformers>", &source[start..end]),
        1,
    );
    let start = doubled.find("<PC-Compound>").unwrap();
    let end = doubled.find("</PC-Compound>").unwrap() + "</PC-Compound>".len();
    let combined = doubled.replacen(
        "</PC-Compounds>",
        &format!("{}\n</PC-Compounds>", &doubled[start..end]),
        1,
    );
    let doc = parse_pubchem_xml(&combined).unwrap();
    assert_eq!(doc.compounds.len(), 2);
    for compound in doc.compounds {
        assert_eq!(compound.conformers.len(), 2);
        assert_eq!(
            compound.conformers[0].positions,
            compound.conformers[1].positions
        );
        assert_eq!(compound.conformers[1].coordinate_types, [2, 5, 10]);
    }
}

#[test]
fn rejects_underflow_and_conflicting_coordinate_units() {
    let source = include_str!("data/pubchem-cid702-3d.xml");
    let tiny = source.replace(
        "<PC-Conformer_x_E>-1.1712</PC-Conformer_x_E>",
        "<PC-Conformer_x_E>1e-9999</PC-Conformer_x_E>",
    );
    assert!(parse_pubchem_xml(&tiny).is_err());
    let conflict = source.replace(
        "<PC-CoordinateType value=\"computed\">5</PC-CoordinateType>",
        "<PC-CoordinateType value=\"units-nanometers\">11</PC-CoordinateType>",
    );
    assert!(parse_pubchem_xml(&conflict).is_err());
}

#[test]
fn pubchem_xml_refuses_malformed_document_variants() {
    let water = include_str!("data/pubchem-cid24602-2d.xml");
    let variants = [
        water.replace(
            r#"<PC-CoordinateType value="twod">1</PC-CoordinateType>"#,
            "",
        ),
        water.replace(
            "<PC-Coordinates_aid_E>2</PC-Coordinates_aid_E>",
            "<PC-Coordinates_aid_E>1</PC-Coordinates_aid_E>",
        ),
        water.replace(
            "<PC-AtomInt_aid>3</PC-AtomInt_aid>",
            "<PC-AtomInt_aid>2</PC-AtomInt_aid>",
        ),
        water.replace(
            "<PC-Conformer_x_E>2.5369</PC-Conformer_x_E>",
            "<PC-Conformer_x_E>1e999</PC-Conformer_x_E>",
        ),
        water.replace(
            "<PC-Atoms_aid_E>3</PC-Atoms_aid_E>",
            "<PC-Atoms_aid_E>2</PC-Atoms_aid_E>",
        ),
        water.replace(
            r#"<PC-Element value="o">8</PC-Element>"#,
            r#"<PC-Element value="o" extra="1">8</PC-Element>"#,
        ),
        water.replace("<PC-Compound>", "<PC-Other/><PC-Compound>"),
        water.replace(
            "<PC-Atoms_aid_E>1</PC-Atoms_aid_E>",
            "<PC-Atoms_aid_E>0</PC-Atoms_aid_E>",
        ),
        water.replace(
            "<PC-Atoms_aid_E>1</PC-Atoms_aid_E>",
            r#"<PC-Atoms_aid_E value="one">1</PC-Atoms_aid_E>"#,
        ),
        r#"<PC-Compound xmlns="http://www.ncbi.nlm.nih.gov"/>"#.to_owned(),
        r#"<PC-Compounds xmlns="http://www.ncbi.nlm.nih.gov"/>"#.to_owned(),
    ];
    for (index, input) in variants.iter().enumerate() {
        assert!(parse_pubchem_xml(input).is_err(), "variant {index}");
    }
    let oversized = " ".repeat(16 * 1024 * 1024 + 1);
    assert!(parse_pubchem_xml(&oversized).is_err());
}

#[test]
fn pubchem_xml_reads_compounds_without_coordinates() {
    let water = include_str!("data/pubchem-cid24602-2d.xml");
    let start = water.find("    <PC-Compound_coords>").unwrap();
    let end = water.find("</PC-Compound_coords>").unwrap() + "</PC-Compound_coords>\n".len();
    let bare = format!("{}{}", &water[..start], &water[end..]);
    let parsed = parse_pubchem_xml(&bare).unwrap();
    assert!(parsed.compounds[0].conformers.is_empty());
    assert_eq!(parsed.compounds[0].atoms.len(), 3);
}
