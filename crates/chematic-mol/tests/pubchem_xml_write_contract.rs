use chematic_mol::{parse_pubchem_xml, write_pubchem_xml};

#[test]
fn updates_only_selected_coordinate_text_and_reparses() {
    let source = include_str!("data/pubchem-cid702-3d.xml");
    let mut doc = parse_pubchem_xml(source).unwrap();
    assert_eq!(write_pubchem_xml(&doc).unwrap(), source);
    doc.compounds[0].conformers[0].positions[0][0] = 12.3456789012345;
    let output = write_pubchem_xml(&doc).unwrap();
    let replacement = format!(
        "<PC-Conformer_x_E>{:.17e}</PC-Conformer_x_E>",
        12.3456789012345_f64
    );
    let expected = source.replacen(
        "<PC-Conformer_x_E>-1.1712</PC-Conformer_x_E>",
        &replacement,
        1,
    );
    assert_eq!(output, expected);
    let reread = parse_pubchem_xml(&output).unwrap();
    assert_eq!(reread.compounds, doc.compounds);
    assert!(output.contains("<PC-Urn_label>Energy</PC-Urn_label>"));
}

#[test]
fn refuses_structural_dimension_and_nonfinite_changes() {
    let mut doc = parse_pubchem_xml(include_str!("data/pubchem-cid702-3d.xml")).unwrap();
    doc.compounds[0].atoms[0].atomic_number = Some(6);
    assert!(write_pubchem_xml(&doc).is_err());
    doc = parse_pubchem_xml(include_str!("data/pubchem-cid702-3d.xml")).unwrap();
    doc.compounds[0].conformers[0].coordinate_types.push(11);
    assert!(write_pubchem_xml(&doc).is_err());
    doc = parse_pubchem_xml(include_str!("data/pubchem-cid702-3d.xml")).unwrap();
    doc.compounds[0].conformers[0].positions[0][1] = f64::NAN;
    assert!(write_pubchem_xml(&doc).is_err());
    doc = parse_pubchem_xml(include_str!("data/pubchem-cid223-2d.xml")).unwrap();
    doc.compounds[0].conformers[0].positions[0][2] = 2.0;
    assert!(write_pubchem_xml(&doc).is_err());
}

#[test]
fn multiple_conformers_are_edited_independently() {
    let source = include_str!("data/pubchem-cid702-3d.xml");
    let start = source.find("<PC-Conformer>").unwrap();
    let end = source.find("</PC-Conformer>").unwrap() + "</PC-Conformer>".len();
    let doubled = source.replacen(
        "</PC-Coordinates_conformers>",
        &format!("{}\n</PC-Coordinates_conformers>", &source[start..end]),
        1,
    );
    let mut doc = parse_pubchem_xml(&doubled).unwrap();
    doc.compounds[0].conformers[1].positions[2][1] = -4.25;
    let reread = parse_pubchem_xml(&write_pubchem_xml(&doc).unwrap()).unwrap();
    assert_eq!(reread.compounds, doc.compounds);
    assert_ne!(reread.compounds[0].conformers[0].positions[2][1], -4.25);
}

#[test]
fn coordinate_ids_map_to_atom_order_even_when_reordered() {
    let source = include_str!("data/pubchem-cid702-3d.xml");
    let start = source.find("<PC-Coordinates_aid>").unwrap();
    let end = source.find("</PC-Coordinates_aid>").unwrap() + "</PC-Coordinates_aid>".len();
    let block = &source[start..end];
    let reordered = block
        .replacen(
            "<PC-Coordinates_aid_E>1</PC-Coordinates_aid_E>",
            "<PC-Coordinates_aid_E>999</PC-Coordinates_aid_E>",
            1,
        )
        .replacen(
            "<PC-Coordinates_aid_E>2</PC-Coordinates_aid_E>",
            "<PC-Coordinates_aid_E>1</PC-Coordinates_aid_E>",
            1,
        )
        .replacen(
            "<PC-Coordinates_aid_E>999</PC-Coordinates_aid_E>",
            "<PC-Coordinates_aid_E>2</PC-Coordinates_aid_E>",
            1,
        );
    let source = source.replacen(block, &reordered, 1);
    let mut doc = parse_pubchem_xml(&source).unwrap();
    assert_eq!(doc.compounds[0].conformers[0].positions[0][0], -0.0463);
    doc.compounds[0].conformers[0].positions[0][0] = 3.5;
    let output = write_pubchem_xml(&doc).unwrap();
    assert!(output.contains("<PC-Conformer_x_E>-1.1712</PC-Conformer_x_E>"));
    assert!(!output.contains("<PC-Conformer_x_E>-0.0463</PC-Conformer_x_E>"));
    assert_eq!(parse_pubchem_xml(&output).unwrap().compounds, doc.compounds);
}

#[test]
fn two_dimensional_edit_preserves_missing_z() {
    let source = include_str!("data/pubchem-cid223-2d.xml");
    let mut doc = parse_pubchem_xml(source).unwrap();
    doc.compounds[0].conformers[0].positions[0][0] = -12.5;
    let output = write_pubchem_xml(&doc).unwrap();
    assert!(!output.contains("<PC-Conformer_z>"));
    assert_eq!(parse_pubchem_xml(&output).unwrap().compounds, doc.compounds);
    doc.compounds[0].conformers[0].positions[0][2] = 1.0;
    assert!(write_pubchem_xml(&doc).is_err());
}

#[test]
fn finite_binary64_extremes_and_signed_zero_are_preserved() {
    let source = include_str!("data/pubchem-cid702-3d.xml");
    let mut doc = parse_pubchem_xml(source).unwrap();
    doc.compounds[0].conformers[0].positions[0] = [f64::from_bits(1), -0.0, f64::MAX];
    let output = write_pubchem_xml(&doc).unwrap();
    let result = parse_pubchem_xml(&output).unwrap();
    for axis in 0..3 {
        assert_eq!(
            result.compounds[0].conformers[0].positions[0][axis].to_bits(),
            doc.compounds[0].conformers[0].positions[0][axis].to_bits()
        );
    }
}

#[test]
fn multiple_compounds_can_be_edited_independently() {
    let source = include_str!("data/pubchem-cid702-3d.xml");
    let start = source.find("<PC-Compound>").unwrap();
    let end = source.find("</PC-Compound>").unwrap() + "</PC-Compound>".len();
    let combined = source.replacen(
        "</PC-Compounds>",
        &format!("{}\n</PC-Compounds>", &source[start..end]),
        1,
    );
    let mut doc = parse_pubchem_xml(&combined).unwrap();
    doc.compounds[1].conformers[0].positions[0][0] = -10.5;
    let output = write_pubchem_xml(&doc).unwrap();
    let reread = parse_pubchem_xml(&output).unwrap();
    assert_eq!(reread.compounds, doc.compounds);
    assert_eq!(reread.compounds[0].conformers[0].positions[0][0], -1.1712);
}

#[test]
fn pubchem_xml_writer_refuses_changed_compound_or_conformer_counts() {
    let source = include_str!("data/pubchem-cid24602-2d.xml");
    let mut doc = parse_pubchem_xml(source).unwrap();
    let mut extra = doc.clone();
    extra.compounds.push(extra.compounds[0].clone());
    assert!(write_pubchem_xml(&extra).is_err());
    doc.compounds[0].conformers.clear();
    assert!(write_pubchem_xml(&doc).is_err());
}
