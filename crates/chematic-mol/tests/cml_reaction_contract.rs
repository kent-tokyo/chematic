use chematic_mol::{parse_cml_reaction, write_cml_reaction};

#[test]
fn cml_reaction_inline_and_references() {
    let input = r#"<cml xmlns="http://www.xml-cml.org/schema"><moleculeList>
    <molecule id="m0"><atomArray><atom id="a1" elementType="C"/></atomArray></molecule>
    <molecule id="m1"><atomArray><atom id="b1" elementType="O"/></atomArray></molecule>
    </moleculeList><reactionList><reaction><reactantList><reactant><molecule ref="m0"/></reactant></reactantList>
    <productList><product><molecule ref="m1"/></product></productList></reaction></reactionList></cml>"#;
    let doc = parse_cml_reaction(input).unwrap();
    assert_eq!(doc.steps[0].components.len(), 2);
    assert_eq!(doc.steps[0].components[0].smiles, "C");
    let output = write_cml_reaction(&doc).unwrap();
    let again = parse_cml_reaction(&output).unwrap();
    assert_eq!(write_cml_reaction(&again).unwrap(), output);
}

#[test]
fn cml_reaction_refuses_unrepresented_coordinates_and_metadata() {
    let input = r#"<cml><reactionList><reaction><reactantList><reactant><molecule><atomArray><atom id="a1" elementType="C" x2="2" y2="1"/></atomArray></molecule></reactant></reactantList></reaction></reactionList></cml>"#;
    assert!(parse_cml_reaction(input).is_err());
}

#[test]
fn cml_reaction_rejects_unsupported_and_reordered_content() {
    let duplicate = r#"<cml><moleculeList><molecule id="m1"><atomArray><atom id="a1" elementType="C"/></atomArray></molecule></moleculeList><reactionList><reaction><reactantList><reactant><molecule ref="m1"/></reactant><reactant><molecule ref="m1"/></reactant></reactantList></reaction></reactionList></cml>"#;
    assert_eq!(
        parse_cml_reaction(duplicate).unwrap().steps[0]
            .components
            .len(),
        2
    );
    let mut doc = parse_cml_reaction(r#"<cml><reactionList><reaction><reactantList><reactant><molecule><atomArray><atom id="a1" elementType="C"/></atomArray></molecule></reactant></reactantList><productList><product><molecule><atomArray><atom id="b1" elementType="O"/></atomArray></molecule></product></productList></reaction></reactionList></cml>"#).unwrap();
    doc.steps[0].components.reverse();
    assert!(write_cml_reaction(&doc).is_err());
    doc.steps[0].components.reverse();
    doc.steps[0].components[0].id = "custom".into();
    assert!(write_cml_reaction(&doc).is_err());
}

#[test]
fn cml_reaction_accepts_external_namespace_prefix_and_rejects_extra_data() {
    let text = r#"<cml:cml xmlns:cml="http://www.xml-cml.org/schema"><cml:reactionList><cml:reaction><cml:reactantList><cml:reactant><cml:molecule><cml:atomArray><cml:atom id="a1" elementType="C"/></cml:atomArray></cml:molecule></cml:reactant></cml:reactantList></cml:reaction></cml:reactionList></cml:cml>"#;
    assert!(parse_cml_reaction(text).is_ok());
    assert!(
        parse_cml_reaction(&text.replace(
            "elementType=\"C\"",
            "elementType=\"C\" x3=\"1\" y3=\"2\" z3=\"3\""
        ))
        .is_err()
    );
}

#[test]
fn cml_reaction_can_reuse_molecule_reference_in_multiple_roles() {
    let input = r#"<cml><moleculeList><molecule id="m1"><atomArray><atom id="a1" elementType="O"/></atomArray></molecule></moleculeList><reactionList><reaction><reactantList><reactant><molecule ref="m1"/></reactant></reactantList><productList><product><molecule ref="m1"/></product></productList></reaction></reactionList></cml>"#;
    let doc = parse_cml_reaction(input).unwrap();
    assert_eq!(doc.steps[0].components.len(), 2);
    assert!(parse_cml_reaction(&write_cml_reaction(&doc).unwrap()).is_ok());
}

#[test]
fn cml_reaction_rejects_unrepresented_nested_content() {
    let input = r#"<cml><reactionList><reaction><reactantList><reactant><molecule><atomArray><atom id="a1" elementType="C"/></atomArray></molecule></reactant></reactantList></reaction></reactionList></cml>"#;
    for changed in [
        input.replace("<atom id=", "unexpected<atom id="),
        input.replace(
            "elementType=\"C\"/>",
            "elementType=\"C\"><label>lost</label></atom>",
        ),
        input.replace("<atomArray>", "<atomArray xmlns=\"urn:other\">"),
        input.replace("<molecule><atomArray>", "<molecule>unexpected<atomArray>"),
    ] {
        assert!(parse_cml_reaction(&changed).is_err(), "accepted: {changed}");
    }
    let references = r#"<cml><moleculeList><molecule id="m1"><atomArray><atom id="a1" elementType="C"/></atomArray></molecule></moleculeList><reactionList><reaction><reactantList><reactant><molecule ref="m1">unexpected</molecule></reactant></reactantList></reaction></reactionList></cml>"#;
    assert!(parse_cml_reaction(references).is_err());
}

#[test]
fn cml_reaction_writer_refuses_lost_stereochemistry_and_maps() {
    let source = r#"<cml><reactionList><reaction><reactantList><reactant><molecule><atomArray><atom id="a1" elementType="C"/></atomArray></molecule></reactant></reactantList></reaction></reactionList></cml>"#;
    let mut doc = parse_cml_reaction(source).unwrap();
    for smiles in ["[C@H](F)(Cl)Br", "F/C=C/F", "[CH3:1]"] {
        doc.steps[0].components[0].smiles = smiles.into();
        assert!(write_cml_reaction(&doc).is_err(), "accepted: {smiles}");
    }
}

#[test]
fn cml_reaction_accepts_standalone_reaction_and_reaction_list() {
    let reaction = r#"<reaction xmlns="http://www.xml-cml.org/schema"><reactantList><reactant><molecule><atomArray><atom id="a1" elementType="C"/></atomArray></molecule></reactant></reactantList><productList><product><molecule><atomArray><atom id="a2" elementType="O"/></atomArray></molecule></product></productList></reaction>"#;
    let expected = parse_cml_reaction(reaction).unwrap();
    assert_eq!(expected.steps[0].components.len(), 2);
    let wrapped = format!("<reactionList>{reaction}</reactionList>");
    assert_eq!(parse_cml_reaction(&wrapped).unwrap(), expected);
    assert_eq!(
        parse_cml_reaction(&write_cml_reaction(&expected).unwrap())
            .unwrap()
            .steps[0]
            .components
            .len(),
        2
    );
    assert!(parse_cml_reaction("<reactionList><reaction/><reaction/></reactionList>").is_err());
    assert!(
        parse_cml_reaction(&reaction.replace("http://www.xml-cml.org/schema", "urn:other"))
            .is_err()
    );
    assert!(
        parse_cml_reaction(
            &reaction.replace("<reaction xmlns=", "<reaction extra=\"lost\" xmlns=")
        )
        .is_err()
    );
}
