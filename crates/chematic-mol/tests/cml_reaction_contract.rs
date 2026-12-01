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
    let output = write_cml_reaction(&doc).unwrap();
    let again = parse_cml_reaction(&output).unwrap();
    assert_eq!(write_cml_reaction(&again).unwrap(), output);
}

#[test]
fn cml_reaction_refuses_unrepresented_coordinates_and_metadata() {
    let input = r#"<cml><reactionList><reaction><reactantList><reactant><molecule><atomArray><atom id="a1" elementType="C" x2="2" y2="1"/></atomArray></molecule></reactant></reactantList></reaction></reactionList></cml>"#;
    assert!(parse_cml_reaction(input).is_err());
}
