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

#[test]
fn cml_reaction_preserves_integer_stoichiometry() {
    let input = r#"<reaction><reactantList><reactant count="2.0"><molecule><atomArray><atom id="a1" elementType="C"/></atomArray></molecule></reactant></reactantList><productList><product count="3"><molecule><atomArray><atom id="a2" elementType="O"/></atomArray></molecule></product></productList></reaction>"#;
    let doc = parse_cml_reaction(input).unwrap();
    assert_eq!(
        doc.steps[0]
            .components
            .iter()
            .map(|c| c.coefficient)
            .collect::<Vec<_>>(),
        vec![2, 3]
    );
    assert!(doc.to_reaction_smiles().is_err());
    let output = write_cml_reaction(&doc).unwrap();
    assert!(output.contains("<reactant count=\"2\">"));
    assert!(output.contains("<product count=\"3\">"));
    let reread = parse_cml_reaction(&output).unwrap();
    assert_eq!(
        reread.steps[0]
            .components
            .iter()
            .map(|c| c.coefficient)
            .collect::<Vec<_>>(),
        vec![2, 3]
    );
    for invalid in [
        "0",
        "-1",
        "1.5",
        "2.0000000000000001",
        "4294967296",
        "1e-99",
        "NaN",
        "1e999999999999999",
    ] {
        assert!(
            parse_cml_reaction(&input.replace("2.0", invalid)).is_err(),
            "accepted {invalid}"
        );
    }
    let mut bad = doc;
    bad.steps[0].components[0].coefficient = 0;
    assert!(write_cml_reaction(&bad).is_err());
}

#[test]
fn cml_reaction_refuses_unrepresented_agent_count() {
    let source = r#"<reaction><substanceList><substance><molecule><atomArray><atom id="a1" elementType="O"/></atomArray></molecule></substance></substanceList></reaction>"#;
    let mut doc = parse_cml_reaction(source).unwrap();
    doc.steps[0].components[0].coefficient = 2;
    assert!(write_cml_reaction(&doc).is_err());
    assert!(parse_cml_reaction(&source.replace("<substance>", "<substance count=\"2\">")).is_err());
}

#[test]
fn cml_reaction_reads_integer_scientific_counts_exactly() {
    let source = r#"<reaction><reactantList><reactant count="COUNT"><molecule><atomArray><atom id="a1" elementType="C"/></atomArray></molecule></reactant></reactantList></reaction>"#;
    for text in ["2e0", "20e-1", "0.2e1", ".02E+2", "+2000e-3"] {
        let record = parse_cml_reaction(&source.replace("COUNT", text)).unwrap();
        assert_eq!(record.steps[0].components[0].coefficient, 2, "{text}");
        assert_eq!(
            parse_cml_reaction(&write_cml_reaction(&record).unwrap())
                .unwrap()
                .steps[0]
                .components[0]
                .coefficient,
            2
        );
    }
    let max = parse_cml_reaction(&source.replace("COUNT", "4.294967295e9")).unwrap();
    assert_eq!(max.steps[0].components[0].coefficient, u32::MAX);
    assert!(parse_cml_reaction(&source.replace("COUNT", "4.294967296e9")).is_err());
}

#[test]
fn cml_reaction_component_direct_reference_and_count() {
    let input = r#"<cml><moleculeList><molecule id="m1"><atomArray><atom id="a1" elementType="C"/></atomArray></molecule></moleculeList><reactionList><reaction><reactantList><reactant ref="m1" count="2"/></reactantList><productList><product ref="m1"/></productList></reaction></reactionList></cml>"#;
    let doc = parse_cml_reaction(input).unwrap();
    assert_eq!(doc.steps[0].components.len(), 2);
    assert_eq!(doc.steps[0].components[0].coefficient, 2);
    assert_eq!(doc.steps[0].components[1].coefficient, 1);
    let reread = parse_cml_reaction(&write_cml_reaction(&doc).unwrap()).unwrap();
    assert_eq!(reread.steps[0].components[0].coefficient, 2);
    assert!(
        parse_cml_reaction(&input.replace(
            "ref=\"m1\" count=\"2\"/>",
            "ref=\"m1\" count=\"2\"><molecule ref=\"m1\"/></reactant>"
        ))
        .is_err()
    );
    assert!(
        parse_cml_reaction(&input.replace("ref=\"m1\" count=\"2\"", "ref=\"missing\" count=\"2\""))
            .is_err()
    );
}

#[test]
fn geometry_api_preserves_2d_3d_and_referenced_molecule_coordinates() {
    use chematic_mol::{parse_cml_reaction_geometry, write_cml_reaction_geometry};
    let input = r#"<cml><moleculeList><molecule id="m1"><atomArray>
      <atom id="a1" elementType="C" x2="1.5" y2="-2" x3="1" y3="2" z3="3"/>
      <atom id="a2" elementType="O" x2="3" y2="4" x3="5" y3="6" z3="7"/>
      </atomArray><bondArray><bond atomRefs2="a1 a2" order="1"/></bondArray></molecule></moleculeList>
      <reactionList><reaction><reactantList><reactant ref="m1"/></reactantList>
      <productList><product ref="m1"/></productList></reaction></reactionList></cml>"#;
    let doc = parse_cml_reaction_geometry(input).unwrap();
    assert_eq!(doc.geometries.len(), 2);
    assert_eq!(doc.geometries[0].component_id, "reactant-1");
    assert_eq!(doc.geometries[1].component_id, "product-1");
    assert_eq!(
        doc.geometries[0].coordinates_2d.as_ref().unwrap(),
        &vec![[1.5, -2.], [3., 4.]]
    );
    assert_eq!(
        doc.geometries[0].coordinates_3d.as_ref().unwrap(),
        &vec![[1., 2., 3.], [5., 6., 7.]]
    );
    assert!(parse_cml_reaction(input).is_err());
    let output = write_cml_reaction_geometry(&doc).unwrap();
    let reread = parse_cml_reaction_geometry(&output).unwrap();
    assert_eq!(reread.geometries, doc.geometries);
    for (before, after) in doc.reaction.steps[0]
        .components
        .iter()
        .zip(&reread.reaction.steps[0].components)
    {
        let a = chematic_smiles::parse(&before.smiles).unwrap();
        let b = chematic_smiles::parse(&after.smiles).unwrap();
        assert_eq!(a.atom_count(), b.atom_count());
        assert_eq!(a.bond_count(), b.bond_count());
        assert_eq!(
            a.atoms().map(|(_, atom)| atom.element).collect::<Vec<_>>(),
            b.atoms().map(|(_, atom)| atom.element).collect::<Vec<_>>()
        );
    }
    for bad in [
        input.replace(" y3=\"2\"", ""),
        input.replace(" x2=\"3\"", ""),
        input.replace("x3=\"1\"", "x3=\"NaN\""),
    ] {
        assert!(parse_cml_reaction_geometry(&bad).is_err());
    }
    let mut bad = doc.clone();
    bad.geometries[0].coordinates_3d.as_mut().unwrap().pop();
    assert!(write_cml_reaction_geometry(&bad).is_err());
    let mut bad = doc.clone();
    bad.geometries[0].coordinates_3d.as_mut().unwrap()[0][0] = f64::NAN;
    assert!(write_cml_reaction_geometry(&bad).is_err());
    let mut bad = doc.clone();
    bad.geometries[0].component_id = "missing".into();
    assert!(write_cml_reaction_geometry(&bad).is_err());
    let mut bad = doc.clone();
    bad.geometries.push(bad.geometries[0].clone());
    assert!(write_cml_reaction_geometry(&bad).is_err());
}
