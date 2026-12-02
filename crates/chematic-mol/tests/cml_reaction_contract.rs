use chematic_mol::{parse_cml_reaction, write_cml_reaction};

#[test]
fn cml_reaction_and_rxn_exchange_preserves_roles_and_graphs() {
    let cml = r#"<cml><moleculeList><molecule id="ethanol"><atomArray><atom id="a1" elementType="C"/><atom id="a2" elementType="C"/><atom id="a3" elementType="O"/></atomArray><bondArray><bond atomRefs2="a1 a2" order="1"/><bond atomRefs2="a2 a3" order="1"/></bondArray></molecule><molecule id="oxygen"><atomArray><atom id="b1" elementType="O"/></atomArray></molecule></moleculeList><reactionList><reaction><reactantList><reactant><molecule ref="ethanol"/></reactant><reactant><molecule ref="oxygen"/></reactant></reactantList><productList><product><molecule ref="ethanol"/></product></productList></reaction></reactionList></cml>"#;
    let original = parse_cml_reaction(cml).unwrap();
    let rxn = chematic_mol::write_rxn_document(&original).unwrap();
    let mut from_rxn = chematic_mol::parse_rxn_document(&rxn).unwrap();
    assert!(write_cml_reaction(&from_rxn).is_err());
    from_rxn.steps[0].origin = chematic_rxn::ContentOrigin::Authored;
    for component in &mut from_rxn.steps[0].components {
        component.origin = chematic_rxn::ContentOrigin::Authored;
    }
    let output = write_cml_reaction(&from_rxn).unwrap();
    let result = parse_cml_reaction(&output).unwrap();
    let fields = |doc: &chematic_rxn::ReactionDocument| {
        doc.steps[0]
            .components
            .iter()
            .map(|c| (c.role, c.smiles.clone(), c.coefficient))
            .collect::<Vec<_>>()
    };
    assert_eq!(fields(&from_rxn), fields(&original));
    assert_eq!(
        result.steps[0]
            .components
            .iter()
            .map(|c| c.smiles.as_str())
            .collect::<Vec<_>>(),
        ["[CH3][CH2][OH]", "[OH2]", "[CH3][CH2][OH]"]
    );
    assert_eq!(
        result.steps[0]
            .components
            .iter()
            .map(|c| (&c.role, c.coefficient))
            .collect::<Vec<_>>(),
        original.steps[0]
            .components
            .iter()
            .map(|c| (&c.role, c.coefficient))
            .collect::<Vec<_>>()
    );
}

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
fn cml_reaction_rejects_missing_elements_and_extra_bond_references() {
    let source = r#"<reaction><reactantList><reactant><molecule><atomArray><atom id="a1" elementType="C"/><atom id="a2" elementType="O"/><atom id="a3" elementType="N"/></atomArray><bondArray><bond atomRefs2="a1 a2" order="1"/></bondArray></molecule></reactant></reactantList></reaction>"#;
    let missing_element = source.replace(" elementType=\"C\"", "");
    let extra_reference = source.replace("a1 a2\"", "a1 a2 a3\"");
    for invalid in [&missing_element, &extra_reference] {
        assert!(parse_cml_reaction(invalid).is_err());
        assert!(chematic_mol::parse_cml_reaction_geometry(invalid).is_err());
    }
    assert!(parse_cml_reaction(source).is_ok());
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

#[test]
fn open_babel_molecules_keep_pubchem_coordinates_through_reaction_smiles_order() {
    use chematic_mol::{parse_cml_reaction_geometry, write_cml_reaction_geometry};
    for (pubchem, cml) in [
        (
            include_str!("data/pubchem-cid702-3d.json"),
            include_str!("data/cml-reaction-openbabel-cid702.xml"),
        ),
        (
            include_str!("data/pubchem-cid2519-3d.json"),
            include_str!("data/cml-reaction-openbabel-cid2519.xml"),
        ),
    ] {
        let source = chematic_mol::parse_pubchem_json(pubchem).unwrap().remove(0);
        let doc = parse_cml_reaction_geometry(cml).unwrap();
        let component = &doc.reaction.steps[0].components[0];
        let molecule = chematic_smiles::parse(&component.smiles).unwrap();
        let coordinates = doc.geometries[0].coordinates_3d.as_ref().unwrap();
        let mut expected: Vec<_> = source
            .atoms
            .iter()
            .zip(&source.conformers[0].positions)
            .map(|(a, p)| (a.aid, a.atomic_number.unwrap(), *p))
            .collect();
        let mut mapped_aids = Vec::new();
        assert_eq!(molecule.atom_count(), expected.len());
        assert_eq!(coordinates.len(), expected.len());
        for ((_, atom), position) in molecule.atoms().zip(coordinates) {
            let index = expected
                .iter()
                .position(|(_, number, pos)| {
                    *number == atom.element.atomic_number() && pos == position
                })
                .expect("element and position were not preserved together");
            mapped_aids.push(expected.swap_remove(index).0);
        }
        assert!(expected.is_empty());
        let mut source_bonds: Vec<_> = source
            .bonds
            .iter()
            .map(|bond| {
                (
                    bond.aid1.min(bond.aid2),
                    bond.aid1.max(bond.aid2),
                    bond.order,
                )
            })
            .collect();
        let mut actual_bonds: Vec<_> = molecule
            .bonds()
            .map(|(_, bond)| {
                let a = mapped_aids[bond.atom1.0 as usize];
                let b = mapped_aids[bond.atom2.0 as usize];
                (a.min(b), a.max(b), bond.order.order_value().unwrap() as u32)
            })
            .collect();
        source_bonds.sort_unstable();
        actual_bonds.sort_unstable();
        assert_eq!(actual_bonds, source_bonds);
        let reread =
            parse_cml_reaction_geometry(&write_cml_reaction_geometry(&doc).unwrap()).unwrap();
        assert_eq!(reread.geometries, doc.geometries);
    }
}

#[test]
fn reads_direct_molecules_and_open_babel_mechanism_wrapper() {
    use chematic_mol::{parse_cml_reaction_geometry, write_cml_reaction_geometry};
    let input = r#"<cml xmlns="http://www.xml-cml.org/schema"><moleculeList>
      <molecule id="m1"><atomArray><atom id="a1" elementType="O" x3="1" y3="2" z3="3"/></atomArray></molecule>
      </moleculeList><reaction><reactantList><molecule ref="m1"/></reactantList>
      <productList><molecule><atomArray><atom id="b1" elementType="C" x2="4" y2="5"/></atomArray></molecule></productList>
      </reaction></cml>"#;
    let document = parse_cml_reaction_geometry(input).unwrap();
    assert_eq!(document.reaction.steps[0].components.len(), 2);
    assert_eq!(
        document.geometries[0].coordinates_3d,
        Some(vec![[1., 2., 3.]])
    );
    assert_eq!(document.geometries[1].coordinates_2d, Some(vec![[4., 5.]]));
    let roundtrip =
        parse_cml_reaction_geometry(&write_cml_reaction_geometry(&document).unwrap()).unwrap();
    assert_eq!(roundtrip.geometries, document.geometries);
    let mechanism = input
        .replace("<cml ", "<mechanism ")
        .replace("</cml>", "</mechanism>")
        .replace("<reaction>", "<reactionList><reaction>")
        .replace("</reaction>", "</reaction></reactionList>");
    assert_eq!(parse_cml_reaction_geometry(&mechanism).unwrap(), document);
    assert!(
        parse_cml_reaction_geometry(&input.replace("<reaction>", "<reaction/><reaction>")).is_err()
    );
    assert!(parse_cml_reaction_geometry(&input.replace("ref=\"m1\"", "ref=\"missing\"")).is_err());
    assert!(
        parse_cml_reaction_geometry(&input.replace("ref=\"m1\"", "ref=\"m1\" extra=\"lost\""))
            .is_err()
    );
    assert!(
        parse_cml_reaction_geometry(&input.replace(
            "<molecule ref=\"m1\"/>",
            "<molecule ref=\"m1\"><atomArray/></molecule>"
        ))
        .is_err()
    );
}

#[test]
fn refuses_open_babel_output_with_missing_molecules() {
    let output = include_str!("data/cml-reaction-openbabel-empty-molecule-list.xml");
    assert!(
        parse_cml_reaction(output)
            .unwrap_err()
            .contains("unknown molecule reference")
    );
    assert!(chematic_mol::parse_cml_reaction_geometry(output).is_err());
}

#[test]
fn rejects_duplicate_molecule_ids_in_both_readers() {
    let input = r#"<cml><moleculeList>
      <molecule id="m1"><atomArray><atom id="a1" elementType="C"/></atomArray></molecule>
      <molecule id="m1"><atomArray><atom id="a2" elementType="O"/></atomArray></molecule>
      </moleculeList><reaction><reactantList><reactant><molecule ref="m1"/></reactant></reactantList></reaction></cml>"#;
    assert!(
        parse_cml_reaction(input)
            .unwrap_err()
            .contains("duplicate molecule id")
    );
    assert!(
        chematic_mol::parse_cml_reaction_geometry(input)
            .unwrap_err()
            .contains("duplicate molecule id")
    );
}

#[test]
fn rich_cml_reaction_preserves_id_and_title_as_xml_attributes() {
    use chematic_mol::{parse_cml_reaction_geometry, write_cml_reaction_geometry};
    let input = r#"<reaction id="r-42" title="酸化 &amp; &quot;test&quot;&#10;next&#9;tab&#13;end"><reactantList><molecule><atomArray><atom id="a1" elementType="C" x2="1" y2="2"/></atomArray></molecule></reactantList></reaction>"#;
    assert!(parse_cml_reaction(input).is_err());
    let doc = parse_cml_reaction_geometry(input).unwrap();
    assert_eq!(doc.reaction_id.as_deref(), Some("r-42"));
    assert_eq!(
        doc.reaction_title.as_deref(),
        Some("酸化 & \"test\"\nnext\ttab\rend")
    );
    assert_eq!(doc.reaction.id, "step-1");
    let output = write_cml_reaction_geometry(&doc).unwrap();
    let reread = parse_cml_reaction_geometry(&output).unwrap();
    assert_eq!(reread.reaction_id, doc.reaction_id);
    assert_eq!(reread.reaction_title, doc.reaction_title);
    assert_eq!(reread.geometries, doc.geometries);
    assert!(
        parse_cml_reaction_geometry(&input.replace("id=\"r-42\"", "id=\"r-42\" custom=\"lost\""))
            .is_err()
    );
    let mut bad = doc;
    bad.reaction_title = Some("invalid\u{1}".into());
    assert!(write_cml_reaction_geometry(&bad).is_err());
}

#[test]
fn rich_cml_reaction_preserves_named_text_conditions() {
    use chematic_mol::{parse_cml_reaction_geometry, write_cml_reaction_geometry};
    let input = r#"<reaction id="r1"><reactantList><molecule><atomArray><atom id="a1" elementType="C"/></atomArray></molecule></reactantList><conditionList><scalar title="temperature"> 25 &amp; 30 °C&#13;next </scalar><scalar title="note"><![CDATA[<sealed>]]></scalar></conditionList></reaction>"#;
    assert!(parse_cml_reaction(input).is_err());
    let doc = parse_cml_reaction_geometry(input).unwrap();
    let conditions = &doc.reaction.steps[0].conditions;
    assert_eq!(conditions.len(), 2);
    assert_eq!(
        (&*conditions[0].key, &*conditions[0].value),
        ("temperature", " 25 & 30 °C\rnext ")
    );
    assert_eq!(
        (&*conditions[1].key, &*conditions[1].value),
        ("note", "<sealed>")
    );
    assert!(write_cml_reaction(&doc.reaction).is_err());
    let output = write_cml_reaction_geometry(&doc).unwrap();
    let again = parse_cml_reaction_geometry(&output).unwrap();
    assert_eq!(again.reaction.steps[0].conditions, *conditions);
    for changed in [
        input.replace("title=\"temperature\"", "title=\"temperature\" units=\"K\""),
        input.replace("title=\"note\"", "title=\"temperature\""),
        input.replace("title=\"note\"", ""),
        input.replace("<![CDATA[<sealed>]]>", "<name>sealed</name>"),
        input.replace("<conditionList>", "<conditionList title=\"unrepresented\">"),
    ] {
        assert!(
            parse_cml_reaction_geometry(&changed).is_err(),
            "accepted {changed}"
        );
    }
    let mut bad = doc;
    bad.reaction.steps[0].conditions[0].value.push('\u{1}');
    assert!(write_cml_reaction_geometry(&bad).is_err());
}

#[test]
fn rich_cml_conditions_preserve_qualified_units_and_types() {
    use chematic_mol::{parse_cml_reaction_geometry, write_cml_reaction_geometry};
    let input = r#"<reaction xmlns="http://www.xml-cml.org/schema" xmlns:u="urn:units" xmlns:t="http://www.w3.org/2001/XMLSchema" xmlns:d="urn:conditions"><reactantList><molecule><atomArray><atom id="a1" elementType="C"/></atomArray></molecule></reactantList><conditionList><scalar title="temperature" dictRef="d:temperature" units="u:kelvin" dataType="t:double">298.15</scalar><scalar dictRef="d:pressure" units="u:bar" dataType="t:double">1.0</scalar></conditionList></reaction>"#;
    let doc = parse_cml_reaction_geometry(input).unwrap();
    assert_eq!(doc.reaction.steps[0].conditions[0].key, "temperature");
    assert_eq!(
        doc.reaction.steps[0].conditions[1].key,
        "{urn:conditions}pressure"
    );
    assert_eq!(doc.condition_metadata.len(), 2);
    assert!(doc.condition_metadata[0].title_present);
    assert!(!doc.condition_metadata[1].title_present);
    assert_eq!(
        doc.condition_metadata[0]
            .units
            .as_ref()
            .unwrap()
            .namespace_uri,
        "urn:units"
    );
    assert_eq!(
        doc.condition_metadata[0]
            .data_type
            .as_ref()
            .unwrap()
            .local_name,
        "double"
    );
    let output = write_cml_reaction_geometry(&doc).unwrap();
    let reread = parse_cml_reaction_geometry(&output).unwrap();
    assert_eq!(reread.condition_metadata, doc.condition_metadata);
    assert_eq!(
        reread.reaction.steps[0].conditions,
        doc.reaction.steps[0].conditions
    );
    for invalid in [
        input.replace("units=\"u:kelvin\"", "units=\"missing:kelvin\""),
        input.replace("units=\"u:kelvin\"", "units=\"kelvin\""),
        input.replace("dictRef=\"d:pressure\"", "dictRef=\"d:bad:name\""),
        input.replace("dictRef=\"d:pressure\"", "dictRef=\"xml:lang\""),
    ] {
        assert!(parse_cml_reaction_geometry(&invalid).is_err());
    }
    let mut bad = doc.clone();
    bad.condition_metadata[1]
        .dict_ref
        .as_mut()
        .unwrap()
        .local_name = "other".into();
    assert!(write_cml_reaction_geometry(&bad).is_err());
    let mut bad = doc.clone();
    bad.condition_metadata[0].condition_key = "missing".into();
    assert!(write_cml_reaction_geometry(&bad).is_err());
    let mut bad = doc.clone();
    bad.condition_metadata
        .push(bad.condition_metadata[0].clone());
    assert!(write_cml_reaction_geometry(&bad).is_err());
    let mut bad = doc;
    bad.condition_metadata[0].units.as_mut().unwrap().local_name = "kelvin\" bad=\"1".into();
    assert!(write_cml_reaction_geometry(&bad).is_err());
}

#[test]
fn indigo_reaction_fixtures_read_and_write_in_direct_layout() {
    use chematic_mol::write_cml_reaction_direct;
    for (source, expected) in [
        (
            include_str!("data/cml-reaction-indigo-ethanol.xml"),
            vec!["CCO", "O", "CC=O"],
        ),
        (
            include_str!("data/cml-reaction-indigo-benzene.xml"),
            vec!["c1ccccc1", "c1ccccc1"],
        ),
        (
            include_str!("data/cml-reaction-indigo-ammonium.xml"),
            vec!["[NH4+]", "[NH4+]"],
        ),
    ] {
        let doc = parse_cml_reaction(source).unwrap();
        assert_eq!(
            doc.steps[0]
                .components
                .iter()
                .map(|c| c.smiles.as_str())
                .collect::<Vec<_>>(),
            expected
        );
        let output = write_cml_reaction_direct(&doc).unwrap();
        assert!(!output.contains("<reactionList>"));
        assert!(!output.contains("<reactant>"));
        let reread = parse_cml_reaction(&output).unwrap();
        assert_eq!(
            reread.steps[0].components.len(),
            doc.steps[0].components.len()
        );
        let mut bad = doc.clone();
        bad.steps[0].components[0].coefficient = 2;
        assert!(write_cml_reaction_direct(&bad).is_err());
        let mut bad = doc.clone();
        bad.steps[0].components[0].role = chematic_rxn::ComponentRole::Agent;
        assert!(write_cml_reaction_direct(&bad).is_err());
    }
}

#[test]
fn indigo_spectator_role_is_retained_in_rich_document() {
    use chematic_mol::{parse_cml_reaction_geometry, write_cml_reaction_geometry};
    let source = include_str!("data/cml-reaction-indigo-agent.xml");
    assert!(parse_cml_reaction(source).is_err());
    let doc = parse_cml_reaction_geometry(source).unwrap();
    assert_eq!(doc.spectator_component_ids, ["agent-1"]);
    let output = write_cml_reaction_geometry(&doc).unwrap();
    assert!(output.contains("<spectatorList>"));
    let reread = parse_cml_reaction_geometry(&output).unwrap();
    assert_eq!(reread.spectator_component_ids, doc.spectator_component_ids);
    assert_eq!(write_cml_reaction_geometry(&reread).unwrap(), output);
}

#[test]
fn cml_spectators_and_substances_preserve_agent_order() {
    use chematic_mol::{parse_cml_reaction_geometry, write_cml_reaction_geometry};
    let input = r#"<reaction><reactantList><molecule><atomArray><atom id="a" elementType="C"/></atomArray></molecule></reactantList><substanceList><molecule><atomArray><atom id="b" elementType="N"/></atomArray></molecule></substanceList><spectatorList><molecule><atomArray><atom id="c" elementType="O"/></atomArray></molecule></spectatorList><substanceList><molecule><atomArray><atom id="d" elementType="F"/></atomArray></molecule></substanceList><productList><molecule><atomArray><atom id="e" elementType="C"/></atomArray></molecule></productList></reaction>"#;
    let doc = parse_cml_reaction_geometry(input).unwrap();
    assert_eq!(doc.spectator_component_ids, ["agent-2"]);
    let output = write_cml_reaction_geometry(&doc).unwrap();
    let reread = parse_cml_reaction_geometry(&output).unwrap();
    assert_eq!(reread.spectator_component_ids, doc.spectator_component_ids);
    assert_eq!(write_cml_reaction_geometry(&reread).unwrap(), output);
    for ids in [
        vec!["missing"],
        vec!["reactant-1"],
        vec!["agent-2", "agent-2"],
    ] {
        let mut invalid = doc.clone();
        invalid.spectator_component_ids = ids.into_iter().map(str::to_owned).collect();
        assert!(write_cml_reaction_geometry(&invalid).is_err());
    }
}

#[test]
fn rich_direct_cml_requires_explicit_spectator_agents() {
    use chematic_mol::{parse_cml_reaction_geometry, write_cml_reaction_geometry_direct};
    let input = include_str!("data/cml-reaction-indigo-agent.xml");
    let doc = parse_cml_reaction_geometry(input).unwrap();
    let output = write_cml_reaction_geometry_direct(&doc).unwrap();
    assert!(output.contains("<spectatorList>\n<molecule"));
    let parsed = parse_cml_reaction_geometry(&output).unwrap();
    assert_eq!(parsed.spectator_component_ids, ["agent-1"]);
    let mut ambiguous = doc.clone();
    ambiguous.spectator_component_ids.clear();
    assert!(write_cml_reaction_geometry_direct(&ambiguous).is_err());
    let mut nonunit = doc;
    nonunit.reaction.steps[0].components[0].coefficient = 2;
    assert!(write_cml_reaction_geometry_direct(&nonunit).is_err());
}

#[test]
fn cml_reaction_refuses_malformed_structure_variants() {
    let mol = |atoms: &str, extra: &str| {
        format!(
            r#"<reaction><reactantList><reactant><molecule><atomArray>{atoms}</atomArray>{extra}</molecule></reactant></reactantList></reaction>"#
        )
    };
    let invalid = [
        // Unsupported molecule and bond child content.
        mol(r#"<atom id="a1" elementType="C"/>"#, "<name>x</name>"),
        mol(
            r#"<atom id="a1" elementType="C"/><atom id="a2" elementType="C"/>"#,
            r#"<bondArray><bond atomRefs2="a1 a2" order="1"><label/></bond></bondArray>"#,
        ),
        // Mixed coordinate dimensions between atoms.
        mol(
            r#"<atom id="a1" elementType="C" x2="0" y2="0"/><atom id="a2" elementType="C" x3="0" y3="0" z3="0"/>"#,
            "",
        ),
        // Zero and missing component molecules.
        r#"<reaction><reactantList><reactant count="0"><molecule><atomArray><atom id="a1" elementType="C"/></atomArray></molecule></reactant></reactantList></reaction>"#.to_owned(),
        r#"<reaction><reactantList><reactant count="0e1"><molecule><atomArray><atom id="a1" elementType="C"/></atomArray></molecule></reactant></reactantList></reaction>"#.to_owned(),
        r#"<reaction><reactantList><reactant/></reactantList></reaction>"#.to_owned(),
        // Unknown root and unreferenced molecules.
        "<molecule/>".to_owned(),
        r#"<cml><moleculeList><molecule id="m0"><atomArray><atom id="a1" elementType="C"/></atomArray></molecule><molecule id="m1"><atomArray><atom id="b1" elementType="O"/></atomArray></molecule></moleculeList><reaction><reactantList><reactant><molecule ref="m0"/></reactant></reactantList></reaction></cml>"#.to_owned(),
        // Reserved namespace on a qualified condition name.
        r#"<reaction><reactantList><reactant><molecule><atomArray><atom id="a1" elementType="C"/></atomArray></molecule></reactant></reactantList><conditionList><scalar dictRef="xml:lang">1</scalar></conditionList></reaction>"#.to_owned(),
    ];
    for input in &invalid {
        assert!(parse_cml_reaction(input).is_err(), "{input}");
        assert!(
            chematic_mol::parse_cml_reaction_geometry(input).is_err(),
            "{input}"
        );
    }
    let oversized = format!("<reaction>{}</reaction>", " ".repeat(16 * 1024 * 1024 + 1));
    assert!(parse_cml_reaction(&oversized).is_err());
    let many = format!("<reaction>{}</reaction>", "<x/>".repeat(200_001));
    assert!(parse_cml_reaction(&many).is_err());
}

#[test]
fn cml_reaction_refuses_overflowing_counts_bad_coordinates_and_data_types() {
    use chematic_mol::parse_cml_reaction_geometry;
    let source = r#"<reaction><reactantList><reactant count="COUNT"><molecule><atomArray><atom id="a1" elementType="C"/></atomArray></molecule></reactant></reactantList></reaction>"#;
    // The mantissa fits in u32 but scaling it by the exponent overflows.
    assert!(parse_cml_reaction(&source.replace("COUNT", "5e9")).is_err());
    let geometry = r#"<reaction><reactantList><molecule><atomArray><atom id="a1" elementType="C" x2="X" y2="0"/></atomArray></molecule></reactantList></reaction>"#;
    assert!(parse_cml_reaction_geometry(&geometry.replace('X', "1.5")).is_ok());
    assert!(parse_cml_reaction_geometry(&geometry.replace('X', "abc")).is_err());
    let conditions = r#"<reaction xmlns:t="urn:t"><reactantList><molecule><atomArray><atom id="a1" elementType="C"/></atomArray></molecule></reactantList><conditionList><scalar title="temperature" dataType="TYPE">298</scalar></conditionList></reaction>"#;
    assert!(parse_cml_reaction_geometry(&conditions.replace("TYPE", "t:double")).is_ok());
    assert!(parse_cml_reaction_geometry(&conditions.replace("TYPE", "missing:double")).is_err());
}

#[test]
fn cml_reaction_writer_refuses_empty_metadata_and_coordinate_free_geometry() {
    use chematic_mol::{parse_cml_reaction_geometry, write_cml_reaction_geometry};
    let input = r#"<reaction xmlns:t="urn:t"><reactantList><molecule><atomArray><atom id="a1" elementType="C" x2="0" y2="1"/></atomArray></molecule></reactantList><conditionList><scalar title="temperature" dataType="t:double">298</scalar></conditionList></reaction>"#;
    let doc = parse_cml_reaction_geometry(input).unwrap();
    assert!(write_cml_reaction_geometry(&doc).is_ok());
    let mut bad = doc.clone();
    bad.condition_metadata[0].data_type = None;
    assert!(write_cml_reaction_geometry(&bad).is_err());
    let mut bad = doc;
    bad.geometries[0].coordinates_2d = None;
    assert!(write_cml_reaction_geometry(&bad).is_err());
}
