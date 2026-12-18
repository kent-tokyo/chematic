//! Reactions: MDL RXN and reaction SMILES. The reactions are our own.

use super::*;

fn o() -> HubOptions {
    HubOptions::default()
}

fn roles(v: &[HubStructure]) -> Vec<&str> {
    v.iter()
        .map(|s| s.property("reaction_role").unwrap())
        .collect()
}

#[test]
fn reaction_smiles_round_trip_with_agents_maps_and_titles() {
    let text =
        "# comment\n\n[CH3:1][OH:2].OC(=O)c1ccccc1>[H+]>CC(=O)O[CH3:1] esterification\nCC=O>>CCO\n";
    let v = hub_read("rsmi", text, &o()).unwrap();
    assert_eq!(
        roles(&v),
        [
            "reactant", "reactant", "agent", "product", "reactant", "product"
        ]
    );
    assert_eq!(v[0].property("reaction_title"), Some("esterification"));
    assert_eq!(v[4].property("reaction"), Some("2"));
    assert_eq!(v[4].property("reaction_title"), None);
    let out = hub_write("rsmi", &v, &o()).unwrap();
    let lines: Vec<&str> = out.lines().collect();
    assert_eq!(lines.len(), 2, "{out}");
    assert!(lines[0].contains(">[H+]>"), "{out}");
    assert!(lines[0].contains(":1]"), "{out}");
    assert!(lines[0].ends_with("\testerification"), "{out}");
    assert_eq!(lines[1], "CC=O>>CCO");
    // A CXSMILES field is parsed, and the title follows it.
    let cx = hub_read("rsmi", "C[C@H](O)CC>>C[C@H](O)CC |&1:1,6| racemic\n", &o()).unwrap();
    assert_eq!(cx[1].property("reaction_title"), Some("racemic"));
    for bad in ["", "# only a comment\n", "C(>>C\n", "C>>C |zz:x|\n"] {
        assert!(hub_read("rsmi", bad, &o()).is_err(), "{bad:?}");
    }
}

#[test]
fn reaction_smiles_to_cdxml_keeps_component_roles_and_arrow() {
    for (input, agents, product) in [("CCO.OCC>>CCC", "", "4"), ("CCO.OCC>O>CCC", "4", "5")] {
        let written = hub_convert(input, "rsmi", "cdxml", &o()).unwrap();
        let xml = roxmltree::Document::parse(&written).unwrap();
        let step = xml.descendants().find(|n| n.has_tag_name("step")).unwrap();
        assert_eq!(step.attribute("ReactionStepReactants"), Some("2 3"));
        assert_eq!(
            step.attribute("ReactionStepObjectsAboveArrow"),
            Some(agents)
        );
        assert_eq!(step.attribute("ReactionStepProducts"), Some(product));

        let page = step.parent().unwrap().parent().unwrap();
        for id in ["2", "3", agents, product]
            .into_iter()
            .filter(|id| !id.is_empty())
        {
            assert!(
                page.children().any(|node| {
                    node.has_tag_name("fragment") && node.attribute("id") == Some(id)
                })
            );
        }
        let arrow_id = step.attribute("ReactionStepArrows").unwrap();
        assert!(
            page.children().any(|node| {
                node.has_tag_name("arrow") && node.attribute("id") == Some(arrow_id)
            })
        );
    }

    let mapped = hub_convert("[CH3:1]O>>[CH3:1]Cl", "rsmi", "cdxml", &o()).unwrap_err();
    assert!(mapped.to_string().contains("atom maps are unsupported"));
    let multiple = hub_convert("CCO>>CC=O\nCC=O>>CCO", "rsmi", "cdxml", &o()).unwrap_err();
    assert!(multiple.to_string().contains("holds one reaction, got 2"));
    assert!(hub_convert("CCO>>CC=O", "rsmi", "cdx", &o()).is_err());
}

#[test]
fn rxn_v2000_round_trip_keeps_roles_order_maps_and_stereo() {
    let v = hub_read(
        "rsmi",
        "[CH3:1]/[CH:2]=[CH:3]/[CH3:4].[Br:5][Br:6]>ClCCl>[CH3:1][CH:2]([Br:5])[CH:3]([Br:6])[CH3:4] bromination\n",
        &o(),
    )
    .unwrap();
    let rxn = hub_write("rxn", &v, &o()).unwrap();
    assert!(rxn.starts_with("$RXN\nbromination\n"), "{rxn}");
    assert!(rxn.contains("\n  2  1  1\n$MOL\n"), "{rxn}");
    assert_eq!(rxn.matches("$MOL\n").count(), 4);
    let back = hub_read("rxn", &rxn, &o()).unwrap();
    // Agents follow the products in the file; they keep their role.
    assert_eq!(roles(&back), ["reactant", "reactant", "product", "agent"]);
    assert_eq!(back[0].property("reaction_title"), Some("bromination"));
    let again = hub_write("rsmi", &back, &o()).unwrap();
    assert!(
        again.contains("/[CH:2]=[CH:3]/") || again.contains("\\[CH:2]=[CH:3]\\"),
        "{again}"
    );
    assert!(again.contains(">ClCCl>"), "{again}");
    // Without agents the count line has two fields.
    let plain = hub_read("rsmi", "CC=O>>CCO\n", &o()).unwrap();
    assert!(
        hub_write("rxn", &plain, &o())
            .unwrap()
            .contains("\n  1  1\n$MOL")
    );
}

#[test]
fn rxn_v2000_refuses_a_map_number_that_would_be_truncated() {
    let reaction = "[CH3:1000][OH:2]>>[CH2:1000]=[O:2]";
    let structures = hub_read("rsmi", reaction, &o()).unwrap();
    let error = hub_write("rxn", &structures, &o()).unwrap_err().to_string();
    assert!(error.contains("atom map 1000"), "{error}");
    let v3000 = crate::write_rxn_v3000(&chematic_rxn::parse_reaction(reaction).unwrap());
    let back = hub_read("rxn", &v3000, &o()).unwrap();
    assert_eq!(hub_write("rsmi", &back, &o()).unwrap().trim(), reaction);
}

#[test]
fn sdf_uses_v3000_for_map_numbers_that_v2000_cannot_represent() {
    for (map, version) in [(999, "V2000"), (1000, "V3000"), (65535, "V3000")] {
        let smiles = format!("[CH3:{map}][OH:2]");
        let structures = hub_read("smi", &smiles, &o()).unwrap();
        let sdf = hub_write("sdf", &structures, &o()).unwrap();
        assert!(sdf.lines().nth(3).unwrap().ends_with(version), "map {map}");
        let back = hub_read("sdf", &sdf, &o()).unwrap();
        let molecule = back[0].molecule.as_ref().unwrap();
        assert_eq!(
            molecule
                .atoms()
                .map(|(_, atom)| atom.atom_map)
                .collect::<Vec<_>>(),
            [Some(map), Some(2)]
        );
    }
}

#[test]
fn rxn_v3000_is_read() {
    let r = chematic_rxn::parse_reaction("CC(=O)O.OCC>>CC(=O)OCC").unwrap();
    let text = crate::write_rxn_v3000(&r);
    let v = hub_read("rxn", &text, &o()).unwrap();
    assert_eq!(roles(&v), ["reactant", "reactant", "product"]);
    assert_eq!(
        hub_write("rsmi", &v, &o()).unwrap().trim(),
        "CC(=O)O.OCC>>CC(=O)OCC"
    );
    assert!(hub_read("rxn", "$RXN V3000\n\n\n\nM  V30 COUNTS x\n", &o()).is_err());
}

#[test]
fn rxn_errors() {
    for (bad, why) in [
        ("no header\n", "no $RXN"),
        ("$RXN\ntitle\n\n\n", "no count line"),
        ("$RXN\ntitle\n\n\n  x  1\n", "bad count"),
        ("$RXN\ntitle\n\n\n  1  1\n$MOL\n", "too few blocks"),
        (
            "$RXN\ntitle\n\n\n  1\n$MOL\n\n\n\nbad\nM  END\n",
            "bad MOL block",
        ),
    ] {
        assert!(hub_read("rxn", bad, &o()).is_err(), "{why}");
    }
}

#[test]
fn reaction_writers_need_tagged_structures() {
    let water = hub_read("smi", "O water\n", &o()).unwrap();
    for id in ["rsmi", "rxn"] {
        let e = hub_write(id, &water, &o()).unwrap_err().to_string();
        assert!(e.contains("not part of a reaction"), "{id}: {e}");
    }
    let mut odd = hub_read("rsmi", "C>>C\n", &o()).unwrap();
    odd[0]
        .properties
        .iter_mut()
        .filter(|(k, _)| k == "reaction_role")
        .for_each(|(_, v)| *v = "catalyst".into());
    assert!(
        hub_write("rsmi", &odd, &o())
            .unwrap_err()
            .to_string()
            .contains("catalyst")
    );
    // RXN holds a single reaction.
    let two = hub_read("rsmi", "C>>C\nO>>O\n", &o()).unwrap();
    assert!(
        hub_write("rxn", &two, &o())
            .unwrap_err()
            .to_string()
            .contains("got 2")
    );
    // The tags survive an SDF round trip, so the SDF can be written back.
    let sdf = hub_write("sdf", &two, &o()).unwrap();
    let back = hub_read("sdf", &sdf, &o()).unwrap();
    assert_eq!(hub_write("rsmi", &back, &o()).unwrap(), "C>>C\nO>>O\n");
    assert!(hub_format("rxn").is_some() && hub_format("rsmi").is_some());
}

#[test]
fn laid_out_sdf_marks_undeclared_double_bonds_either() {
    let s = hub_read("smi", "CC=CC\n", &o()).unwrap();
    let sdf = hub_write("sdf", &s, &o()).unwrap();
    assert!(sdf.contains("  2  3  2  3\n"), "{sdf}");
    let back = hub_read("sdf", &sdf, &o()).unwrap();
    assert!(!hub_write("can", &back, &o()).unwrap().contains(['/', '\\']));
    // Atom-map numbers make otherwise equal substituents distinct.
    let mapped = hub_read("smi", "[CH3:1]C([CH3:2])=CC\n", &o()).unwrap();
    assert!(
        hub_write("sdf", &mapped, &o())
            .unwrap()
            .contains("  2  4  2  3\n")
    );
}
