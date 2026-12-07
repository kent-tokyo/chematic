use super::*;

#[test]
fn parse_cxsmiles_atom_labels_and_props() {
    let cx = parse_cxsmiles("CO |$C1;O2$,atomProp:0.p1.5:1.note.acceptor|").unwrap();
    assert_eq!(cx.mol.atom_count(), 2);
    assert_eq!(cx.atom_labels[0].as_deref(), Some("C1"));
    assert_eq!(cx.atom_labels[1].as_deref(), Some("O2"));
    assert_eq!(cx.atom_props.len(), 2);
    assert_eq!(cx.atom_props[0].key, "p1");
    assert_eq!(cx.atom_props[0].value, "5");
}

#[test]
fn attachment_point_labels_are_complete_and_marked_points_are_wildcards() {
    assert_eq!(attachment_point_label_number("_AP1"), Some(1));
    assert_eq!(
        attachment_point_label_number("_AP4294967295"),
        Some(u32::MAX)
    );
    for invalid in [
        "",
        "_AP",
        "_AP0",
        "_AP-1",
        "_AP1x",
        "_AP 1",
        "_AP4294967296",
    ] {
        assert_eq!(attachment_point_label_number(invalid), None, "{invalid}");
    }

    let cx = parse_cxsmiles("[*]C |$_AP100;$|").unwrap();
    assert_eq!(cx.marked_attachment_point(AtomIdx(0)), Some(100));
    assert_eq!(cx.marked_attachment_point(AtomIdx(1)), None);

    let non_dummy = parse_cxsmiles("CC |$_AP1;$|").unwrap();
    assert_eq!(non_dummy.marked_attachment_point(AtomIdx(0)), None);
    let multi_degree = parse_cxsmiles("C([*])[*] |$;_AP1;_AP2$|").unwrap();
    assert_eq!(multi_degree.marked_attachment_point(AtomIdx(0)), None);
    assert_eq!(multi_degree.marked_attachment_point(AtomIdx(1)), Some(1));
    assert_eq!(multi_degree.marked_attachment_point(AtomIdx(2)), Some(2));
}

#[test]
fn rdkit_attachment_point_label_fixtures_preserve_atom_map_identity() {
    // These CXSMILES label placements were emitted by RDKit 2025.09.3
    // `Chem.MolToCXSmiles`.  `_AP<n>` remains ordinary atom-label
    // metadata: only a degree-one wildcard has attachment-point identity.
    // Keep atom maps in the fixture so a future writer traversal cannot
    // silently move a label to a different atom.
    let fixtures = [
        ("[*:11][C:12] |$_AP1;$|", Some(1)),
        ("[*:11][C:12] |$_AP4294967295;$|", Some(u32::MAX)),
        ("[*:11][C:12] |$_AP0;$|", None),
        ("[*:11][C:12] |$_AP-1;$|", None),
        ("[*:11][C:12] |$_AP1x;$|", None),
        ("[*:11][C:12] |$_AP4294967296;$|", None),
    ];

    for (input, expected_attachment_id) in fixtures {
        let parsed = parse_cxsmiles(input).unwrap();
        assert_eq!(parsed.mol.atom(AtomIdx(0)).atom_map, Some(11), "{input}");
        assert_eq!(parsed.mol.atom(AtomIdx(1)).atom_map, Some(12), "{input}");
        assert_eq!(
            parsed.marked_attachment_point(AtomIdx(0)),
            expected_attachment_id,
            "{input}"
        );

        let serialized = write_cxsmiles(&parsed);
        let reparsed = parse_cxsmiles(&serialized).unwrap();
        assert_eq!(reparsed.mol.atom(AtomIdx(0)).atom_map, Some(11), "{input}");
        assert_eq!(reparsed.mol.atom(AtomIdx(1)).atom_map, Some(12), "{input}");
        assert_eq!(
            reparsed.marked_attachment_point(AtomIdx(0)),
            expected_attachment_id,
            "{input}; serialized as {serialized}"
        );
    }

    // RDKit also permits `_AP<n>` on non-dummy atoms. It must remain a
    // preserved label, not become an attachment point merely by spelling.
    let non_dummy = parse_cxsmiles("[C:1]([*:11])[*:12] |$_AP1;_AP2;$|").unwrap();
    assert_eq!(non_dummy.mol.atom(AtomIdx(0)).atom_map, Some(1));
    assert_eq!(non_dummy.marked_attachment_point(AtomIdx(0)), None);
    assert_eq!(non_dummy.mol.atom(AtomIdx(1)).atom_map, Some(11));
    assert_eq!(non_dummy.marked_attachment_point(AtomIdx(1)), Some(2));
    assert_eq!(non_dummy.mol.atom(AtomIdx(2)).atom_map, Some(12));
    assert_eq!(non_dummy.marked_attachment_point(AtomIdx(2)), None);

    let reparsed = parse_cxsmiles(&write_cxsmiles(&non_dummy)).unwrap();
    assert_eq!(reparsed.mol.atom(AtomIdx(0)).atom_map, Some(1));
    assert_eq!(reparsed.marked_attachment_point(AtomIdx(0)), None);
    assert_eq!(reparsed.mol.atom(AtomIdx(1)).atom_map, Some(11));
    assert_eq!(reparsed.marked_attachment_point(AtomIdx(1)), Some(2));
    assert_eq!(reparsed.mol.atom(AtomIdx(2)).atom_map, Some(12));
    assert_eq!(reparsed.marked_attachment_point(AtomIdx(2)), None);
}

#[test]
fn parse_cxsmiles_zero_bond() {
    let cx = parse_cxsmiles("C~O |Z:0|").unwrap();
    assert_eq!(cx.mol.bond(BondIdx(0)).order, BondOrder::Zero);
    let out = write_cxsmiles(&cx);
    assert!(out.contains("Z:0"), "{out}");
}

#[test]
fn parse_cxsmiles_enhanced_stereo_groups() {
    use chematic_core::StereoGroupKind;
    let cx = parse_cxsmiles("C[C@@H](O)[C@H](C)CC[C@H](O)C |o1:1,3,&2:7,a:12,o1:42|").unwrap();
    let groups = cx.mol.stereo_groups();
    assert_eq!(groups.len(), 2);
    assert_eq!(groups[0].kind, StereoGroupKind::Or(1));
    assert_eq!(groups[0].atom_indices, [AtomIdx(1), AtomIdx(3)]);
    assert_eq!(groups[1].kind, StereoGroupKind::And(2));
    assert_eq!(groups[1].atom_indices, [AtomIdx(7)]);
    // Other fields still parse next to the groups.
    let cx = parse_cxsmiles("C[C@H](O)CC |$R1;;;;$,&1:1|").unwrap();
    assert_eq!(cx.atom_labels[0].as_deref(), Some("R1"));
    assert_eq!(cx.mol.stereo_groups()[0].kind, StereoGroupKind::And(1));
}

#[test]
fn parse_cxsmiles_radicals() {
    let cx = parse_cxsmiles("[CH3] |^2:0|").unwrap();
    assert_eq!(cx.atom_radicals[0], Some(2));
    assert!(write_cxsmiles(&cx).contains("^2:0"));
}

#[test]
fn bug1_cxsmiles_trailing_backslash_preservation() {
    // BUG #1 Fix Verification: trailing backslashes in labels should be preserved
    // Input: "label\\" (escaped form) -> should parse to "label\" (single backslash)
    let cx = parse_cxsmiles(r#"CO |$label\\;O$|"#).unwrap();
    assert_eq!(
        cx.atom_labels[0].as_deref(),
        Some("label\\"),
        "Trailing backslash should be preserved after unescape"
    );

    // Round-trip test: parsed label should serialize back correctly
    let serialized = write_cxsmiles(&cx);
    let cx2 = parse_cxsmiles(&serialized).unwrap();
    assert_eq!(
        cx2.atom_labels[0], cx.atom_labels[0],
        "Trailing backslash should round-trip correctly"
    );
}

#[test]
fn bug1_cxsmiles_double_trailing_backslash() {
    // More complex case: label with backslash in middle and at end
    // "C\\label\\" in escaped form -> "C\label\" after unescape
    let cx = parse_cxsmiles(r#"CO |$C\\label\\;O$|"#).unwrap();
    assert_eq!(
        cx.atom_labels[0].as_deref(),
        Some("C\\label\\"),
        "Both backslashes should be preserved"
    );

    // Verify round-trip
    let serialized = write_cxsmiles(&cx);
    let cx2 = parse_cxsmiles(&serialized).unwrap();
    assert_eq!(
        cx2.atom_labels[0], cx.atom_labels[0],
        "Double backslash pattern should round-trip"
    );
}

#[test]
fn bug1_cxsmiles_escaped_comma_with_trailing_backslash() {
    // Test that escaped comma doesn't interfere with trailing backslash handling
    // Label with escaped comma and trailing backslash
    let cx = parse_cxsmiles(r#"CO |$label\,end\\;O$|"#).unwrap();
    assert_eq!(
        cx.atom_labels[0].as_deref(),
        Some("label,end\\"),
        "Escaped comma and trailing backslash should both be preserved"
    );
}

// ── RDKit PR #9316: CXSMILES STEREOANY / wavy bonds ─────────────────────

#[test]
fn parse_cxsmiles_wavy_bond_single() {
    // |w:1| marks bond index 1 as a wavy (STEREOANY) double bond.
    let cx = parse_cxsmiles("CC=CC |w:1|").unwrap();
    assert_eq!(cx.wavy_bonds.len(), 1, "should find one wavy bond");
    assert_eq!(cx.wavy_bonds[0], BondIdx(1), "wavy bond index must be 1");
}

#[test]
fn parse_cxsmiles_wavy_bond_multiple() {
    // |w:0,2| marks two bonds as wavy.
    let cx = parse_cxsmiles("C/C=C/C=CC |w:0,2|").unwrap();
    assert_eq!(cx.wavy_bonds.len(), 2);
    assert!(cx.wavy_bonds.contains(&BondIdx(0)));
    assert!(cx.wavy_bonds.contains(&BondIdx(2)));
}

#[test]
fn cxsmiles_wavy_bond_round_trip() {
    // Parsing |w:1| and writing back must preserve the marker.
    let input = "CC=CC |w:1|";
    let cx = parse_cxsmiles(input).unwrap();
    let out = write_cxsmiles(&cx);
    assert!(
        out.contains("w:1"),
        "wavy bond marker must round-trip: {out}"
    );
}

#[test]
fn cxsmiles_no_wavy_bond_no_w_field() {
    // If no wavy bonds are present, |w:| must not appear in output.
    let cx = parse_cxsmiles("CC=CC").unwrap();
    let out = write_cxsmiles(&cx);
    assert!(
        !out.contains("w:"),
        "no wavy bonds → no |w:| in output: {out}"
    );
}

#[test]
fn parse_cxsmiles_wavy_bond_out_of_range_ignored() {
    // Bond index beyond bond count must be silently ignored.
    let cx = parse_cxsmiles("CO |w:99|").unwrap();
    assert!(
        cx.wavy_bonds.is_empty(),
        "out-of-range bond index must be ignored"
    );
}

#[test]
fn cxsmiles_wavy_bond_combined_with_other_fields() {
    // Wavy bonds should coexist with atom labels and other CX fields.
    let input = "CC=CC |$a;b;c;d$,w:1|";
    let cx = parse_cxsmiles(input).unwrap();
    assert_eq!(cx.atom_labels[0].as_deref(), Some("a"));
    assert_eq!(cx.wavy_bonds, vec![BondIdx(1)]);
    let out = write_cxsmiles(&cx);
    assert!(
        out.contains("w:1"),
        "wavy bond preserved with other fields: {out}"
    );
}

// ── RDKit PR #9273: CXSMILES atom prop escaping for '.' and ':' ──────────

#[test]
fn atomprops_with_colon_in_value_round_trip() {
    // A property value containing ':' was split as a new entry, corrupting data.
    let mut cx = parse_cxsmiles("CO").unwrap();
    cx.atom_props.push(CxAtomProp {
        atom: AtomIdx(0),
        key: "Prop1".to_string(),
        value: "a:b".to_string(), // colon must be escaped in output
    });
    let out = write_cxsmiles(&cx);
    let cx2 = parse_cxsmiles(&out).unwrap();
    assert_eq!(
        cx2.atom_props.len(),
        1,
        "should have exactly one prop, got: {out}"
    );
    assert_eq!(cx2.atom_props[0].key, "Prop1");
    assert_eq!(
        cx2.atom_props[0].value, "a:b",
        "colon in value must round-trip: {out}"
    );
}

#[test]
fn atomprops_with_dot_in_key_round_trip() {
    // A property key containing '.' was split as an additional field separator.
    let mut cx = parse_cxsmiles("CO").unwrap();
    cx.atom_props.push(CxAtomProp {
        atom: AtomIdx(0),
        key: "k.ey".to_string(), // dot in key must be escaped
        value: "val".to_string(),
    });
    let out = write_cxsmiles(&cx);
    let cx2 = parse_cxsmiles(&out).unwrap();
    assert_eq!(
        cx2.atom_props.len(),
        1,
        "should have exactly one prop, got: {out}"
    );
    assert_eq!(
        cx2.atom_props[0].key, "k.ey",
        "dot in key must round-trip: {out}"
    );
    assert_eq!(cx2.atom_props[0].value, "val");
}

#[test]
fn atomprops_with_colon_and_dot_combined_round_trip() {
    // Both '.' and ':' in key and value simultaneously.
    let mut cx = parse_cxsmiles("CO").unwrap();
    cx.atom_props.push(CxAtomProp {
        atom: AtomIdx(0),
        key: "k.ey".to_string(),
        value: "v:al".to_string(),
    });
    let out = write_cxsmiles(&cx);
    let cx2 = parse_cxsmiles(&out).unwrap();
    assert_eq!(
        cx2.atom_props.len(),
        1,
        "should have exactly one prop, got: {out}"
    );
    assert_eq!(cx2.atom_props[0].key, "k.ey");
    assert_eq!(cx2.atom_props[0].value, "v:al");
}

#[test]
fn atomprops_with_multiple_colon_values_round_trip() {
    // Multiple properties, including one with colon — each must survive.
    let mut cx = parse_cxsmiles("CO").unwrap();
    cx.atom_props.push(CxAtomProp {
        atom: AtomIdx(0),
        key: "Prop1".to_string(),
        value: "1,2".to_string(), // comma (was already escaped before PR #9273)
    });
    cx.atom_props.push(CxAtomProp {
        atom: AtomIdx(1),
        key: "Prop2".to_string(),
        value: "0".to_string(),
    });
    let out = write_cxsmiles(&cx);
    let cx2 = parse_cxsmiles(&out).unwrap();
    assert_eq!(cx2.atom_props.len(), 2, "both props must survive: {out}");
    let prop0 = cx2
        .atom_props
        .iter()
        .find(|p| p.atom == AtomIdx(0))
        .unwrap();
    let prop1 = cx2
        .atom_props
        .iter()
        .find(|p| p.atom == AtomIdx(1))
        .unwrap();
    assert_eq!(prop0.value, "1,2");
    assert_eq!(prop1.value, "0");
}

/// RDKit 2026.09.3 `MolFromSmiles` on wedged CXSMILES of
/// `Cc1cccc(Cl)c1-c1c(C)cccc1Br`, whose axis (atoms 7-8) is bond 8 in
/// parse order (the ring closure 7-1 comes first; RDKit lists it last).
fn atropisomer_tags(cx: &str) -> Vec<(BondIdx, Option<bool>)> {
    let mol = parse_cxsmiles(cx).unwrap().mol;
    mol.atropisomers()
        .into_iter()
        .map(|(bond, _)| (bond, mol.atropisomer_rdkit_clockwise(bond)))
        .collect()
}

#[test]
fn cx_wedges_fix_atropisomers_as_rdkit_does() {
    const BIARYL: &str = "Cc1cccc(Cl)c1-c1c(C)cccc1Br";
    let cw = vec![(BondIdx(8), Some(true))];
    let ccw = vec![(BondIdx(8), Some(false))];
    assert_eq!(atropisomer_tags(&format!("{BIARYL} |wU:7.6|")), cw);
    assert_eq!(atropisomer_tags(&format!("{BIARYL} |wD:7.6|")), ccw);
    assert_eq!(atropisomer_tags(&format!("{BIARYL} |wD:8.9|")), ccw);
    // A continuation pair after `wU:` is read too (here not on its bond).
    assert_eq!(atropisomer_tags(&format!("{BIARYL} |wU:7.6,8.9|")), cw);
    // Wedges on both ends that agree are inconsistent.
    assert!(atropisomer_tags(&format!("{BIARYL} |wU:7.6,wD:8.9|")).is_empty());
    // The atom must be on the bond, the bond must exist, and a bond is
    // wedged once.
    assert!(atropisomer_tags(&format!("{BIARYL} |wU:7.8|")).is_empty());
    assert!(atropisomer_tags(&format!("{BIARYL} |wU:7.99|")).is_empty());
    assert!(atropisomer_tags(&format!("{BIARYL} |wU:7.x|")).is_empty());
    assert!(atropisomer_tags(&format!("{BIARYL} |wU:7|")).is_empty());
    assert_eq!(atropisomer_tags(&format!("{BIARYL} |wU:7.6,wD:7.6|")), cw);
    // RDKit's 2D coordinate block, written before the wedges.
    let coords = "(0.75,-2.5981,;1.5,-1.299,;3,-1.299,;3.75,0,;3,1.299,;1.5,1.299,;\
0.75,2.5981,;0.75,0,;-0.75,0,;-1.5,1.299,;-0.75,2.5981,;-3,1.299,;-3.75,0,;-3,-1.299,;\
-1.5,-1.299,;-0.75,-2.5981,)";
    assert_eq!(atropisomer_tags(&format!("{BIARYL} |{coords},wU:7.7|")), cw);
    // Lifting one ortho atom out of the plane makes the block 3D, where
    // the geometry alone decides.
    let lifted = coords.replacen(
        "0.75,0,;-0.75,0,;-1.5,1.299,",
        "0.75,0,;-0.75,0,;-1.5,1.299,1.0",
        1,
    );
    assert_eq!(
        atropisomer_tags(&format!("{BIARYL} |{lifted},wU:7.7|")).len(),
        1
    );
    // A coordinate block of the wrong length is ignored.
    assert_eq!(
        atropisomer_tags(&format!("{BIARYL} |(0,0,;1,0,),wU:7.6|")),
        cw
    );
}

#[test]
fn cx_radical_lists_survive_continuations_and_field_changes() {
    let source = "[CH2]C[CH2] |^1:0,2|";
    let parsed = parse_cxsmiles(source).unwrap();
    assert_eq!(parsed.atom_radicals, vec![Some(1), None, Some(1)]);
    let reparsed = parse_cxsmiles(&write_cxsmiles(&parsed)).unwrap();
    assert_eq!(reparsed.atom_radicals, parsed.atom_radicals);

    let mixed = parse_cxsmiles("[CH3].[CH3].[CH2].[CH2] |^1:0,1,^2:2,3|").unwrap();
    assert_eq!(
        mixed.atom_radicals,
        vec![Some(1), Some(1), Some(2), Some(2)]
    );
    let reparsed = parse_cxsmiles(&write_cxsmiles(&mixed)).unwrap();
    assert_eq!(reparsed.atom_radicals, mixed.atom_radicals);
    let invalid = parse_cxsmiles("CC |^bad:0,1|").unwrap();
    assert_eq!(invalid.atom_radicals, vec![None, None]);
    let labels = parse_cxsmiles("CC |^1:0,$a;b$,1|").unwrap();
    assert_eq!(labels.atom_radicals, vec![Some(1), None]);
}

#[test]
fn cx_conflicting_wedges_are_rechecked_after_kekulization() {
    let inputs = [
        (
            "O=C(O)c1ccc(-c2nc(-c3ccc4c(c3)OCO4)c(-c3ccccn3)[nH]2)cc1 |wU:9.20,19.28,6.30|",
            [(6, 7), (9, 10), (19, 20)],
        ),
        (
            "O=C(O)c1ccc(-c2nc(-c3ccc(F)cc3)c(-c3ccccn3)[nH]2)cc1 |wU:9.17,17.25,6.27|",
            [(6, 7), (9, 10), (17, 18)],
        ),
        (
            "N#Cc1ccc(-c2nc(-c3ccc4c(c3)OCO4)c(-c3ccccn3)[nH]2)cc1 |wU:8.19,18.27,5.29|",
            [(5, 6), (8, 9), (18, 19)],
        ),
        (
            "NC(=O)c1ccc(-c2nc(-c3ccccn3)c(-c3ccc4c(c3)OCO4)[nH]2)cc1 |wU:9.16,16.28,6.30|",
            [(6, 7), (9, 10), (16, 17)],
        ),
        (
            "OCc1ccc(-c2nc(-c3ccccn3)c(-c3ccc4c(c3)OCO4)[nH]2)cc1 |wU:8.15,15.27,5.29|",
            [(5, 6), (8, 9), (15, 16)],
        ),
    ];
    for (input, expected) in inputs {
        let mol = parse_cxsmiles(input).unwrap().mol;
        let mut actual: Vec<_> = mol
            .atropisomers()
            .into_iter()
            .map(|(idx, _)| {
                let b = mol.bond(idx);
                assert_eq!(mol.atropisomer_rdkit_clockwise(idx), Some(true));
                (b.atom1.0.min(b.atom2.0), b.atom1.0.max(b.atom2.0))
            })
            .collect();
        actual.sort_unstable();
        assert_eq!(actual, expected, "{input}");
    }
}

#[test]
fn cx_wedge_on_kekule_double_is_rechecked_after_aromatization() {
    // The direction at bond 9.10 is on a Kekule double in the input but
    // is aromatic after RDKit sanitization. It can then nominate axis 4-9.
    let input = "OC(=O)C1=C(C=CC=C1)C2=C3C=CC(=O)C(=C3OC4=C2C=CC(=C4Br)O)Br |wD:9.10,10.17,1.0|";
    let mol = parse_cxsmiles(input).unwrap().mol;
    let mut actual: Vec<_> = mol
        .atropisomers()
        .into_iter()
        .map(|(idx, _)| {
            let b = mol.bond(idx);
            (
                (b.atom1.0.min(b.atom2.0), b.atom1.0.max(b.atom2.0)),
                mol.atropisomer_rdkit_clockwise(idx),
            )
        })
        .collect();
    actual.sort_unstable_by_key(|x| x.0);
    assert_eq!(actual, [((1, 3), Some(true)), ((4, 9), Some(false))]);
}
#[test]
fn cx_coordinates_follow_emitted_atom_order_and_waves() {
    let input = "CC(O)F |(1,2,3;4,5,6;7,8,9;10,11,12),w:1.0|";
    let (cx, origins) = parse_cxsmiles_with_wavy_origins(input).unwrap();
    let points = cx_coordinates(input, cx.mol.atom_count()).unwrap().unwrap();
    let (_, order) = write_with_atom_order(&cx.mol);
    let output = write_cxsmiles_with_coordinates(&cx, &origins, Some(&points)).unwrap();
    let (reparsed, waves) = parse_cxsmiles_with_wavy_origins(&output).unwrap();
    let after = cx_coordinates(&output, reparsed.mol.atom_count())
        .unwrap()
        .unwrap();
    for (i, atom) in order.iter().enumerate() {
        assert_eq!(after[i], points[atom.0 as usize]);
    }
    assert_eq!(waves.len(), 1);
    assert!(waves[0].is_some());
    assert!(write_cxsmiles_with_coordinates(&cx, &origins, Some(&points[..3])).is_err());
}

#[test]
fn cx_coordinate_validation_and_wedge_detection() {
    assert!(cx_coordinates("CC |(1,2,3)|", 2).is_err());
    assert!(cx_coordinates("C |(nan,0,0)|", 1).is_err());
    assert!(cx_coordinates("C |(oops,0,0)|", 1).is_err());
    assert!(cx_coordinates("C |(1,2)|", 1).is_err());
    let v = cx_coordinates("C |(1,2,)|", 1).unwrap().unwrap();
    assert_eq!(v[0], Point3::new(1.0, 2.0, 0.0));
    let mol = parse("CC").unwrap();
    assert_eq!(
        cx_wedges("CC |(0,0,0;1,0,0),wU:0.0|", &mol).unwrap().len(),
        1
    );
    assert!(cx_wedges("CC |$wU:0.0;$|", &mol).unwrap().is_empty());
    assert!(cx_wedges("CC |wU:2.0|", &mol).is_err());
    assert!(cx_wedges("CC |wU:0.0,wD:1.0|", &mol).is_err());
}
#[test]
fn cx_coordinates_are_reordered_for_a_reordered_graph() {
    use chematic_core::{Atom, Element, MoleculeBuilder};
    let mut builder = MoleculeBuilder::new();
    let c = builder.add_atom(Atom::new(Element::C));
    let o = builder.add_atom(Atom::new(Element::O));
    let f = builder.add_atom(Atom::new(Element::F));
    let n = builder.add_atom(Atom::new(Element::N));
    let wedge_bond = builder.add_bond(c, n, BondOrder::Single).unwrap();
    builder.add_bond(c, f, BondOrder::Single).unwrap();
    builder.add_bond(c, o, BondOrder::Single).unwrap();
    let cx = CxSmiles::new(builder.build());
    let points: Vec<_> = (0..4).map(|i| Point3::new(i as f64, 0.0, 0.0)).collect();
    let (_, order) = write_with_atom_order(&cx.mol);
    assert_ne!(order, vec![c, o, f, n]);
    let wedges = [CxWedge {
        atom: n,
        bond: wedge_bond,
        up: false,
    }];
    let output = write_cxsmiles_with_geometry(&cx, &[], Some(&points), &wedges).unwrap();
    let parsed = parse_cxsmiles(&output).unwrap();
    let after_wedges = cx_wedges(&output, &parsed.mol).unwrap();
    assert_eq!(after_wedges.len(), 1);
    let mapped_wedge = after_wedges[0];
    assert_eq!(order[mapped_wedge.atom.0 as usize], n);
    let mapped_bond = parsed.mol.bond(mapped_wedge.bond);
    let ends = [
        order[mapped_bond.atom1.0 as usize],
        order[mapped_bond.atom2.0 as usize],
    ];
    assert!(ends.contains(&c) && ends.contains(&n));
    assert!(!mapped_wedge.up);
    let after = cx_coordinates(&output, 4).unwrap().unwrap();
    for (i, atom) in order.iter().enumerate() {
        assert_eq!(after[i], points[atom.0 as usize]);
    }
}
#[test]
fn cx_enhanced_groups_preserve_members_and_reject_parser_loss() {
    let input = "C[C@H](F)C(O)Cl |&1:1,w:3.3|";
    let (cx, origins) = parse_cxsmiles_with_wavy_origins(input).unwrap();
    cx_validate_stereo_groups(input, &cx.mol).unwrap();
    let output = write_cxsmiles_with_geometry(&cx, &origins, None, &[]).unwrap();
    let (again, _) = parse_cxsmiles_with_wavy_origins(&output).unwrap();
    assert_eq!(again.mol.stereo_groups(), cx.mol.stereo_groups());
    let conflict = "C[C@H](F)[C@H](O)Cl |&1:1,3,w:3.3|";
    let (cx, _) = parse_cxsmiles_with_wavy_origins(conflict).unwrap();
    assert!(cx_validate_stereo_groups(conflict, &cx.mol).is_err());
    let unconfigured = "C[C@H](F)C(O)Cl |&1:1,3|";
    let (cx, origins) = parse_cxsmiles_with_wavy_origins(unconfigured).unwrap();
    assert!(write_cxsmiles_with_geometry(&cx, &origins, None, &[]).is_err());
    let invalid = "C[C@H](F)C(O)Cl |&1:99|";
    let (cx, _) = parse_cxsmiles_with_wavy_origins(invalid).unwrap();
    assert!(cx_validate_stereo_groups(invalid, &cx.mol).is_err());
}
#[test]
fn cx_enhanced_group_atom_follows_reordered_graph() {
    use chematic_core::{Atom, Chirality, Element, MoleculeBuilder};
    let mut builder = MoleculeBuilder::new();
    let first = builder.add_atom(Atom::new(Element::C));
    let oxygen = builder.add_atom(Atom::new(Element::O));
    let fluorine = builder.add_atom(Atom::new(Element::F));
    let mut center = Atom::new(Element::C);
    center.chirality = Chirality::Clockwise;
    let center = builder.add_atom(center);
    builder.add_bond(first, center, BondOrder::Single).unwrap();
    builder
        .add_bond(center, fluorine, BondOrder::Single)
        .unwrap();
    builder.add_bond(center, oxygen, BondOrder::Single).unwrap();
    let mut mol = builder.build();
    mol.set_stereo_groups(vec![StereoGroup::new(
        StereoGroupKind::And(1),
        vec![center],
    )]);
    let cx = CxSmiles::new(mol);
    let (_, order) = write_with_atom_order(&cx.mol);
    assert_ne!(order, vec![first, oxygen, fluorine, center]);
    let output = write_cxsmiles_with_geometry(&cx, &[], None, &[]).unwrap();
    let parsed = parse_cxsmiles(&output).unwrap();
    let group = &parsed.mol.stereo_groups()[0];
    assert_eq!(group.kind, StereoGroupKind::And(1));
    assert_eq!(order[group.atom_indices[0].0 as usize], center);
}
