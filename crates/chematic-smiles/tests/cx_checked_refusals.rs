//! Refusal and pass-through paths of the checked CXSMILES helpers.

use chematic_core::{BondOrder, StereoGroupKind};
use chematic_smiles::cx::{
    cx_atom_values, cx_coordinates, cx_validate_atom_metadata, cx_validate_bond_fields,
    cx_validate_known_fields, cx_validate_stereo_groups, cx_wedges,
    parse_cxsmiles_with_wavy_origins, write_cxsmiles_with_atom_values,
    write_cxsmiles_with_geometry,
};
use chematic_smiles::{parse, parse_cxsmiles};

#[test]
fn plain_smiles_without_cx_block_passes_every_checked_helper() {
    let mol = parse("CCO").unwrap();
    assert_eq!(cx_validate_bond_fields("CCO", &mol), Ok(()));
    assert_eq!(cx_validate_atom_metadata("CCO", 3), Ok(()));
    assert_eq!(cx_validate_stereo_groups("CCO", &mol), Ok(()));
    assert_eq!(cx_atom_values("CCO", 3), Ok(None));
    assert_eq!(cx_coordinates("CCO", 3), Ok(None));
    assert!(cx_wedges("CCO", &mol).unwrap().is_empty());
    assert_eq!(cx_validate_known_fields("CCO"), Ok(()));
}

#[test]
fn coordinates_require_a_leading_block_and_a_separator() {
    assert_eq!(cx_coordinates("CC |w:0.0|", 2), Ok(None));
    assert!(cx_coordinates("CC |(0,0,0;1,0,0)x|", 2).is_err());
    assert!(cx_coordinates("CC |(0,0,0;1,0,0|", 2).is_err());
    assert!(cx_coordinates("CC |(0,0;1,0,0)|", 2).is_err());
    let points = cx_coordinates("CC |(,,;1.5,,)|", 2).unwrap().unwrap();
    assert_eq!(points.len(), 2);
    assert_eq!(points[1].x, 1.5);
}

#[test]
fn dative_fields_keep_the_donor_and_reject_mismatches() {
    let input = "N[Cu] |C:0.0|";
    let cx = parse_cxsmiles(input).unwrap();
    let (_, bond) = cx.mol.bonds().next().unwrap();
    assert_eq!(bond.order, BondOrder::Dative);
    assert_eq!(cx_validate_bond_fields(input, &cx.mol), Ok(()));

    // A continuation entry, a donor that is the bond's other end, and
    // malformed pairs leave the molecule unchanged instead of panicking.
    for lenient in [
        "N[Cu].N[Cu] |C:0.0,2.1|",
        "N[Cu] |C:1.0|",
        "N[Cu] |C:x.0|",
        "N[Cu] |C:0.9|",
    ] {
        assert!(parse_cxsmiles(lenient).is_ok(), "{lenient}");
    }

    let plain = parse("N[Cu]").unwrap();
    for refused in [
        "N[Cu] |C:0.0|",
        "N[Cu] |C:0.5|",
        "N[Cu] |C:a.0|",
        "N[Cu] |C:0.b|",
        "N[Cu] |C:0|",
    ] {
        assert!(
            cx_validate_bond_fields(refused, &plain).is_err(),
            "{refused}"
        );
    }
    assert!(cx_validate_bond_fields("N[Cu] |C:0.0,0.0|", &cx.mol).is_err());
}

#[test]
fn zero_and_wavy_fields_reject_entries_the_graph_does_not_hold() {
    let plain = parse("CC").unwrap();
    assert!(cx_validate_bond_fields("CC |Z:0|", &plain).is_err());
    let zero = parse_cxsmiles("C~C |Z:0|").unwrap();
    assert!(cx_validate_bond_fields("C~C |Z:0,0|", &zero.mol).is_err());
    assert!(cx_validate_bond_fields("C~C |Z:x|", &zero.mol).is_err());

    let chain = parse("CCC").unwrap();
    assert!(cx_validate_bond_fields("CCC |w:2.0|", &chain).is_err());
    assert!(cx_validate_bond_fields("CCC |w:0.5|", &chain).is_err());
    assert!(cx_validate_bond_fields("CCC |w:0.1|", &chain).is_err());
    assert!(cx_validate_bond_fields("CCC |w:0.0,1|", &chain).is_err());
}

#[test]
fn wedges_reject_bad_pairs_and_unsupported_bonds() {
    let mol = parse("C[C@H](O)F").unwrap();
    assert!(cx_wedges("C[C@H](O)F |wU:1.0,1.0|", &mol).is_err());
    assert!(cx_wedges("C[C@H](O)F |wU:3.0|", &mol).is_err());
    assert!(cx_wedges("C[C@H](O)F |wU:1.9|", &mol).is_err());
    assert!(cx_wedges("C[C@H](O)F |wD:x.0|", &mol).is_err());
    assert_eq!(cx_wedges("C[C@H](O)F |wU:1.0,1.1|", &mol).unwrap().len(), 2);
}

#[test]
fn geometry_writer_rejects_wedges_it_cannot_place() {
    use chematic_core::{AtomIdx, BondIdx};
    use chematic_smiles::cx::CxWedge;
    let (cx, origins) = parse_cxsmiles_with_wavy_origins("C=CC").unwrap();
    let wedge = |atom, bond| CxWedge {
        atom: AtomIdx(atom),
        bond: BondIdx(bond),
        up: true,
    };
    for wedges in [
        vec![wedge(0, 0)],
        vec![wedge(0, 9)],
        vec![wedge(2, 0)],
        vec![wedge(1, 1), wedge(1, 1)],
    ] {
        assert!(
            write_cxsmiles_with_geometry(&cx, &origins, None, &wedges).is_err(),
            "{wedges:?}"
        );
    }
    assert!(write_cxsmiles_with_geometry(&cx, &origins, None, &[wedge(1, 1)]).is_ok());
}

#[test]
fn stereo_groups_must_survive_parsing() {
    let input = "C[C@H](O)F |a:1|";
    let cx = parse_cxsmiles(input).unwrap();
    assert_eq!(cx_validate_stereo_groups(input, &cx.mol), Ok(()));
    assert!(cx_validate_stereo_groups("C[C@H](O)F |a:9|", &cx.mol).is_err());
    assert!(cx_validate_stereo_groups("C[C@H](O)F |o1:1|", &cx.mol).is_err());
    let plain = parse("C[C@H](O)F").unwrap();
    assert!(cx_validate_stereo_groups(input, &plain).is_err());
}

#[test]
fn geometry_writer_emits_group_kinds_and_radicals() {
    for (input, kind) in [
        ("C[C@H](O)F |a:1|", StereoGroupKind::Absolute),
        ("C[C@H](O)F |o1:1|", StereoGroupKind::Or(1)),
        ("C[C@H](O)F |&1:1|", StereoGroupKind::And(1)),
    ] {
        let (cx, origins) = parse_cxsmiles_with_wavy_origins(input).unwrap();
        let output = write_cxsmiles_with_geometry(&cx, &origins, None, &[]).unwrap();
        let back = parse_cxsmiles(&output).unwrap();
        assert_eq!(back.mol.stereo_groups().len(), 1, "{output}");
        assert_eq!(back.mol.stereo_groups()[0].kind, kind, "{output}");
    }
    let (cx, origins) = parse_cxsmiles_with_wavy_origins("[CH2]C[CH2] |^1:0,2|").unwrap();
    let output = write_cxsmiles_with_geometry(&cx, &origins, None, &[]).unwrap();
    assert!(output.contains("^1:"), "{output}");
}

#[test]
fn atom_value_writer_checks_counts_and_conflicts() {
    let (cx, origins) = parse_cxsmiles_with_wavy_origins("CC").unwrap();
    assert!(write_cxsmiles_with_atom_values(&cx, &origins, None, &[], Some(&[None])).is_err());
    let values = [Some("v".to_owned()), None];
    let output = write_cxsmiles_with_atom_values(&cx, &origins, None, &[], Some(&values)).unwrap();
    assert_eq!(
        cx_atom_values(&output, 2).unwrap().unwrap(),
        values.to_vec()
    );
    let (props, origins) =
        parse_cxsmiles_with_wavy_origins("CC |atomProp:0.molFileValue.x|").unwrap();
    assert!(write_cxsmiles_with_atom_values(&props, &origins, None, &[], Some(&values)).is_err());
    assert!(cx_atom_values("CC |$_AV:&#x;$|", 2).is_err());
}

#[test]
fn lenient_parser_keeps_escaped_and_malformed_property_text() {
    let cx = parse_cxsmiles(r"CC |atomProp:0.k\.x.&#xz;\|").unwrap();
    assert_eq!(cx.atom_props.len(), 1);
    assert!(cx.atom_props[0].key.starts_with('k'));
    let cx = parse_cxsmiles(r"CC |atomProp:0.key.a\\b|").unwrap();
    assert_eq!(cx.atom_props[0].key, "key");
    let cx = parse_cxsmiles(r"CC |atomProp:0.k.&#xz;\q|").unwrap();
    assert!(cx.atom_props[0].value.ends_with('q'));
    assert!(parse_cxsmiles("CC |w:x.0,0.0|").is_ok());
}

#[test]
fn known_field_check_accepts_supported_groups_and_coordinates() {
    for input in [
        "C[C@H](O)F |o1:1,3|",
        "C[C@H](O)F |&1:1|",
        "CC |(0,0,0;1,0,0),w:0.0|",
        "CC |(0,0,0;1,0,0)|",
        "C~C |Z:0|",
    ] {
        assert_eq!(cx_validate_known_fields(input), Ok(()), "{input}");
    }
    assert!(cx_validate_known_fields("CC |(0,0,0;1,0,0)x|").is_err());
    assert!(cx_validate_known_fields("CC |(0,0,0|").is_err());
    assert!(cx_validate_known_fields("CC |q:0|").is_err());
}
