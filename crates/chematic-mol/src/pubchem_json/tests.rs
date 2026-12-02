use super::*;

fn molecule_error(c: &PubchemCompound) -> String {
    match c.to_molecule() {
        Ok(_) => String::new(),
        Err(e) => e.to_string(),
    }
}

const NUMERIC: &str = r#"{"PC_Compounds": [{
  "id": {"id": {"cid": 5793}},
  "atoms": {"aid": [1, 2, 3, 4], "element": [11, 9, 6, 255],
            "charge": [{"aid": 1, "value": 1}, {"aid": 2, "value": -1}],
            "isotope": [{"aid": 3, "value": 13}],
            "radical": [{"aid": 3, "type": 2}]},
  "bonds": {"aid1": [1, 3], "aid2": [2, 4], "order": [7, 1]},
  "coords": [{"type": [1, 5, 255], "aid": [4, 3, 2, 1],
              "conformers": [{"x": [4, 3, 2, 1], "y": [0, 0, 0, 0.5]}]},
             {"type": [2], "aid": [1, 2, 3, 4],
              "conformers": [{"x": [1, 2, 3, 4], "y": [0, 0, 0, 0], "z": [1, 1, 1, 1]}]}],
  "charge": 0,
  "props": [{"urn": {"label": "SMILES"}, "value": {"sval": "x"}}]
}]}"#;

const NAMED: &str = r#"{"atoms": {"aid": [1, 2, 3], "element": ["o", "c", "lp"]},
  "bonds": {"aid1": [1], "aid2": [2], "order": ["double"]},
  "stereo": [], "charge": 0}"#;

#[test]
fn writer_preserves_and_edits_multiple_coordinate_sets() {
    let mut record = parse_pubchem_json(NUMERIC).unwrap().remove(0);
    record.conformers[0].positions[0] = [8.0, 9.0, 0.0];
    record.conformers[1].positions[3] = [7.0, 6.0, 5.0];
    let output = write_pubchem_json(&[record.clone()]).unwrap();
    let roundtrip = parse_pubchem_json(&output).unwrap().remove(0);
    assert_eq!(roundtrip.conformers, record.conformers);
    assert_eq!(roundtrip.atoms, record.atoms);
    assert_eq!(roundtrip.bonds, record.bonds);
    assert_eq!(roundtrip.source["props"], record.source["props"]);
}

#[test]
fn reads_numeric_codes_and_builds_a_molecule() {
    let c = parse_pubchem_json(NUMERIC).unwrap();
    assert_eq!(c.len(), 1);
    let c = &c[0];
    assert_eq!(c.cid, Some(5793));
    assert_eq!(c.atoms[0].atomic_number, Some(11));
    assert_eq!(c.atoms[3].atomic_number, None);
    assert_eq!((c.atoms[0].charge, c.atoms[1].charge), (1, -1));
    assert_eq!(c.atoms[2].isotope, Some(13));
    assert_eq!(c.atoms[2].radical, Some(2));
    assert_eq!(c.bonds[0].order, 7);
    assert_eq!(c.total_charge, Some(0));
    assert_eq!(c.conformers.len(), 2);
    assert!(c.conformers[0].two_d);
    assert_eq!(c.conformers[0].positions[0], [1.0, 0.5, 0.0]);
    assert_eq!(c.conformers[1].positions[3], [4.0, 0.0, 1.0]);
    assert_eq!(c.source["props"][0]["value"]["sval"], "x");
    let mol = c.to_molecule().unwrap();
    assert_eq!(mol.atom_count(), 4);
    assert_eq!(mol.bond_count(), 2);
    assert_eq!(c.to_json()["atoms"][2]["isotope"], 13);
    assert!(c.to_json()["smiles"].as_str().unwrap().contains("Na+"));
    let mut unknown = c.clone();
    unknown.bonds[1].order = 255;
    let json = unknown.to_json();
    assert!(json["smiles"].is_null());
    assert!(json["molecule_error"].as_str().unwrap().contains("255"));
}

#[test]
fn reads_enum_names_and_a_bare_compound() {
    let c = &parse_pubchem_json(NAMED).unwrap()[0];
    assert_eq!(c.cid, None);
    assert_eq!(
        c.atoms.iter().map(|a| a.atomic_number).collect::<Vec<_>>(),
        [Some(8), Some(6), None]
    );
    assert_eq!(c.bonds[0].order, 2);
    assert!(c.conformers.is_empty());
    let named = r#"{"atoms": {"aid": [1], "element": ["c"],
        "radical": [{"aid": 1, "type": "triplet"}]},
        "coords": [{"type": ["twod"], "aid": [1], "conformers": [{"x": [1], "y": [2]}]}]}"#;
    let c = &parse_pubchem_json(named).unwrap()[0];
    assert_eq!(c.atoms[0].radical, Some(3));
    assert!(c.conformers[0].two_d);
    let empty = parse_pubchem_json(r#"{"PC_Compounds": [{"id": {}, "props": []}]}"#).unwrap();
    assert!(empty[0].atoms.is_empty() && empty[0].bonds.is_empty());
}

#[test]
fn rejects_ambiguous_or_out_of_range_per_atom_ids() {
    for (field, value) in [("charge", "1"), ("isotope", "13"), ("radical", "2")] {
        let prop = if field == "radical" { "type" } else { "value" };
        let record = |entries: &str| {
            format!(r#"{{"atoms":{{"aid":[1],"element":[6],"{field}":[{entries}]}}}}"#)
        };
        let duplicate = format!(r#"{{"aid":1,"{prop}":{value}}},{{"aid":1,"{prop}":{value}}}"#);
        assert!(
            parse_pubchem_json(&record(&duplicate))
                .unwrap_err()
                .to_string()
                .contains("duplicate")
        );
        let overflow = format!(r#"{{"aid":4294967297,"{prop}":{value}}}"#);
        assert!(parse_pubchem_json(&record(&overflow)).is_err());
    }
}

#[test]
fn rejects_duplicate_coordinate_atom_ids() {
    let source = r#"{"atoms":{"aid":[1],"element":[6]},"coords":[{"type":[1],"aid":[1,1],"conformers":[{"x":[0,5],"y":[0,0]}]}]}"#;
    assert!(
        parse_pubchem_json(source)
            .unwrap_err()
            .to_string()
            .contains("coords.aid values are not unique")
    );
}

#[test]
fn molecule_refuses_unknown_orders_and_bad_values() {
    let mut c = parse_pubchem_json(NUMERIC).unwrap().remove(0);
    for (code, ok) in [(2, true), (3, true), (4, true), (5, true), (6, true)] {
        c.bonds[1].order = code;
        assert_eq!(c.to_molecule().is_ok(), ok);
    }
    c.bonds[1].order = 255;
    assert!(molecule_error(&c).contains("code 255"));
    c.bonds[1].order = 1;
    c.atoms[0].charge = 1000;
    assert!(molecule_error(&c).contains("charge out of range"));
    c.atoms[0].charge = 0;
    c.atoms[2].isotope = Some(70_000);
    assert!(molecule_error(&c).contains("isotope"));
    c.atoms[2].isotope = None;
    c.bonds.push(c.bonds[0].clone());
    assert!(c.to_molecule().is_err());
}

#[test]
fn refuses_bad_records() {
    let msg = |text: &str| parse_pubchem_json(text).unwrap_err().to_string();
    let one = |body: &str| format!(r#"{{"PC_Compounds": [{body}]}}"#);
    assert!(msg("{").contains("PubChem JSON:"));
    assert!(msg("{}").contains("expected a PC_Compounds array"));
    assert!(msg(r#"{"PC_Compounds": 1}"#).contains("must be an array"));
    assert!(msg(&one("1")).contains("compound 0: compound must be an object"));
    assert!(msg(&one(r#"{"atoms": {}}"#)).contains("missing atoms.aid"));
    assert!(msg(&one(r#"{"atoms": {"aid": [1]}}"#)).contains("atoms.element must be"));
    assert!(msg(&one(r#"{"atoms": {"aid": [1], "element": []}}"#)).contains("differ in length"));
    assert!(msg(&one(r#"{"atoms": {"aid": [1, 1], "element": [6, 6]}}"#)).contains("not unique"));
    assert!(msg(&one(r#"{"atoms": {"aid": [-1], "element": [6]}}"#)).contains("unsigned"));
    assert!(msg(&one(r#"{"atoms": {"aid": [1], "element": [200]}}"#)).contains("unknown element"));
    assert!(msg(&one(r#"{"atoms": {"aid": [1], "element": ["qq"]}}"#)).contains("unknown element"));
    assert!(msg(&one(r#"{"atoms": {"aid": [1], "element": [""]}}"#)).contains("unknown element"));
    assert!(msg(&one(r#"{"atoms": {"aid": [1], "element": [true]}}"#)).contains("unknown element"));
    let atoms = r#""atoms": {"aid": [1, 2], "element": [6, 6]"#;
    assert!(
        msg(&one(&format!(
            r#"{{{atoms}, "charge": [{{"aid": 9, "value": 1}}]}}}}"#
        )))
        .contains("known aid")
    );
    assert!(
        msg(&one(&format!(
            r#"{{{atoms}, "charge": [{{"aid": 1, "value": 1e10}}]}}}}"#
        )))
        .contains("known aid")
    );
    assert!(
        msg(&one(&format!(
            r#"{{{atoms}, "charge": [{{"aid": 1, "value": 5000000000}}]}}}}"#
        )))
        .contains("out of range")
    );
    assert!(
        msg(&one(&format!(
            r#"{{{atoms}, "isotope": [{{"aid": 1, "value": -1}}]}}}}"#
        )))
        .contains("out of range")
    );
    assert!(
        msg(&one(&format!(
            r#"{{{atoms}, "radical": [{{"aid": 1, "type": -1}}]}}}}"#
        )))
        .contains("out of range")
    );
    assert!(
        msg(&one(&format!(r#"{{{atoms}, "charge": 1}}}}"#))).contains("charge must be an array")
    );
    let bonds = |b: &str| one(&format!(r#"{{{atoms}}}, "bonds": {b}}}"#));
    assert!(
        msg(&bonds(r#"{"aid1": [1], "aid2": [2], "order": [9]}"#)).contains("unknown bond order 9")
    );
    assert!(
        msg(&bonds(r#"{"aid1": [1], "aid2": [2], "order": ["half"]}"#))
            .contains("unknown bond order")
    );
    assert!(
        msg(&bonds(r#"{"aid1": [1], "aid2": [2], "order": [null]}"#))
            .contains("unknown bond order")
    );
    assert!(msg(&bonds(r#"{"aid1": [1], "aid2": [2, 1]}"#)).contains("differ in length"));
    assert!(msg(&bonds(r#"{"aid1": [1], "aid2": [1]}"#)).contains("two different atoms"));
    assert!(msg(&bonds(r#"{"aid1": [1], "aid2": [7]}"#)).contains("two different atoms"));
    assert!(msg(&bonds(r#"{"aid1": [1, 2], "aid2": [2, 1]}"#)).contains("listed twice"));
    assert_eq!(
        parse_pubchem_json(&bonds(r#"{"aid1": [1], "aid2": [2]}"#)).unwrap()[0].bonds[0].order,
        1
    );
    let coords = |c: &str| one(&format!(r#"{{{atoms}}}, "coords": {c}}}"#));
    assert!(msg(&coords("1")).contains("coords must be an array"));
    assert!(msg(&coords(r#"[{"aid": [1, 2]}]"#)).contains("coords.type must be"));
    assert!(msg(&coords(r#"[{"type": [1], "aid": [1, 3]}]"#)).contains("aid 3 is not an atom"));
    assert!(
        msg(&coords(
            r#"[{"type": [1], "aid": [1, 2], "conformers": 1}]"#
        ))
        .contains("conformers must be")
    );
    assert!(
        msg(&coords(
            r#"[{"type": [1], "aid": [1, 2], "conformers": [{"y": [0, 0]}]}]"#
        ))
        .contains("without x")
    );
    assert!(
        msg(&coords(
            r#"[{"type": [1], "aid": [1, 2], "conformers": [{"x": [0, 0]}]}]"#
        ))
        .contains("without y")
    );
    assert!(
        msg(&coords(
            r#"[{"type": [1], "aid": [1, 2], "conformers": [{"x": [0], "y": [0, 0]}]}]"#
        ))
        .contains("1 values for 2 atoms")
    );
    assert!(
        msg(&coords(
            r#"[{"type": [1], "aid": [1, 2], "conformers": [{"x": [0, "a"], "y": [0, 0]}]}]"#
        ))
        .contains("must hold numbers")
    );
    assert!(
        msg(&coords(
            r#"[{"type": [1], "aid": [1], "conformers": [{"x": [0], "y": [0]}]}]"#
        ))
        .contains("without coordinates")
    );
    assert!(
        parse_pubchem_json(&coords(r#"[{"type": [2], "aid": [1, 2]}]"#)).unwrap()[0]
            .conformers
            .is_empty()
    );
    assert!(
        msg(&one(&format!(r#"{{{atoms}}}, "charge": "x"}}"#)))
            .contains("charge must be an integer")
    );
    let small = PubchemJsonLimits {
        max_input_bytes: 5,
        ..PubchemJsonLimits::default()
    };
    assert_eq!(
        parse_pubchem_json_with_limits(NUMERIC, &small)
            .unwrap_err()
            .to_string(),
        "PubChem JSON: input byte limit exceeded"
    );
    let few = PubchemJsonLimits {
        max_compounds: 0,
        ..PubchemJsonLimits::default()
    };
    assert!(
        parse_pubchem_json_with_limits(NUMERIC, &few)
            .unwrap_err()
            .to_string()
            .contains("compound limit")
    );
    let tiny = PubchemJsonLimits {
        max_atoms: 3,
        ..PubchemJsonLimits::default()
    };
    assert!(
        parse_pubchem_json_with_limits(NUMERIC, &tiny)
            .unwrap_err()
            .to_string()
            .contains("atom limit")
    );
}

#[test]
fn writer_refuses_unsupported_edits_and_malformed_sources() {
    let msg = |records: &[PubchemCompound]| write_pubchem_json(records).unwrap_err().to_string();
    let base = parse_pubchem_json(NUMERIC).unwrap().remove(0);

    let mut charged = base.clone();
    charged.total_charge = Some(1);
    assert!(msg(&[charged]).contains("unsupported changes"));

    let mut flat = base.clone();
    flat.conformers[0].positions[0][2] = 1.0;
    assert!(msg(&[flat]).contains("z positions"));

    let mut swapped = base.clone();
    swapped.conformers[0].two_d = false;
    assert!(msg(&[swapped]).contains("dimension or atom count"));

    let mut infinite = base.clone();
    infinite.conformers[1].positions[0][0] = f64::INFINITY;
    assert!(msg(&[infinite]).contains("finite"));

    // A record without coordinates round-trips unchanged.
    let bare = parse_pubchem_json(NAMED).unwrap();
    let output = write_pubchem_json(&bare).unwrap();
    assert_eq!(
        parse_pubchem_json(&output).unwrap()[0].source,
        bare[0].source
    );

    let one_atom = |coords: &str| {
        parse_pubchem_json(&format!(
            r#"{{"atoms":{{"aid":[1],"element":[6]}},"coords":{coords}}}"#
        ))
        .unwrap()
        .remove(0)
    };
    let mut no_y = one_atom(r#"[{"type":[2],"aid":[1],"conformers":[{"x":[0],"y":[0],"z":[0]}]}]"#);
    no_y.source["coords"][0]["conformers"][0]
        .as_object_mut()
        .unwrap()
        .remove("y");
    assert!(write_pubchem_json(&[no_y]).is_err());

    let mut bad_axis =
        one_atom(r#"[{"type":[2],"aid":[1],"conformers":[{"x":[0],"y":[0],"z":[0]}]}]"#);
    bad_axis.source["coords"][0]["conformers"][0]["x"] = serde_json::json!(0);
    assert!(write_pubchem_json(&[bad_axis]).is_err());

    let mut no_aid =
        one_atom(r#"[{"type":[2],"aid":[1],"conformers":[{"x":[0],"y":[0],"z":[0]}]}]"#);
    no_aid.source["coords"][0]
        .as_object_mut()
        .unwrap()
        .remove("aid");
    assert!(write_pubchem_json(&[no_aid]).is_err());

    let mut extra_set =
        one_atom(r#"[{"type":[2],"aid":[1],"conformers":[{"x":[0],"y":[0],"z":[0]}]}]"#);
    extra_set.conformers.clear();
    assert!(write_pubchem_json(&[extra_set]).is_err());

    let mut lost = one_atom(r#"[{"type":[2],"aid":[1],"conformers":[{"x":[0],"y":[0],"z":[0]}]}]"#);
    lost.source.as_object_mut().unwrap().remove("coords");
    assert!(write_pubchem_json(&[lost]).is_err());
}

#[test]
fn writer_refuses_changed_source_shape() {
    let base = parse_pubchem_json(NUMERIC).unwrap().remove(0);
    let mut two = base.clone();
    two.source = serde_json::json!({"PC_Compounds": [base.source.clone(), base.source.clone()]});
    assert!(write_pubchem_json(&[two]).is_err());
    let mut no_coords = base.clone();
    no_coords.source.as_object_mut().unwrap().remove("coords");
    assert!(write_pubchem_json(&[no_coords]).is_err());
    let mut extra = base.clone();
    extra.conformers.push(extra.conformers[0].clone());
    assert!(write_pubchem_json(&[extra]).is_err());
}
