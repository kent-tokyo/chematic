use super::*;

#[test]
fn named_enum_values_match_their_numeric_codes() {
    for (tag, pairs) in [
        (
            "PC-Element",
            vec![
                (1, "h"),
                (6, "c"),
                (252, "lp"),
                (253, "r"),
                (254, "d"),
                (255, "a"),
            ],
        ),
        (
            "PC-BondType",
            vec![
                (1, "single"),
                (2, "double"),
                (3, "triple"),
                (4, "quadruple"),
                (5, "dative"),
                (6, "complex"),
                (7, "ionic"),
                (255, "unknown"),
            ],
        ),
        (
            "PC-CoordinateType",
            vec![
                (1, "twod"),
                (2, "threed"),
                (3, "submitted"),
                (4, "experimental"),
                (5, "computed"),
                (6, "standardized"),
                (7, "augmented"),
                (8, "aligned"),
                (9, "compact"),
                (10, "units-angstroms"),
                (11, "units-nanometers"),
                (12, "units-pixel"),
                (13, "units-points"),
                (14, "units-stdbonds"),
                (255, "units-unknown"),
            ],
        ),
    ] {
        let children = pairs
            .iter()
            .map(|(code, name)| format!("<{tag} value=\"{name}\">{code}</{tag}>"))
            .collect::<String>();
        let source = format!("<list>{children}</list>");
        let xml = Document::parse(&source).unwrap();
        assert_eq!(
            numbers(xml.root_element(), tag).unwrap(),
            pairs.iter().map(|p| p.0).collect::<Vec<_>>()
        );
        let mismatch = format!("<list><{tag} value=\"wrong\">1</{tag}></list>");
        assert!(numbers(Document::parse(&mismatch).unwrap().root_element(), tag).is_err());
        let unknown = format!("<list><{tag} value=\"unknown\">999</{tag}></list>");
        assert!(numbers(Document::parse(&unknown).unwrap().root_element(), tag).is_err());
    }
}

#[test]
fn radical_names_codes_and_duplicate_atom_ids_are_checked() {
    let entries = [
        (1, "singlet"),
        (2, "doublet"),
        (3, "triplet"),
        (4, "quartet"),
        (5, "quintet"),
        (6, "hextet"),
        (7, "heptet"),
        (8, "octet"),
        (255, "none"),
    ];
    let body = entries.iter().enumerate().map(|(i,(code,name))| format!("<PC-AtomRadical><PC-AtomRadical_aid>{}</PC-AtomRadical_aid><PC-AtomRadical_type value=\"{}\">{}</PC-AtomRadical_type></PC-AtomRadical>",i+1,name,code)).collect::<String>();
    let source = format!("<PC-Atoms_radical>{body}</PC-Atoms_radical>");
    let xml = Document::parse(&source).unwrap();
    assert_eq!(
        radical_projection(xml.root_element()).unwrap().len(),
        entries.len()
    );
    let mismatch = source.replace("value=\"singlet\">1", "value=\"doublet\">1");
    assert!(radical_projection(Document::parse(&mismatch).unwrap().root_element()).is_err());
    let duplicate = source.replace(
        "<PC-AtomRadical_aid>2</PC-AtomRadical_aid>",
        "<PC-AtomRadical_aid>1</PC-AtomRadical_aid>",
    );
    assert!(radical_projection(Document::parse(&duplicate).unwrap().root_element()).is_err());
}

#[test]
fn xml_nodes_reject_duplicate_and_invalid_scalars() {
    for source in ["<root><x>1</x><x>2</x></root>", "<root><x>1</x><x/></root>"] {
        assert!(one(Document::parse(source).unwrap().root_element(), "x").is_err());
    }
    for source in ["<x/>", "<x><nested/></x>", "<x>1<nested/>2</x>"] {
        assert!(scalar(Document::parse(source).unwrap().root_element()).is_err());
    }
    let doc = Document::parse("<list><Unexpected value=\"bad\">1</Unexpected></list>").unwrap();
    assert!(numbers(doc.root_element(), "Unexpected").is_err());
    let doc = Document::parse("<list><n>NaN</n></list>").unwrap();
    assert!(reals(doc.root_element(), "n").is_err());
}

#[test]
fn serde_rejects_unknown_and_non_object_structure_records() {
    for atom in [
        serde_json::json!(1),
        serde_json::json!({"aid":1,"atomic_number":6,"surprise":1}),
    ] {
        let input = serde_json::json!({"cid":null,"atoms":[atom],"bonds":[],"total_charge":null,"conformers":[]});
        assert!(serde_json::from_value::<PubchemXmlCompound>(input).is_err());
    }
    let input = serde_json::json!({"cid":null,"atoms":[],"bonds":[{"aid1":1,"aid2":2,"order":1,"surprise":1}],"total_charge":null,"conformers":[]});
    assert!(serde_json::from_value::<PubchemXmlCompound>(input).is_err());
}

#[test]
fn malformed_scalar_and_enum_values_are_rejected() {
    let empty = Document::parse("<x>  </x>").unwrap();
    assert!(scalar(empty.root_element()).is_err());
    let nonfinite = Document::parse("<list><x>NaN</x></list>").unwrap();
    assert!(reals(nonfinite.root_element(), "x").is_err());
    let unexpected = Document::parse("<list><unknown value=\"one\">1</unknown></list>").unwrap();
    assert!(numbers(unexpected.root_element(), "unknown").is_err());
    let unknown_radical = Document::parse("<list><PC-AtomRadical><PC-AtomRadical_aid>1</PC-AtomRadical_aid><PC-AtomRadical_type value=\"unknown\">99</PC-AtomRadical_type></PC-AtomRadical></list>").unwrap();
    assert!(radical_projection(unknown_radical.root_element()).is_err());
}
