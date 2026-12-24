//! CDXML atom properties that change what an atom is: abnormal valence,
//! radicals, and node types that are not a plain carbon.

use chematic_mol::{HubOptions, hub_convert};

fn document(atom: &str) -> String {
    format!(
        "<?xml version=\"1.0\"?>\n<CDXML><page id=\"1\"><fragment id=\"2\">\n\
         <n id=\"3\" p=\"0 0\" {atom}/>\n<n id=\"4\" p=\"20 0\"/>\n\
         <b id=\"5\" B=\"3\" E=\"4\"/>\n</fragment></page></CDXML>"
    )
}

fn smiles(atom: &str, format: &str) -> Result<String, String> {
    let o = HubOptions::default();
    let mut text = document(atom);
    if format == "cdx" {
        text = hub_convert(&text, "cdxml", "cdx", &o).map_err(|e| e.to_string())?;
    }
    let out = hub_convert(&text, format, "smi", &o).map_err(|e| e.to_string())?;
    Ok(out.split_whitespace().next().unwrap_or("").to_string())
}

#[test]
fn abnormal_valence_and_radicals_set_the_hydrogen_count() {
    let same = |a: &str, b: &str| {
        let canonical = |s: &str| {
            hub_convert(s, "smi", "can", &HubOptions::default())
                .unwrap()
                .split_whitespace()
                .next()
                .unwrap()
                .to_string()
        };
        assert_eq!(canonical(a), canonical(b), "{a} {b}");
    };
    same(&smiles("AbnormalValence=\"yes\"", "cdxml").unwrap(), "[C]C");
    same(
        &smiles("AbnormalValence=\"yes\" NumHydrogens=\"2\"", "cdxml").unwrap(),
        "[CH2]C",
    );
    same(&smiles("Radical=\"Doublet\"", "cdxml").unwrap(), "[CH2]C");
    for radical in ["Singlet", "Triplet"] {
        let attribute = format!("Radical=\"{radical}\"");
        same(&smiles(&attribute, "cdxml").unwrap(), "[CH]C");
    }
}

#[test]
fn node_types_without_atoms_are_refused() {
    for node in [
        "NodeType=\"Nickname\"",
        "NodeType=\"Fragment\"",
        "NodeType=\"ElementList\"",
        "NodeType=\"ElementList\" ElementList=\"7 Xx\"",
    ] {
        assert!(smiles(node, "cdxml").is_err(), "{node}");
    }
}

#[test]
fn tolerant_parsing_keeps_them_as_dummy_atoms() {
    for node in ["NodeType=\"Nickname\"", "NodeType=\"ElementList\""] {
        let report = chematic_mol::parse_cdxml_all_with_report(
            &document(node),
            &chematic_mol::CdxmlParseOptions::default(),
            &chematic_mol::CdxmlParseLimits::default(),
        )
        .unwrap();
        let (molecule, _) = &report.molecules[0];
        assert!(molecule.atoms().any(|(_, a)| a.wildcard), "{node}");
        assert!(!report.diagnostics.is_empty(), "{node}");
    }
}

#[test]
fn cdx_input_follows_the_same_rules() {
    assert!(smiles("NodeType=\"Nickname\"", "cdx").is_err());
    assert_eq!(
        smiles("Element=\"8\"", "cdx"),
        smiles("Element=\"8\"", "cdxml")
    );
}

#[test]
fn element_lists_and_hydrogen_bonds_survive_binary_cdx() {
    let o = HubOptions::default();
    // Every value of the attributes that carry a query atom or a bond order.
    let values = |text: &str| {
        let mut found: Vec<String> = ["ElementList=\"", "GenericNickname=\"", "Order=\""]
            .iter()
            .flat_map(|key| {
                text.split(key)
                    .skip(1)
                    .filter_map(move |rest| Some(format!("{key}{}", rest.split('"').next()?)))
            })
            .collect();
        found.sort();
        found
    };
    for name in [
        "element-list.cdxml",
        "queries/qatom_notlist.cdxml",
        "queries/qbond_hydrogen.cdxml",
    ] {
        let path = format!(
            "{}/../../validation/rdkit_cdxml/{name}",
            env!("CARGO_MANIFEST_DIR")
        );
        let source = std::fs::read_to_string(path).unwrap();
        let direct = hub_convert(&source, "cdxml", "cdxml", &o).unwrap();
        let cdx = hub_convert(&source, "cdxml", "cdx", &o).unwrap();
        let back = hub_convert(&cdx, "cdx", "cdxml", &o).unwrap();
        assert_eq!(values(&back), values(&direct), "{name}");
    }
    // `G` in a single-structure document.
    let source = document("NodeType=\"GenericNickname\" GenericNickname=\"G\"");
    let cdx = hub_convert(&source, "cdxml", "cdx", &o).unwrap();
    let back = hub_convert(&cdx, "cdx", "cdxml", &o).unwrap();
    assert!(back.contains("GenericNickname=\"G\""), "{back}");
}
