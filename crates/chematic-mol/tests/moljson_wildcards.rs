use chematic_core::AtomIdx;
use chematic_mol::{parse_moljson, write_moljson};
use serde_json::Value;

#[test]
fn wildcard_is_not_serialized_as_carbon_and_roundtrips() {
    for input in ["*C", "[13*H-]C", "C[*]N"] {
        let original = chematic_smiles::parse(input).unwrap();
        let output = write_moljson(&original);
        let json: Value = serde_json::from_str(&output).unwrap();
        let parsed = parse_moljson(&output).unwrap();
        for i in 0..original.atom_count() {
            let before = original.atom(AtomIdx(i as u32));
            let after = parsed.atom(AtomIdx(i as u32));
            assert_eq!(after.wildcard, before.wildcard, "{input}");
            assert_eq!(after.charge, before.charge, "{input}");
            assert_eq!(after.isotope, before.isotope, "{input}");
            if before.wildcard {
                assert_eq!(json["atoms"][i]["element"], "*");
                assert_eq!(after.hydrogen_count, before.hydrogen_count, "{input}");
            }
        }
        assert_eq!(parsed.bond_count(), original.bond_count());
        assert_eq!(
            chematic_smiles::canonical_smiles(&parsed),
            chematic_smiles::canonical_smiles(&original)
        );
    }
}

#[test]
fn wildcard_element_is_accepted_without_turning_real_carbon_into_wildcard() {
    let input = r#"{"atoms":[{"id":"a","element":"*","charge":-1,"isotope":13,"hydrogens":1},{"id":"b","element":"C"}],"bonds":[{"id":"b1","source_id":"a","target_id":"b","order":1.0}]}"#;
    let mol = parse_moljson(input).unwrap();
    assert!(mol.atom(AtomIdx(0)).wildcard);
    assert!(!mol.atom(AtomIdx(1)).wildcard);
    assert_eq!(mol.atom(AtomIdx(0)).hydrogen_count, Some(1));
    assert_eq!(mol.atom(AtomIdx(0)).isotope, Some(13));
    assert_eq!(mol.atom(AtomIdx(0)).charge, -1);
}
