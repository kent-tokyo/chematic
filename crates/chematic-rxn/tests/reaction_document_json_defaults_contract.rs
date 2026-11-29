//! Omitted reaction-document JSON fields take their documented defaults:
//! coefficient 1 and derived origin.
use chematic_rxn::{ContentOrigin, ReactionDocument};

#[test]
fn omitted_coefficient_and_origin_take_defaults() {
    let json = r#"{"id":"doc","steps":[{"id":"s1","components":[
        {"id":"r1","role":"reactant","smiles":"CCO"},
        {"id":"p1","role":"product","smiles":"CC=O"}]}]}"#;
    let doc = ReactionDocument::from_json_str(json).unwrap();
    let step = &doc.steps[0];
    assert_eq!(step.origin, ContentOrigin::Derived);
    for component in &step.components {
        assert_eq!(component.coefficient, 1);
        assert_eq!(component.origin, ContentOrigin::Derived);
    }
}
