use chematic_mol::{AtomRef, RGroupDefinition, SemanticCommand, SemanticError, SemanticModel};

#[test]
fn selecting_an_out_of_range_r_group_alternative_is_rejected() {
    let model = SemanticModel {
        atom_ids: vec!["a1".into()],
        r_groups: vec![RGroupDefinition {
            id: "r1".into(),
            attachment_atoms: vec![AtomRef {
                atom_id: "a1".into(),
            }],
            alternatives: vec!["[*]O".into()],
            selected_alternative: None,
            nested_groups: vec![],
        }],
        ..Default::default()
    };
    let result = model.apply(&SemanticCommand::SelectRGroupAlternative {
        group_id: "r1".into(),
        alternative: 1,
    });
    assert!(matches!(result, Err(SemanticError::MissingAlternative(id)) if id == "r1"));
}
