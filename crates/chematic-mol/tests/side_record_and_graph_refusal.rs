//! CXSMILES side records through the hub, and structures that have no graph.

use chematic_mol::{
    HubCheckOptions, HubCheckPolicy, HubOptions, hub_check_structure_with_spec, hub_convert,
    hub_read,
};

#[test]
fn cxsmiles_labels_and_atom_properties_survive_a_smiles_rewrite() {
    let out = hub_convert(
        "*C |$_R1;$,atomProp:1.role.core| named\n",
        "smi",
        "smi",
        &HubOptions::default(),
    )
    .unwrap();
    assert!(out.contains("_R1"), "{out}");
    assert!(out.contains("atomProp:"), "{out}");
    assert!(out.contains("role.core"), "{out}");
}

#[test]
fn a_source_structure_without_a_graph_is_accepted_only_when_reporting() {
    let xyz = "2\nco\nC 0 0 0\nO 0 0 1.12\n";
    let mut source = hub_read("xyz", xyz, &HubOptions::default())
        .unwrap()
        .remove(0);
    source.formal_charges = Some(vec![None]);
    for (policy, accepted) in [
        (HubCheckPolicy::Strict, false),
        (HubCheckPolicy::ReportOnly, true),
    ] {
        let record = hub_check_structure_with_spec(
            0,
            &source,
            "xyz",
            &HubOptions::default(),
            HubCheckOptions::from(policy).into(),
        );
        let error = record.error.unwrap();
        assert!(error.starts_with("source graph:"), "{error}");
        assert_eq!(record.accepted, accepted);
    }
}
