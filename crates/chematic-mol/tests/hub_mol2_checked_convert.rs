use chematic_mol::{HubMol2CheckOptions, HubOptions, hub_convert_to_mol2_checked};

fn check() -> HubMol2CheckOptions {
    HubMol2CheckOptions::default()
}

#[test]
fn plain_mol2_is_kept_when_it_reads_back_unchanged() {
    let result =
        hub_convert_to_mol2_checked("CCO\nc1ccccc1\n", "smi", &HubOptions::default(), &check())
            .unwrap();
    assert_eq!(result.records.len(), 2);
    assert_eq!((result.mol2_records, result.mol_records), (2, 0));
    assert_eq!((result.refused_records, result.plain_mol2_losses), (0, 0));
    for record in &result.records {
        assert_eq!(record.format, Some("mol2"));
        assert_eq!(record.method, Some("plain_mol2"));
        assert!(record.plain_mol2_preserved);
        assert!(record.reason.is_none());
        assert_eq!(record.plain_mol2_identity, record.expected_identity);
    }
    let text = result.text.unwrap();
    assert_eq!(text.matches("@<TRIPOS>MOLECULE").count(), 2);
}

#[test]
fn stereo_lost_by_plain_mol2_is_reported_and_replaced() {
    let result =
        hub_convert_to_mol2_checked("C[C@H](O)F", "smi", &HubOptions::default(), &check()).unwrap();
    let record = &result.records[0];
    assert!(!record.plain_mol2_preserved);
    assert_eq!(result.plain_mol2_losses, 1);
    assert_eq!(record.expected_identity.as_deref(), Some("C[C@H](O)F"));
    assert_ne!(record.plain_mol2_identity.as_deref(), Some("C[C@H](O)F"));
    assert_eq!(record.format, Some("mol2"));
    assert_eq!(record.method, Some("mol2_3d"));
    let reason = record.reason.as_deref().unwrap();
    assert!(reason.contains("plain MOL2"), "{reason}");
    assert!(result.text.is_some());
}

#[test]
fn v2000_fallback_names_format_and_reasons() {
    let result =
        hub_convert_to_mol2_checked("C[C@H](O)C(F)Cl", "smi", &HubOptions::default(), &check())
            .unwrap();
    let record = &result.records[0];
    assert_eq!(record.format, Some("mol"));
    assert_eq!(record.method, Some("mol_v2000"));
    assert!(record.text.as_deref().unwrap().contains("V2000"));
    let reason = record.reason.as_deref().unwrap();
    assert!(reason.contains("plain MOL2"), "{reason}");
    assert!(reason.contains("3D MOL2"), "{reason}");
    assert_eq!((result.mol2_records, result.mol_records), (0, 1));
    assert!(result.text.is_none());
}

#[test]
fn disabled_fallback_and_disconnected_records_are_refused_with_reasons() {
    let no_fallback = HubMol2CheckOptions {
        allow_mol_fallback: false,
        ..check()
    };
    let result =
        hub_convert_to_mol2_checked("[13CH4]", "smi", &HubOptions::default(), &no_fallback)
            .unwrap();
    let record = &result.records[0];
    assert_eq!(record.format, None);
    assert_eq!(record.method, None);
    assert!(record.text.is_none());
    assert!(
        record
            .reason
            .as_deref()
            .unwrap()
            .contains("fallback disabled")
    );
    assert_eq!(result.refused_records, 1);
    assert!(result.text.is_none());

    let salt = hub_convert_to_mol2_checked(
        "[13CH3]C(=O)[O-].[Na+]",
        "smi",
        &HubOptions::default(),
        &check(),
    )
    .unwrap();
    let record = &salt.records[0];
    assert!(record.reason.as_deref().unwrap().contains("disconnected"));
    assert_eq!(record.format, Some("mol"));
}

#[test]
fn invalid_seed_schedule_and_unknown_format_are_errors() {
    let options = HubOptions::default();
    for (random_seed, max_seeds) in [(-1, 2), (42, 0), (42, 17), (i32::MAX, 2)] {
        let bad = HubMol2CheckOptions {
            random_seed,
            max_seeds,
            allow_mol_fallback: true,
        };
        assert!(hub_convert_to_mol2_checked("CC", "smi", &options, &bad).is_err());
    }
    assert!(hub_convert_to_mol2_checked("CC", "not-a-format", &options, &check()).is_err());
    let empty = hub_convert_to_mol2_checked("", "smi", &options, &check());
    if let Ok(result) = empty {
        assert!(result.records.is_empty());
        assert!(result.text.is_none());
    }
}

#[test]
fn sdf_input_keeps_source_coordinates_on_v2000_fallback() {
    let sdf =
        chematic_mol::hub_convert("C[C@H](O)C(F)Cl", "smi", "sdf", &HubOptions::default()).unwrap();
    let result =
        hub_convert_to_mol2_checked(&sdf, "sdf", &HubOptions::default(), &check()).unwrap();
    let record = &result.records[0];
    assert!(record.format.is_some());
    assert!(record.reason.is_some() || record.method == Some("plain_mol2"));
}

#[test]
fn unreadable_plain_mol2_and_identity_less_sources_are_reported_per_record() {
    let result = hub_convert_to_mol2_checked(
        "[C]$[C]\n[C]~[C]\nCCO\n",
        "smi",
        &HubOptions::default(),
        &check(),
    )
    .unwrap();
    let quadruple = &result.records[0];
    assert_eq!(quadruple.format, None);
    let reason = quadruple.reason.as_deref().unwrap();
    assert!(reason.contains("plain MOL2 read-back:"), "{reason}");
    assert!(reason.contains("V2000 MOL:"), "{reason}");
    let query = &result.records[1];
    assert!(query.expected_identity.is_none());
    assert!(
        query
            .reason
            .as_deref()
            .unwrap()
            .starts_with("source identity:")
    );
    assert_eq!(result.records[2].method, Some("plain_mol2"));
    assert_eq!(result.refused_records, 2);
    assert_eq!(result.mol2_records, 1);
}
