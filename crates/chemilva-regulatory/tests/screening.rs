use chemilva_regulatory::{Catalog, Category, Date, Identifier, Reason, Status};

fn date() -> Date {
    "2026-12-27".parse().unwrap()
}
fn cas(s: &str) -> Identifier {
    Identifier::Cas(s.into())
}
fn name(s: &str) -> Identifier {
    Identifier::Name(s.into())
}

#[test]
fn benzene_source_facts_are_not_product_applicability() {
    let c = Catalog::japan().unwrap();
    let r = c.lookup(&cas("71-43-2"), "JP", &date()).unwrap();
    assert_eq!(r.status, Status::NeedsReview);
    assert_eq!(
        r.reasons,
        [Reason::SourceListMatch, Reason::ConditionsNotEvaluated]
    );
    assert_eq!(r.matches.len(), 1);
    let b = &r.matches[0];
    assert_eq!(
        (&*b.name, &*b.chrip_id, b.source_row),
        ("ベンゼン", "C004-660-51A", 33)
    );
    let d = &b.designations[0];
    assert_eq!(d.management_number, "400");
    assert_eq!(d.ordinance_number, "1-452");
    assert_eq!(d.category, Category::SpecifiedClassI);
    assert_eq!(
        r.sources[0].sha256,
        "4068d8e568a6da3c7a9af35ad5821851298af6be105cfea65d011fbfa422ec8b"
    );
}

#[test]
fn preserves_multiple_designations_and_element_conversion_notes() {
    let r = Catalog::japan()
        .unwrap()
        .lookup(&cas("542-83-6"), "JP", &date())
        .unwrap();
    let ds = &r.matches[0].designations;
    assert_eq!(ds.len(), 2);
    assert_eq!(ds[0].management_number, "75");
    assert_eq!(ds[0].category, Category::SpecifiedClassI);
    assert!(ds[0].notes.contains("カドミウムに換算"));
    assert_eq!(ds[1].management_number, "144");
    assert!(ds[1].legal_name.contains("除く"));
    let alloy = Catalog::japan()
        .unwrap()
        .lookup(&cas("8049-16-9"), "JP", &date())
        .unwrap();
    assert!(
        alloy.matches[0].designations[0]
            .notes
            .contains("クロムに換算")
    );
    assert!(alloy.matches[0].designations[1].notes.is_empty());
}

#[test]
fn names_retain_all_candidates_and_only_documented_normalization() {
    let c = Catalog::japan().unwrap();
    let r = c.lookup(&name("  ベンゼン  "), "JP", &date()).unwrap();
    // Legal names also index isotopically labelled source entries. Do not
    // silently pick the familiar CAS or merge it with another substance.
    assert!(r.matches.len() >= 2);
    assert!(r.reasons.contains(&Reason::AmbiguousName));
    let r = c.lookup(&name("ニッケル化合物"), "JP", &date()).unwrap();
    assert!(r.matches.len() > 100);
    assert_eq!(r.status, Status::NeedsReview);
    let r = c.lookup(&name("benzene"), "JP", &date()).unwrap();
    assert_eq!(r.status, Status::InsufficientInformation);
}

#[test]
fn no_match_is_never_a_negative_legal_determination() {
    let r = Catalog::japan()
        .unwrap()
        .lookup(&cas("7732-18-5"), "JP", &date())
        .unwrap();
    assert_eq!(r.status, Status::InsufficientInformation);
    assert_eq!(r.reasons, [Reason::NotInSourceList]);
    assert!(r.matches.is_empty());
    assert!(
        r.sources[0]
            .transformation
            .contains("Not created or endorsed by NITE")
    );
}

#[test]
fn dates_and_jurisdictions_cannot_fall_back_to_current_japan_data() {
    let c = Catalog::japan().unwrap();
    let at = |id: &str, day: &str| c.lookup(&cas(id), "JP", &day.parse().unwrap()).unwrap();
    let before = at("71-43-2", "2023-03-31");
    assert_eq!(before.status, Status::InsufficientInformation);
    assert_eq!(before.reasons, [Reason::OutsideSnapshotPeriod]);
    assert!(before.matches.is_empty());
    // After the last verification: still answered, and marked.
    let after = at("71-43-2", "2027-06-01");
    assert_eq!(after.status, Status::NeedsReview);
    assert_eq!(after.reasons[0], Reason::OutsideSnapshotPeriod);
    assert!(!after.matches.is_empty());
    let absent = at("7732-18-5", "2027-06-01");
    assert_eq!(absent.status, Status::InsufficientInformation);
    assert_eq!(
        absent.reasons,
        [Reason::OutsideSnapshotPeriod, Reason::NotInSourceList]
    );
    for day in ["2023-04-01", "2026-12-27"] {
        assert!(
            !c.lookup(&cas("71-43-2"), "JP", &day.parse().unwrap())
                .unwrap()
                .matches
                .is_empty()
        );
    }
    let r = c.lookup(&cas("71-43-2"), "EU", &date()).unwrap();
    assert_eq!(r.reasons, [Reason::UnsupportedJurisdiction]);
    assert!(r.matches.is_empty());
}

#[test]
fn invalid_input_is_not_reported_as_not_found() {
    let c = Catalog::japan().unwrap();
    for q in [cas("71-43-3"), cas(" 71-43-2"), name(" \t ")] {
        assert!(c.lookup(&q, "JP", &date()).is_err());
    }
    for d in [
        "2026-02-29",
        "1900-02-29",
        "0000-01-01",
        "2026-13-01",
        "2026-12-00",
        "2026-1-1",
        "２０２６-12-27",
    ] {
        assert!(d.parse::<Date>().is_err(), "{d}");
    }
    assert!("2000-02-29".parse::<Date>().is_ok());
    assert!(serde_json::from_str::<Date>("\"2026-02-29\"").is_err());
}

#[test]
fn batch_keeps_order_duplicates_and_per_record_errors() {
    let qs = [cas("71-43-2"), cas("bad"), cas("7732-18-5"), cas("71-43-2")];
    let rs = Catalog::japan().unwrap().lookup_many(&qs, "JP", &date());
    assert_eq!(rs.len(), 4);
    assert_eq!(
        rs[0].as_ref().unwrap().matches[0].cas.as_deref(),
        Some("71-43-2")
    );
    assert!(rs[1].is_err());
    assert_eq!(
        rs[2].as_ref().unwrap().status,
        Status::InsufficientInformation
    );
    assert_eq!(
        serde_json::to_string(rs[0].as_ref().unwrap()).unwrap(),
        serde_json::to_string(rs[3].as_ref().unwrap()).unwrap()
    );
}

#[test]
fn snapshot_roundtrip_and_rejection_of_corrupt_metadata() {
    let c = Catalog::japan().unwrap();
    assert_eq!(c.snapshot().substances.len(), 10904);
    let text = serde_json::to_string(c.snapshot()).unwrap();
    assert!(Catalog::from_json(&text).is_ok());
    for (old, new) in [
        ("\"schema_version\":1", "\"schema_version\":9"),
        (
            "\"covered_through\":\"2026-12-27\"",
            "\"covered_through\":\"2027-01-01\"",
        ),
        ("\"50-00-0\"", "\"50-00-1\""),
    ] {
        let bad = text.replacen(old, new, 1);
        assert_ne!(bad, text);
        assert!(Catalog::from_json(&bad).is_err());
    }
}

#[test]
fn incomplete_source_provenance_or_designations_cannot_become_a_catalog() {
    let mut original = Catalog::japan().unwrap().snapshot().clone();
    original.substances.truncate(1);
    let original = serde_json::to_value(original).unwrap();
    assert!(Catalog::from_json(&original.to_string()).is_ok());
    for (pointer, value) in [
        ("/id", serde_json::json!("")),
        ("/jurisdiction", serde_json::json!("EU")),
        ("/amendment", serde_json::json!("")),
        ("/source/sha256", serde_json::json!("z".repeat(64))),
        (
            "/source/download_url",
            serde_json::json!("http://example.invalid/qa"),
        ),
        ("/source/attribution", serde_json::json!("")),
        ("/substances", serde_json::json!([])),
        ("/substances/0/chrip_id", serde_json::json!("")),
        ("/substances/0/name", serde_json::json!("")),
        ("/substances/0/source_row", serde_json::json!(1)),
        ("/substances/0/designations", serde_json::json!([])),
        (
            "/substances/0/designations/0/management_number",
            serde_json::json!("1a"),
        ),
        (
            "/substances/0/designations/0/legal_name",
            serde_json::json!(""),
        ),
    ] {
        let mut data = original.clone();
        *data.pointer_mut(pointer).unwrap() = value;
        assert!(
            Catalog::from_json(&data.to_string()).is_err(),
            "accepted {pointer}"
        );
    }
    let mut duplicate = original.clone();
    let row = duplicate["substances"][0].clone();
    duplicate["substances"].as_array_mut().unwrap().push(row);
    assert!(Catalog::from_json(&duplicate.to_string()).is_err());
}
