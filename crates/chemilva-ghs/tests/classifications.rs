use chemilva_ghs::{Catalog, ClassificationState as State, Identifier, LookupState, normalize};

fn fixture() -> Catalog {
    Catalog::from_json(include_str!("fixtures/synthetic-catalog.json")).unwrap()
}

#[test]
fn no_classification_reasons_are_not_collapsed_into_safe() {
    for (raw, expected) in [
        ("分類できない", State::InsufficientData),
        ("区分に該当しない（分類対象外）", State::OutOfScope),
        ("区分に該当しない", State::NotClassified),
        ("-", State::NotProvided),
        ("future unknown category", State::Unrecognized),
        ("区分10", State::Unrecognized),
        ("区分1D", State::Unrecognized),
        (
            "区分に該当しない（国連分類基準の区分3）",
            State::Unrecognized,
        ),
    ] {
        assert_eq!(normalize(raw).0, expected, "{raw}");
    }
    assert_eq!(
        normalize("区分１（条件A）、区分3（条件B）"),
        (State::Classified, vec!["1".into(), "3".into()])
    );
}

#[test]
fn synthetic_api_fixture_preserves_explicit_labels_and_source_links() {
    let r = fixture()
        .lookup(
            &Identifier::Name("Synthetic QA material".into()),
            "TEST",
            &"2026-12-27".parse().unwrap(),
        )
        .unwrap();
    assert_eq!(r.state, LookupState::Found);
    let c = &r.matches[0].record.classifications[0];
    assert_eq!(c.signal_words, ["危険", "警告"]);
    assert_eq!(c.pictograms, ["GHS02"]);
    assert!(r.sources.contains_key(&r.matches[0].dataset_id));
    assert!(
        r.sources
            .values()
            .all(|s| s.publisher.contains("Synthetic"))
    );
}

#[test]
fn default_catalog_does_not_fetch_or_imply_safety() {
    let r = Catalog::default()
        .lookup(
            &Identifier::Name("anything".into()),
            "JP",
            &"2026-12-27".parse().unwrap(),
        )
        .unwrap();
    assert_eq!(r.state, LookupState::NoSourceForJurisdiction);
    assert!(r.sources.is_empty());
}

#[test]
fn malformed_published_codes_fail_without_unicode_panics() {
    let mut data = fixture().datasets()[0].clone();
    data.records[0].classifications[0].hazard_statements[0].code = "💥".into();
    assert!(Catalog::new(vec![data]).is_err());
}

#[test]
fn conflicting_source_qualifiers_are_retained() {
    let first = fixture().datasets()[0].clone();
    let mut second = first.clone();
    second.id.push_str("-other");
    let c = &mut second.records[0].classifications[0];
    c.raw = "区分2（別条件）".into();
    (c.state, c.categories) = normalize(&c.raw);
    let r = Catalog::new(vec![first, second])
        .unwrap()
        .lookup(
            &Identifier::Name("Synthetic QA material".into()),
            "TEST",
            &"2026-12-27".parse().unwrap(),
        )
        .unwrap();
    assert_eq!(r.matches.len(), 2);
    assert_eq!(r.conflicting_endpoints, ["Synthetic QA endpoint"]);
}

fn reject_dataset(change: impl FnOnce(&mut chemilva_ghs::Dataset)) {
    let mut data = fixture().datasets()[0].clone();
    change(&mut data);
    assert!(Catalog::new(vec![data]).is_err());
}

#[test]
fn source_editions_need_valid_metadata_dates_and_provenance() {
    reject_dataset(|d| d.schema_version = 2);
    reject_dataset(|d| d.id.clear());
    reject_dataset(|d| d.available_until = d.available_from.clone());
    reject_dataset(|d| d.source.retrieved_on = "2026-12-26".parse().unwrap());
    reject_dataset(|d| d.source.sha256 = "z".repeat(64));
    reject_dataset(|d| d.source.url = "http://example.invalid/fixture".into());
    reject_dataset(|d| d.source.attribution.clear());
    assert!(Catalog::from_json("not JSON").is_err());
    let data = fixture().datasets()[0].clone();
    assert!(Catalog::new(vec![data.clone(), data]).is_err());
}

#[test]
fn duplicate_records_and_untraceable_or_renormalized_endpoints_are_rejected() {
    reject_dataset(|d| d.records.push(d.records[0].clone()));
    reject_dataset(|d| d.records[0].names.clear());
    reject_dataset(|d| d.records[0].cas_numbers = vec!["71-43-3".into()]);
    reject_dataset(|d| d.records[0].classifications[0].source_locator.clear());
    reject_dataset(|d| d.records[0].classifications[0].categories.clear());
    reject_dataset(|d| {
        let c = d.records[0].classifications[0].clone();
        d.records[0].classifications.push(c);
    });
}

#[test]
fn label_codes_cannot_be_invented_when_source_columns_are_absent() {
    reject_dataset(|d| d.records[0].classifications[0].label_elements_reported = false);
    reject_dataset(|d| d.records[0].classifications[0].pictograms = vec!["GHS00".into()]);
    reject_dataset(|d| d.records[0].classifications[0].signal_words = vec!["Caution".into()]);
    for invalid in ["", "H22", "P123", "H123!", "+H123", "EUH12"] {
        reject_dataset(|d| {
            d.records[0].classifications[0].hazard_statements[0].code = invalid.into()
        });
    }
    for invalid in ["H123", "P12", "Pabc", "P123!"] {
        reject_dataset(|d| {
            d.records[0].classifications[0].precautionary_statements[0].code = invalid.into()
        });
    }
    let mut data = fixture().datasets()[0].clone();
    data.records[0].classifications[0].hazard_statements[0].code = "EUH066".into();
    assert!(Catalog::new(vec![data]).is_ok());
}

#[test]
fn each_kind_of_label_evidence_requires_reported_source_columns() {
    let mut data = fixture().datasets()[0].clone();
    data.records[0].classifications[0].label_elements_reported = false;
    for remaining_kind in 0..4 {
        assert!(Catalog::new(vec![data.clone()]).is_err());
        let c = &mut data.records[0].classifications[0];
        match remaining_kind {
            0 => c.hazard_statements.clear(),
            1 => c.precautionary_statements.clear(),
            2 => c.pictograms.clear(),
            _ => c.signal_words.clear(),
        }
    }
    // A classification without published label columns must stay without labels.
    let catalog = Catalog::new(vec![data]).unwrap();
    let c = &catalog.datasets()[0].records[0].classifications[0];
    assert!(!c.label_elements_reported);
    assert!(c.hazard_statements.is_empty());
    assert!(c.pictograms.is_empty());
}

#[test]
fn absent_records_and_out_of_period_editions_never_become_safe_classifications() {
    let catalog = fixture();
    let day = "2026-12-27".parse().unwrap();
    assert!(
        catalog
            .lookup(&Identifier::Cas("71-43-3".into()), "TEST", &day)
            .is_err()
    );
    assert!(
        catalog
            .lookup(&Identifier::Name("   ".into()), "TEST", &day)
            .is_err()
    );
    let missing = catalog
        .lookup(&Identifier::Cas("71-43-2".into()), "TEST", &day)
        .unwrap();
    assert_eq!(missing.state, LookupState::NotInSource);
    assert!(missing.matches.is_empty());
    assert_eq!(missing.sources.len(), 1);
    for day in ["2026-12-26", "2026-12-28"] {
        let result = catalog
            .lookup(
                &Identifier::Name("Synthetic QA material".into()),
                "TEST",
                &day.parse().unwrap(),
            )
            .unwrap();
        assert_eq!(result.state, LookupState::OutsideSourcePeriod);
        assert!(result.matches.is_empty());
    }
}

#[test]
fn named_published_categories_remain_classified_without_inventing_numeric_codes() {
    for raw in ["タイプA", "圧縮ガス", "不安定爆発物"] {
        assert_eq!(normalize(raw), (State::Classified, vec![raw.into()]));
    }
    assert_eq!(
        normalize("区分1A、区分1A"),
        (State::Classified, vec!["1A".into()])
    );
    for raw in ["区分1.1", "区分1AA"] {
        assert_eq!(normalize(raw), (State::Unrecognized, Vec::new()));
    }
}
