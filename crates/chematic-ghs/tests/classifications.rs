use chematic_ghs::{Catalog, ClassificationState as State, Identifier, LookupState, normalize};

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
