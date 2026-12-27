//! Explicit local-source integration, not redistributed third-party data.
use chematic_ghs::{Catalog, Identifier, LookupState};
fn local() -> Catalog {
    let dir = std::env::var("SCHEMATIC_GHS_NITE_DIR")
        .expect("set SCHEMATIC_GHS_NITE_DIR to the explicitly acquired source/catalog directory");
    Catalog::from_json(
        &std::fs::read_to_string(std::path::Path::new(&dir).join("nite-integrated.json")).unwrap(),
    )
    .unwrap()
}

#[test]
#[ignore = "requires explicitly acquired local NITE data; see README"]
fn real_bulk_source_and_published_label_rows() {
    let c = local();
    assert_eq!(c.datasets()[0].records.len(), 3476);
    assert!(
        c.datasets()[0]
            .records
            .iter()
            .all(|r| r.classifications.len() == 35)
    );
    let r = c
        .lookup(
            &Identifier::Cas("71-43-2".into()),
            "JP",
            &"2026-12-27".parse().unwrap(),
        )
        .unwrap();
    assert_eq!(r.state, LookupState::Found);
    let html = r
        .matches
        .iter()
        .find(|m| m.record.classifications[0].label_elements_reported)
        .unwrap();
    let liquid = html
        .record
        .classifications
        .iter()
        .find(|c| c.endpoint == "引火性液体")
        .unwrap();
    assert!(liquid.hazard_statements.iter().any(|s| s.code == "H225"));
    let stot = html
        .record
        .classifications
        .iter()
        .find(|c| c.endpoint == "特定標的臓器毒性（単回暴露）")
        .unwrap();
    assert_eq!(stot.signal_words, ["危険", "警告"]);
}

#[test]
#[ignore = "requires explicitly acquired local NITE data; see README"]
fn real_no_cas_group_and_edition_limits() {
    let c = local();
    let r = c
        .lookup(
            &Identifier::Name("ダイオキシン類".into()),
            "JP",
            &"2026-12-27".parse().unwrap(),
        )
        .unwrap();
    assert!(r.matches.iter().all(|m| m.record.cas_numbers.is_empty()));
    assert!(!r.matches.is_empty());
    assert_eq!(
        c.lookup(
            &Identifier::Cas("71-43-2".into()),
            "JP",
            &"2026-12-28".parse().unwrap()
        )
        .unwrap()
        .state,
        LookupState::OutsideSourcePeriod
    );
}
