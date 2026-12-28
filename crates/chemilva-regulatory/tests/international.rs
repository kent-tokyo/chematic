use chemilva_regulatory::{
    Identifier, Status,
    registry::{Law, Reason, Registry},
};
const FIXTURE: &str = include_str!("fixtures/synthetic-international.json");
#[test]
fn exact_source_namespaces_are_indexed_per_law_without_identity_guesses() {
    let r = Registry::from_json(FIXTURE).unwrap();
    let day = "2026-12-27".parse().unwrap();
    for (law, ns, value) in [
        (Law::EuReach, "entry_number", "QA-ANNEX"),
        (Law::EuClp, "index_number", "QA-INDEX"),
        (Law::UsTsca, "accession_number", "QA-ACCESSION"),
        (Law::CnIecsc, "serial_number", "QA-SERIAL"),
        (Law::KrKreach, "ke_number", "QA-KE"),
    ] {
        let a = r.lookup_code(ns, value, law, &day).unwrap();
        assert_eq!(a.status, Status::NeedsReview);
        assert_eq!(a.matches.len(), 1);
        assert!(a.matches[0].entry.cas_numbers.is_empty());
        assert_eq!(a.matches[0].entry.codes["ACTIVITY"], "INACTIVE");
        let wrong = r.lookup_code(ns, "not-in-source", law, &day).unwrap();
        assert_eq!(wrong.status, Status::InsufficientInformation);
        assert!(wrong.reasons.contains(&Reason::NotInSourceList));
        assert_eq!(
            r.lookup_code(ns, value, law, &"2026-12-28".parse().unwrap())
                .unwrap()
                .status,
            Status::InsufficientInformation
        );
    }
    assert!(
        r.lookup_code("CAS", "QA-ACCESSION", Law::UsTsca, &day)
            .is_err()
    );
    assert!(
        r.lookup_code("accession_number", "", Law::UsTsca, &day)
            .is_err()
    );
    assert!(
        r.lookup(&Identifier::Cas("QA-ACCESSION".into()), Law::UsTsca, &day)
            .is_err()
    );
    assert_eq!(
        Registry::japan()
            .unwrap()
            .lookup_code("ke_number", "QA-KE", Law::KrKreach, &day)
            .unwrap()
            .reasons,
        vec![Reason::NoSourceForLaw]
    );
}
#[test]
fn every_multi_identifier_candidate_and_conflict_is_retained() {
    let mut snapshots: Vec<chemilva_regulatory::registry::RegistrySnapshot> =
        serde_json::from_str(FIXTURE).unwrap();
    snapshots[0].entries[0]
        .codes
        .insert("ec_number".into(), "QA-1|QA-2".into());
    let mut second = snapshots[0].clone();
    second.id = "other-source".into();
    second.entries[0].notes = "conflicting source text".into();
    snapshots.push(second);
    let r = Registry::new(snapshots).unwrap();
    let q = r
        .lookup_code(
            "entry_number",
            "QA-ANNEX",
            Law::EuReach,
            &"2026-12-27".parse().unwrap(),
        )
        .unwrap();
    assert_eq!(q.matches.len(), 2);
    assert!(q.reasons.contains(&Reason::ConflictingSources));
    assert_eq!(
        r.lookup_code(
            "ec_number",
            "QA-2",
            Law::EuReach,
            &"2026-12-27".parse().unwrap()
        )
        .unwrap()
        .matches
        .len(),
        2
    );
}
#[test]
#[ignore = "requires explicitly acquired/imported local international sources; see source-adapter guide"]
fn real_official_imports_load_with_all_identifiers_conditions_and_nonnegative_absence() {
    let root = std::path::PathBuf::from(
        std::env::var("SCHEMATIC_INTERNATIONAL_DIR").expect("set local source directory"),
    );
    for (profile, law, count, cas) in [
        ("us-tsca-zip", Law::UsTsca, 86741, "71-43-2"),
        ("cn-iecsc-2013-pdf", Law::CnIecsc, 45612, "71-43-2"),
        ("kr-kreach-annex1-xlsx", Law::KrKreach, 37106, "71-43-2"),
        ("kr-kreach-annex2-xlsx", Law::KrKreach, 7492, "67-52-7"),
        ("cn-iecsc-2026-additions-pdf", Law::CnIecsc, 4, "2182-55-0"),
        ("cn-iecsc-2026-registered-pdf", Law::CnIecsc, 482, "71-43-2"),
        ("eu-reach-annex14-pdf", Law::EuReach, 59, "81-15-2"),
        ("eu-reach-annex17-pdf", Law::EuReach, 79, "71-43-2"),
        ("eu-clp-annex6-pdf", Law::EuClp, 4418, "71-43-2"),
    ] {
        let text = std::fs::read_to_string(root.join(format!("{profile}.json"))).unwrap();
        let r = Registry::from_json(&text).unwrap();
        assert_eq!(r.snapshots()[0].entries.len(), count, "{profile}");
        let q = r
            .lookup(
                &Identifier::Cas(cas.into()),
                law,
                &"2026-12-27".parse().unwrap(),
            )
            .unwrap();
        if profile.contains("registered-pdf") {
            assert_eq!(q.status, Status::InsufficientInformation);
        } else {
            assert_eq!(q.status, Status::NeedsReview, "{profile}");
            assert!(
                q.matches
                    .iter()
                    .all(|m| !m.entry.codes["source_row_json"].is_empty())
            );
        }
        let missing = r
            .lookup(
                &Identifier::Cas("9999999-99-5".into()),
                law,
                &"2026-12-27".parse().unwrap(),
            )
            .unwrap();
        assert_eq!(missing.status, Status::InsufficientInformation);
    }
}
