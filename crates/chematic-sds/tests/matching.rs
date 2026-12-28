//! Uses the bundled Japanese lists; the documents themselves are synthetic.
use chematic_regulatory::{Date, registry::Registry};
use chematic_resolver::Dictionary;
use chematic_sds::*;
use serde_json::{Value, json};

const BASE: &str = include_str!("fixtures/synthetic-sds.json");

fn day() -> Date {
    "2026-12-27".parse().unwrap()
}

/// Components as (id, name, CAS, min, max).
fn document(parts: &[(&str, &str, Option<&str>, f64, f64)], details: Value) -> StructuredDocument {
    let mut v: Value = serde_json::from_str(BASE).unwrap();
    v["schema_version"] = json!(2);
    v["jurisdiction"] = json!("JP");
    let base = v["composition"]["components"][0].clone();
    v["composition"]["complete"] = json!(false);
    v["composition"]["components"] = parts
        .iter()
        .map(|(id, name, cas, min, max)| {
            let mut c = base.clone();
            c["id"] = json!(id);
            c["name"] = json!(name);
            c["cas"] = json!(cas);
            c["concentration"]["min"] = json!(min);
            c["concentration"]["max"] = json!(max);
            c
        })
        .collect();
    v["details"] = details;
    StructuredDocument::from_json(&v.to_string()).unwrap()
}

#[test]
fn identity_agreement_conflict_and_unknown_are_distinct() {
    let d = document(
        &[
            ("ok", "ベンゼン", Some("71-43-2"), 1.0, 2.0),
            ("wrong", "ベンゼン", Some("108-88-3"), 1.0, 2.0),
            ("odd", "Synthetic nothing", Some("71-43-2"), 1.0, 2.0),
            ("none", "Synthetic nothing", None, 1.0, 2.0),
        ],
        json!({}),
    );
    let found = check_identity(&d, &day(), None).unwrap();
    let status: Vec<_> = found.iter().map(|r| r.status).collect();
    use IdentityStatus::*;
    assert_eq!(status[1], Conflict, "{found:?}");
    assert_ne!(status[0], Conflict, "{found:?}");
    assert_ne!(status[0], Undetermined, "{found:?}");
    assert_eq!(status[2], Undetermined);
    assert_eq!(status[3], Undetermined);
    assert!(!found[1].findings.is_empty());
}

#[test]
fn inchikeys_are_compared_with_a_supplied_dictionary() {
    // Synthetic records: keys and numbers describe no real substance.
    let names = "synthetic compound\ten\tqa\n";
    let compounds = "qa\tAAAAAAAAAAAAAA-BBBBBBBBBB-N\tC\t\t\n";
    let Ok(dictionary) = Dictionary::from_tsv(names, compounds) else {
        panic!("dictionary layout changed");
    };
    let check = |key: &str| {
        let details = json!({"composition": {"components": [{"id": "a", "inchikey": key}]}});
        let d = document(&[("a", "synthetic compound", None, 1.0, 2.0)], details);
        check_identity(&d, &day(), Some(&dictionary)).unwrap()[0].status
    };
    assert_eq!(
        check("AAAAAAAAAAAAAA-BBBBBBBBBB-N"),
        IdentityStatus::Consistent
    );
    assert_eq!(
        check("AAAAAAAAAAAAAA-CCCCCCCCCC-N"),
        IdentityStatus::Ambiguous
    );
    assert_eq!(
        check("DDDDDDDDDDDDDD-BBBBBBBBBB-N"),
        IdentityStatus::Conflict
    );
}

fn codes(report: &ScreeningReport) -> Vec<&str> {
    report.findings.iter().map(|f| f.code.as_str()).collect()
}

#[test]
fn screening_compares_thresholds_and_section_15() {
    let parts = [
        ("high", "ベンゼン", Some("71-43-2"), 5.0, 10.0),
        ("trace", "ベンゼン", Some("71-43-2"), 0.0, 0.01),
        ("edge", "ベンゼン", Some("71-43-2"), 0.0, 5.0),
        ("secret", "withheld", None, 1.0, 2.0),
    ];
    let report = screen(&document(&parts, json!({})), &day()).unwrap();
    let result = |id: &str| {
        report
            .hits
            .iter()
            .find(|h| h.component_id == id && h.law == chematic_regulatory::registry::Law::JpIshl)
            .map(|h| h.threshold)
    };
    assert_eq!(result("high"), Some(ThresholdResult::AtOrAbove));
    assert_eq!(result("trace"), Some(ThresholdResult::Below));
    assert_eq!(result("edge"), Some(ThresholdResult::Straddles));
    assert_eq!(report.unscreened, ["secret"]);
    assert!(codes(&report).contains(&"designation_not_stated"));

    let statement = |listed: bool| {
        json!({"designations": [
            {"law": "jp_ishl", "designation": "通知対象物", "listed": listed},
            {"law": "jp_cscl", "component_id": "secret", "designation": "監視", "listed": true}
        ]})
    };
    let stated = screen(&document(&parts, statement(true)), &day()).unwrap();
    assert!(codes(&stated).contains(&"designation_unsupported"));
    let denied = screen(&document(&parts, statement(false)), &day()).unwrap();
    assert!(codes(&denied).contains(&"designation_contradicted"));
    let old = screen(&document(&parts, json!({})), &"1990-01-01".parse().unwrap()).unwrap();
    assert!(!old.limitations.is_empty());
}

#[test]
fn a_list_revision_reports_only_documents_that_hold_its_substances() {
    let all = Registry::japan().unwrap().snapshots();
    let mut current = all
        .iter()
        .find(|s| s.entries.iter().any(|e| e.cas_numbers == ["71-43-2"]))
        .unwrap()
        .clone();
    let previous = current.clone();
    let benzene = current
        .entries
        .iter()
        .position(|e| e.cas_numbers == ["71-43-2"])
        .unwrap();
    current.entries[benzene].notes.push_str(" synthetic edit");
    let removed = current.entries.remove(usize::from(benzene == 0));
    let mut group = removed.clone();
    group.id = "synthetic-group".into();
    group.cas_numbers.clear();
    current.entries.push(group);
    let mut added = removed.clone();
    added.id = "synthetic-added".into();
    added.cas_numbers = vec!["9999999-99-5".into()];
    added.names = vec!["synthetic added".into()];
    added.legal_name = "synthetic added".into();
    current.entries.push(added);

    let changes = RuleChanges::between(std::slice::from_ref(&previous), &[current]);
    let kinds: Vec<_> = changes.changes.iter().map(|c| c.kind).collect();
    for kind in [
        RuleChangeKind::Added,
        RuleChangeKind::Removed,
        RuleChangeKind::Modified,
    ] {
        assert!(kinds.contains(&kind), "{kinds:?}");
    }
    assert!(!changes.manual.is_empty());
    let hit = document(&[("a", "x", Some("71-43-2"), 1.0, 2.0)], json!({}));
    assert!(!changes.affects(&hit).is_empty());
    let miss = document(&[("a", "unrelated", Some("64-17-5"), 1.0, 2.0)], json!({}));
    assert!(changes.affects(&miss).is_empty());
    let same = RuleChanges::between(
        std::slice::from_ref(&previous),
        std::slice::from_ref(&previous),
    );
    assert!(same.changes.is_empty());
}
