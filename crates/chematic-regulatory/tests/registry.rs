use chematic_regulatory::{
    Date, Identifier, Status,
    registry::{Law, Reason, Registry},
};

fn day(value: &str) -> Date {
    value.parse().unwrap()
}
fn cas(value: &str) -> Identifier {
    Identifier::Cas(value.into())
}
fn name(value: &str) -> Identifier {
    Identifier::Name(value.into())
}

#[test]
fn source_intervals_and_provenance_are_validated_before_indexing() {
    use chematic_regulatory::registry::{CoverageBasis, Period};
    let mut original = Registry::japan().unwrap().snapshots()[0].clone();
    original.entries.truncate(1);
    let reject = |change: fn(&mut chematic_regulatory::registry::RegistrySnapshot)| {
        let mut snapshot = original.clone();
        change(&mut snapshot);
        assert!(Registry::new(vec![snapshot]).is_err());
    };
    reject(|s| s.schema_version = 1);
    reject(|s| s.id.clear());
    reject(|s| s.coverage.until = Some(s.coverage.from.clone()));
    reject(|s| {
        s.coverage_basis = CoverageBasis::EnactedProjection;
        s.coverage.until = None;
    });
    reject(|s| s.entries.clear());
    reject(|s| s.source.sha256 = "z".repeat(64));
    reject(|s| s.source.terms_url = "http://example.invalid/qa".into());
    reject(|s| s.source.attribution.clear());
    reject(|s| s.entries.push(s.entries[0].clone()));
    reject(|s| s.entries[0].source_locator.clear());
    reject(|s| s.entries[0].names.push(" ".into()));
    reject(|s| s.entries[0].cas_numbers.push("71-43-3".into()));
    assert!(Registry::from_json("not JSON").is_err());
    assert!(Registry::new(vec![original.clone(), original]).is_err());
    let bounded = Period {
        from: day("2026-12-27"),
        until: Some(day("2026-12-28")),
    };
    assert!(bounded.contains(&day("2026-12-27")));
    assert!(!bounded.contains(&day("2026-12-28")));
    let open = Period {
        from: day("2026-12-27"),
        until: None,
    };
    assert!(!open.contains(&day("2026-12-26")));
    assert!(open.contains(&day("2027-01-01")));
}

#[test]
fn japanese_official_sources_load_without_prtr_category_coercion() {
    let r = Registry::japan().unwrap();
    assert_eq!(r.snapshots().len(), 5);
    let benzene = r
        .lookup(&cas("71-43-2"), Law::JpIshl, &day("2026-12-27"))
        .unwrap();
    assert_eq!(benzene.status, Status::NeedsReview);
    assert_eq!(benzene.matches.len(), 1);
    let e = &benzene.matches[0].entry;
    assert_eq!(e.designation, "label_and_sds_notification");
    assert_eq!(e.codes["sds_threshold_percent_raw"], "0.1");
    assert!(benzene.sources[0].url.contains("mhlw.go.jp"));
    assert!(
        benzene.sources[0]
            .transformation
            .contains("announced-amendment projection")
    );
}

#[test]
fn enacted_threshold_change_is_selected_on_exact_effective_day() {
    let r = Registry::japan().unwrap();
    for (date, expected) in [("2027-03-31", "1"), ("2027-04-01", "0.1")] {
        let result = r.lookup(&cas("108-10-1"), Law::JpIshl, &day(date)).unwrap();
        assert_eq!(result.matches.len(), 1);
        assert_eq!(
            result.matches[0].entry.codes["label_threshold_percent_raw"],
            expected
        );
        assert!(!result.inactive_matches.is_empty());
    }
}

#[test]
fn changing_one_member_of_a_legal_group_keeps_other_members_active() {
    let r = Registry::japan().unwrap();
    let unchanged = r
        .lookup(&cas("540-59-0"), Law::JpIshl, &day("2027-04-01"))
        .unwrap();
    assert!(!unchanged.matches.is_empty());
    assert!(
        unchanged
            .matches
            .iter()
            .all(|m| m.entry.legal_name.contains("１，２"))
    );
}

#[test]
fn amendment_history_switches_verified_editions_without_overlapping_them() {
    let r = Registry::japan().unwrap();
    let before = r
        .lookup(&name("トリクロロエチレン"), Law::JpCscl, &day("2026-11-21"))
        .unwrap();
    let after = r
        .lookup(&name("トリクロロエチレン"), Law::JpCscl, &day("2026-11-22"))
        .unwrap();
    assert_eq!(before.matches.len(), 1);
    assert_eq!(after.matches.len(), 1);
    assert_ne!(before.snapshot_ids, after.snapshot_ids);
    assert!(before.matches[0].entry.codes["source_revision_id"].contains("20260617"));
    assert!(after.matches[0].entry.codes["source_revision_id"].contains("20261122"));
}

#[test]
fn future_substance_is_not_reported_as_current_and_projection_is_bounded() {
    let r = Registry::japan().unwrap();
    let q = cas("5117-12-4");
    let now = r.lookup(&q, Law::JpIshl, &day("2026-12-27")).unwrap();
    assert!(now.matches.is_empty());
    assert_eq!(now.reasons, [Reason::NotEffectiveOnDate]);
    assert_eq!(
        now.inactive_matches[0].entry.effective.from,
        day("2028-04-01")
    );
    assert_eq!(
        r.lookup(&q, Law::JpIshl, &day("2028-04-01"))
            .unwrap()
            .matches
            .len(),
        1
    );
    assert_eq!(
        r.lookup(&q, Law::JpIshl, &day("2028-04-02"))
            .unwrap()
            .reasons,
        [Reason::OutsideSnapshotPeriod]
    );
}

#[test]
fn egov_statutory_schedules_and_conditions_remain_attributable() {
    let r = Registry::japan().unwrap();
    let cyanide = r
        .lookup(
            &name("シアン化ナトリウム"),
            Law::JpPdscl,
            &day("2026-12-27"),
        )
        .unwrap();
    assert!(
        cyanide
            .matches
            .iter()
            .any(|m| m.entry.designation == "poison")
    );
    let azide = r
        .lookup(&name("アジ化ナトリウム"), Law::JpPdscl, &day("2026-12-27"))
        .unwrap();
    assert!(azide.matches[0].entry.notes.contains("〇・一％以下"));
    assert!(azide.matches[0].entry.codes["source_revision_id"].contains("20251101"));
    let cscl = r
        .lookup(&name("トリクロロエチレン"), Law::JpCscl, &day("2026-12-27"))
        .unwrap();
    assert_eq!(cscl.matches[0].entry.designation, "class_ii_specified");
    assert!(cscl.matches[0].entry.cas_numbers.is_empty());
    assert_eq!(
        r.lookup(&cas("79-01-6"), Law::JpCscl, &day("2026-12-27"))
            .unwrap()
            .status,
        Status::InsufficientInformation
    );
}

#[test]
fn missing_regime_and_expired_edition_cannot_produce_negative_legal_decisions() {
    let r = Registry::japan().unwrap();
    assert_eq!(
        r.lookup(&cas("71-43-2"), Law::UsTsca, &day("2026-12-27"))
            .unwrap()
            .reasons,
        [Reason::NoSourceForLaw]
    );
    let later = r
        .lookup(&name("トリクロロエチレン"), Law::JpCscl, &day("2027-06-01"))
        .unwrap();
    assert_eq!(later.status, Status::NeedsReview);
    assert_eq!(later.reasons[0], Reason::OutsideSnapshotPeriod);
    assert_eq!(later.matches[0].entry.designation, "class_ii_specified");
    // The replaced edition stays out.
    assert_eq!(later.snapshot_ids.len(), 1);
    assert_eq!(
        r.lookup(&cas("79-01-6"), Law::JpCscl, &day("2027-06-01"))
            .unwrap()
            .status,
        Status::InsufficientInformation
    );
    assert!(
        r.lookup(&cas("71-43-3"), Law::JpIshl, &day("2026-12-27"))
            .is_err()
    );
}

#[test]
fn overlapping_disagreeing_sources_remain_visible() {
    let first = Registry::japan().unwrap().snapshots()[1].clone();
    let mut second = first.clone();
    second.id.push_str("-separate-local-source");
    second
        .entries
        .iter_mut()
        .find(|e| e.legal_name == "トリクロロエチレン")
        .unwrap()
        .notes
        .push_str(" Different source condition.");
    let r = Registry::new(vec![first, second]).unwrap();
    let result = r
        .lookup(&name("トリクロロエチレン"), Law::JpCscl, &day("2026-12-27"))
        .unwrap();
    assert_eq!(result.matches.len(), 2);
    assert_eq!(result.sources.len(), 2);
    assert!(result.reasons.contains(&Reason::ConflictingSources));
}

#[test]
fn malformed_projection_and_duplicate_identifiers_are_rejected() {
    let s = Registry::japan().unwrap().snapshots()[0].clone();
    let mut unbounded = s.clone();
    unbounded.coverage.until = None;
    assert!(Registry::new(vec![unbounded]).is_err());
    let mut duplicate = s.clone();
    duplicate.entries.push(duplicate.entries[0].clone());
    assert!(Registry::new(vec![duplicate]).is_err());
    let mut invalid_cas = s;
    invalid_cas.entries[0].cas_numbers = vec!["71-43-3".into()];
    assert!(Registry::new(vec![invalid_cas]).is_err());
}
