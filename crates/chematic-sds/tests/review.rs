use chematic_sds::*;

fn fixture() -> Document {
    Document::from_json(include_str!("fixtures/synthetic-sds.json")).unwrap()
}

#[test]
fn absent_evidence_is_not_evaluated_and_never_passes() {
    let review = fixture().review();
    assert_eq!(review.checks.document_structure, CheckStatus::Passed);
    assert_eq!(review.checks.composition, CheckStatus::Passed);
    assert_eq!(review.checks.regulatory, CheckStatus::NotEvaluated);
    assert_eq!(review.status, CheckStatus::NeedsReview);
    assert!(review.report.consistent);
}

#[test]
fn errors_warnings_and_unsummable_compositions_are_separated_by_area() {
    let mut d = fixture();
    d.composition.components.clear();
    let review = d.review();
    assert_eq!(review.status, CheckStatus::Failed);
    assert_eq!(review.checks.composition, CheckStatus::Failed);
    assert_eq!(review.checks.substance_identity, CheckStatus::NotEvaluated);

    let mut d = fixture();
    d.composition.complete = false;
    d.composition.components.clear();
    assert_eq!(d.review().checks.composition, CheckStatus::NotEvaluated);

    let mut d = fixture();
    let mut second = d.composition.components[0].clone();
    second.id = "second".into();
    second.cas = None;
    second.concentration.basis = Basis::VolumePercent;
    d.composition.components.push(second);
    let review = d.review();
    assert_eq!(review.checks.composition, CheckStatus::NotEvaluated);
    assert_eq!(review.checks.substance_identity, CheckStatus::NeedsReview);
    assert!(
        review
            .report
            .issues
            .iter()
            .any(|i| i.code == "withheld_identity")
    );

    let mut d = fixture();
    d.sources.get_mut("qa").unwrap().sha256 = "bad".into();
    d.ghs[0].subject = Subject::Component { id: "a".into() };
    let review = d.review();
    assert_eq!(review.checks.provenance, CheckStatus::Failed);
    assert_eq!(review.checks.ghs_classification, CheckStatus::NeedsReview);
}

#[test]
fn ghs_differences_carry_a_specific_code() {
    for (raw, code) in [
        ("区分2", "ghs_conflict"),
        ("区分1（条件C）、区分3（条件B）", "ghs_qualifier_difference"),
        ("unreadable", "ghs_comparison_undetermined"),
    ] {
        let mut d = fixture();
        let mut other = d.ghs[0].clone();
        other.record.classifications[0].raw = raw.into();
        d.ghs.push(other);
        assert!(
            d.review().report.issues.iter().any(|i| i.code == code),
            "{raw}"
        );
    }
    let mut d = fixture();
    d.ghs.push(d.ghs[0].clone());
    assert!(
        !d.review()
            .report
            .issues
            .iter()
            .any(|i| i.code.starts_with("ghs_c"))
    );
}

#[test]
fn json_report_carries_status_beside_the_old_fields() {
    let text = validate_json(&fixture().to_json().unwrap()).unwrap();
    let value: serde_json::Value = serde_json::from_str(&text).unwrap();
    assert_eq!(value["consistent"], true);
    assert_eq!(value["status"], "needs_review");
    assert_eq!(value["checks"]["regulatory"], "not_evaluated");
    assert!(value["issues"].is_array());
}
