use chemilva_sds::*;
fn fixture() -> Document {
    Document::from_json(include_str!("fixtures/synthetic-sds.json")).unwrap()
}
fn codes(d: &Document) -> Vec<String> {
    d.validate().issues.into_iter().map(|i| i.code).collect()
}

#[test]
fn structured_sixteen_section_roundtrip_preserves_original_fields() {
    let d = fixture();
    assert!(d.validate().consistent, "{:?}", d.validate());
    assert!(d.validate().issues.is_empty());
    let original: serde_json::Value =
        serde_json::from_str(include_str!("fixtures/synthetic-sds.json")).unwrap();
    assert_eq!(
        serde_json::from_str::<serde_json::Value>(&d.to_json().unwrap()).unwrap(),
        original
    );
    assert!(
        Document::from_json(
            &d.to_json()
                .unwrap()
                .replace("\"schema_version\":", "\"typo\":")
        )
        .is_err()
    );
}

#[test]
fn missing_duplicate_or_unordered_sections_fail_together_with_other_errors() {
    let mut d = fixture();
    d.sections[1].number = 1;
    d.supplier.emergency_contact.clear();
    let c = codes(&d);
    assert!(c.contains(&"section_sequence".into()));
    assert!(c.contains(&"required".into()));
    assert!(!d.validate().consistent);
    d.sections.remove(0);
    assert!(codes(&d).contains(&"section_sequence".into()));
}

#[test]
fn missing_information_does_not_become_negative_test_data() {
    let mut d = fixture();
    d.properties[0].kind = ValueKind::NotAvailable;
    assert!(codes(&d).contains(&"unavailable_value".into()));
    d.properties[0].value = None;
    d.properties[0].unit = None;
    d.sections[8].state = InformationState::NotAvailable;
    let r = d.validate();
    assert!(r.consistent);
    assert!(
        r.issues
            .iter()
            .any(|i| i.code == "information_unavailable" && i.severity == Severity::Warning)
    );
    for kind in [
        ValueKind::Measured,
        ValueKind::Calculated,
        ValueKind::Predicted,
    ] {
        let mut d = fixture();
        d.properties[0].kind = kind;
        d.properties[0].method = None;
        assert!(codes(&d).contains(&"property_method".into()));
    }
}

#[test]
fn composition_bounds_and_withheld_identity_are_explicit() {
    let mut d = fixture();
    d.composition.components[0].concentration.max = 99.0;
    assert!(codes(&d).contains(&"concentration_range".into()));
    d.composition.components[0].concentration.min = 98.0;
    assert!(codes(&d).contains(&"composition_total".into()));
    d.composition.complete = false;
    assert!(d.validate().consistent);
    assert!(codes(&d).contains(&"incomplete_composition".into()));
    d.composition.components[0].concentration.min = f64::NAN;
    assert!(!d.validate().consistent);
}

#[test]
fn source_and_ghs_identity_and_qualifiers_are_cross_checked() {
    let mut d = fixture();
    d.ghs[0].record.cas_numbers = vec!["71-43-2".into()];
    assert!(codes(&d).contains(&"ghs_identity".into()));
    d.ghs[0].source_id = "absent".into();
    assert!(codes(&d).contains(&"broken_reference".into()));
    d = fixture();
    d.ghs[0].record.classifications[0].hazard_statements[0].code = "Ｈ".into();
    assert!(codes(&d).contains(&"invalid_ghs".into()));
    d = fixture();
    let mut other = d.ghs[0].clone();
    other.record.classifications[0].raw = "区分2".into();
    other.record.classifications[0].categories = vec!["2".into()];
    d.ghs.push(other);
    assert!(codes(&d).contains(&"ghs_conflict".into()));
    assert!(d.validate().consistent);
}

#[test]
fn ingredient_hazards_are_not_silently_applied_to_product() {
    let mut d = fixture();
    d.ghs[0].subject = Subject::Component { id: "a".into() };
    assert!(d.validate().consistent);
    assert!(codes(&d).contains(&"product_classification_unverified".into()));
    d.ghs[0].subject = Subject::Component {
        id: "missing".into(),
    };
    assert!(codes(&d).contains(&"unknown_subject".into()));
}

#[test]
fn definite_regulation_requires_reviewed_conditions() {
    let mut d = fixture();
    d.regulations.push(RegulatoryClaim {
        law: chemilva_regulatory::registry::Law::JpIshl,
        subject: Subject::Product,
        as_of: "2026-12-27".parse().unwrap(),
        status: chemilva_regulatory::Status::NotApplicable,
        conditions_verified: false,
        rationale: "QA assertion only".into(),
        references: vec![Reference {
            source_id: "qa".into(),
            locator: "QA".into(),
        }],
    });
    assert!(codes(&d).contains(&"unverified_regulatory_claim".into()));
    d.regulations[0].conditions_verified = true;
    assert!(d.validate().consistent);
    assert!(codes(&d).contains(&"regulatory_jurisdiction".into()));
}

#[test]
fn composition_export_requires_review_without_inventing_membership_or_factors() {
    let d = fixture();
    let m = d.mixture_input().unwrap();
    assert!(m.facts.is_empty());
    assert_eq!(
        m.components[0].form,
        chemilva_regulatory::mixture::Form::Unknown
    );
    assert!(m.components[0].memberships.is_empty());
    assert!(m.components[0].conversions.is_empty());
    assert_eq!(
        m.components[0]
            .concentration
            .as_ref()
            .unwrap()
            .min
            .to_string(),
        "100"
    );
    let mut d = fixture();
    d.composition.components[0].concentration.min = 0.1234567891;
    assert!(d.mixture_input().is_err());
}

#[test]
fn unavailable_property_still_rejects_broken_supplied_references() {
    let mut d = fixture();
    let p = &mut d.properties[0];
    p.kind = ValueKind::NotAvailable;
    p.value = None;
    p.unit = None;
    p.references[0].source_id = "absent".into();
    assert!(codes(&d).contains(&"broken_reference".into()));
}

#[test]
fn excess_concentration_precision_is_rejected_before_float_rounding() {
    let source = include_str!("fixtures/synthetic-sds.json");
    let changed = source.replace("\"min\": 100", "\"min\": 0.099999999999999999999");
    assert!(Document::from_json(&changed).is_err());
    let scientific = source.replace("\"min\": 100", "\"min\": 1e-9");
    assert!(Document::from_json(&scientific).is_ok());
    let mut d = fixture();
    d.composition.components[0].concentration.min = 0.000000001;
    let text = d.to_json().unwrap();
    let parsed = Document::from_json(&text).unwrap();
    assert_eq!(
        parsed.composition.components[0].concentration.min,
        0.000000001
    );
    assert_eq!(
        parsed.mixture_input().unwrap().components[0]
            .concentration
            .as_ref()
            .unwrap()
            .min
            .to_string(),
        "0.000000001"
    );
}

fn finding(d: &Document, code: &str, severity: Severity) {
    let report = d.validate();
    assert!(
        report
            .issues
            .iter()
            .any(|i| i.code == code && i.severity == severity),
        "missing {code}: {report:?}"
    );
    if severity == Severity::Error {
        assert!(!report.consistent);
    }
}

#[test]
fn invalid_metadata_is_reported_together_without_losing_source_findings() {
    let mut d = fixture();
    d.schema_version = 2;
    d.supersedes = Some("2026-12-28".parse().unwrap());
    d.product.cas = Some("71-43-3".into());
    d.sources.get_mut("qa").unwrap().sha256 = "z".repeat(64);
    for code in [
        "schema_version",
        "revision_date",
        "invalid_cas",
        "source_metadata",
    ] {
        finding(&d, code, Severity::Error);
    }
    assert!(d.mixture_input().is_err());
}

#[test]
fn later_source_is_a_review_warning_and_does_not_rewrite_issue_date() {
    let mut d = fixture();
    d.sources.get_mut("qa").unwrap().retrieved_on = "2026-12-28".parse().unwrap();
    finding(&d, "later_source", Severity::Warning);
    assert!(d.validate().consistent);
    assert_eq!(d.issued_on.to_string(), "2026-12-27");
}

#[test]
fn reported_facts_require_references_and_nonempty_locators() {
    let mut d = fixture();
    d.sections[0].references.clear();
    finding(&d, "missing_source", Severity::Error);
    let mut d = fixture();
    d.sections[0].references[0].locator.clear();
    finding(&d, "broken_reference", Severity::Error);
}

#[test]
fn ingredient_identifiers_are_unique_and_invalid_cas_is_not_withheld_identity() {
    let mut d = fixture();
    d.composition
        .components
        .push(d.composition.components[0].clone());
    finding(&d, "component_id", Severity::Error);
    let mut d = fixture();
    d.composition.components[0].id.clear();
    finding(&d, "component_id", Severity::Error);
    let mut d = fixture();
    d.composition.components[0].cas = Some("71-43-3".into());
    finding(&d, "invalid_cas", Severity::Error);
    d.composition.components[0].cas = None;
    d.composition.components[0].identity_note.clear();
    finding(&d, "unresolved_identity", Severity::Warning);
    assert!(d.validate().consistent);
}

#[test]
fn mixed_bases_cannot_be_summed_and_product_cas_does_not_identify_ingredients() {
    let mut d = fixture();
    d.composition.components[0].concentration.min = 50.0;
    d.composition.components[0].concentration.max = 50.0;
    let mut second = d.composition.components[0].clone();
    second.id = "second".into();
    d.composition.components.push(second);
    finding(&d, "product_cas_mixture", Severity::Warning);
    assert!(d.validate().consistent);
    d.composition.components[1].concentration.basis = Basis::VolumePercent;
    finding(&d, "composition_basis", Severity::Warning);
    assert!(d.validate().consistent);
}

#[test]
fn property_results_cannot_contradict_their_section_or_omit_units() {
    let mut d = fixture();
    d.properties[0].section = 7;
    finding(&d, "property_section", Severity::Error);
    let mut d = fixture();
    d.properties[0].unit = None;
    finding(&d, "property_value", Severity::Error);
    d.properties[0].unit = Some("dimensionless".into());
    d.properties[0].value = Some("  ".into());
    finding(&d, "property_value", Severity::Error);
    let mut d = fixture();
    d.sections[8].state = InformationState::NotAvailable;
    finding(&d, "property_section_state", Severity::Error);
}

#[test]
fn ghs_name_fallback_and_group_evidence_keep_identity_limits_explicit() {
    let mut d = fixture();
    d.product.cas = None;
    d.product.name = "  Synthetic QA material  ".into();
    assert!(d.validate().consistent, "{:?}", d.validate());
    d.product.name = "different synthetic material".into();
    finding(&d, "ghs_identity", Severity::Error);
    let mut d = fixture();
    d.ghs[0].record.cas_numbers.push("71-43-2".into());
    finding(&d, "ghs_group", Severity::Warning);
    assert!(d.validate().consistent);
    d.sections[1].state = InformationState::NotAvailable;
    finding(&d, "ghs_section_state", Severity::Error);
}

#[test]
fn regulatory_claim_dates_and_section_state_are_checked_even_after_review() {
    let mut d = fixture();
    d.regulations.push(RegulatoryClaim {
        law: chemilva_regulatory::registry::Law::JpIshl,
        subject: Subject::Product,
        as_of: "2026-12-26".parse().unwrap(),
        status: chemilva_regulatory::Status::NeedsReview,
        conditions_verified: false,
        rationale: "Synthetic QA claim; no legal conclusion".into(),
        references: vec![Reference {
            source_id: "qa".into(),
            locator: "QA".into(),
        }],
    });
    finding(&d, "regulatory_date", Severity::Warning);
    assert!(d.validate().consistent);
    d.sections[14].state = InformationState::NotAvailable;
    finding(&d, "regulatory_section_state", Severity::Error);
}

#[test]
fn mixture_export_preserves_each_basis_and_rejects_excess_upper_precision() {
    for (basis, expected) in [
        (
            Basis::VolumePercent,
            chemilva_regulatory::mixture::Basis::VolumePercent,
        ),
        (
            Basis::MolePercent,
            chemilva_regulatory::mixture::Basis::MolePercent,
        ),
    ] {
        let mut d = fixture();
        d.composition.components[0].concentration.basis = basis;
        assert_eq!(d.mixture_input().unwrap().components[0].basis, expected);
    }
    let mut d = fixture();
    d.composition.complete = false;
    d.composition.components[0].concentration.min = 0.0;
    d.composition.components[0].concentration.max = 0.1234567891;
    assert!(d.validate().consistent);
    assert!(d.mixture_input().is_err());
}

#[test]
fn json_validation_reports_errors_and_nonfinite_composition_is_not_serializable() {
    let mut d = fixture();
    d.supplier.contact.clear();
    let report: ValidationReport =
        serde_json::from_str(&validate_json(&d.to_json().unwrap()).unwrap()).unwrap();
    assert!(!report.consistent);
    assert!(report.issues.iter().any(|i| i.path == "supplier.contact"));
    assert!(validate_json("not JSON").is_err());
    d.composition.components[0].concentration.min = f64::NAN;
    assert!(d.to_json().is_err());
}

#[test]
fn empty_composition_fails_when_complete_and_warns_when_partial() {
    let mut d = fixture();
    d.composition.components.clear();
    finding(&d, "empty_composition", Severity::Error);
    assert!(d.mixture_input().is_err());
    d.composition.complete = false;
    finding(&d, "empty_composition", Severity::Warning);
    finding(&d, "incomplete_composition", Severity::Warning);
    assert!(d.validate().consistent);
}
