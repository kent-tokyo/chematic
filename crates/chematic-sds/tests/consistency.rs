use chematic_sds::*;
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
        law: chematic_regulatory::registry::Law::JpIshl,
        subject: Subject::Product,
        as_of: "2026-12-27".parse().unwrap(),
        status: chematic_regulatory::Status::NotApplicable,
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
        chematic_regulatory::mixture::Form::Unknown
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
