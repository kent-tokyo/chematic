use chemilva_regulatory::{Status, mixture::*};
fn fixture() -> (RuleSet, Mixture) {
    (
        RuleSet::from_json(include_str!("fixtures/synthetic-rules.json")).unwrap(),
        Mixture::from_json(include_str!("fixtures/synthetic-mixture.json")).unwrap(),
    )
}
fn status(r: &RuleSet, m: &Mixture) -> Status {
    r.evaluate(m, &"2026-12-27".parse().unwrap())
        .unwrap()
        .assessments[0]
        .status
}
fn pct(s: &str) -> Percent {
    s.parse().unwrap()
}
fn range(a: &str, b: &str) -> Option<Interval> {
    Some(Interval {
        min: pct(a),
        max: pct(b),
    })
}

#[test]
fn rule_provenance_and_verified_scope_are_required_before_evaluation() {
    let (rules, _) = fixture();
    let original = serde_json::to_value(rules).unwrap();
    for (pointer, value) in [
        ("/schema_version", serde_json::json!(2)),
        ("/verified_through", serde_json::json!("2026-12-28")),
        ("/rules/0/id", serde_json::json!("")),
        ("/rules/0/title", serde_json::json!("")),
        ("/rules/0/forms", serde_json::json!(["unknown"])),
        ("/rules/0/conversion_basis", serde_json::json!("")),
        ("/sources/qa/sha256", serde_json::json!("z".repeat(64))),
    ] {
        let mut data = original.clone();
        *data.pointer_mut(pointer).unwrap() = value;
        assert!(
            RuleSet::from_json(&data.to_string()).is_err(),
            "accepted {pointer}"
        );
    }
}

#[test]
fn incomplete_or_infeasible_mixture_inputs_are_errors_not_negative_assessments() {
    let (_, mixture) = fixture();
    let original = serde_json::to_value(mixture).unwrap();
    for (pointer, value) in [
        ("/id", serde_json::json!("")),
        ("/components", serde_json::json!([])),
        ("/components/0/id", serde_json::json!("")),
        ("/components/0/name", serde_json::json!("")),
        ("/components/0/cas", serde_json::json!("71-43-3")),
        (
            "/components/0/concentration",
            serde_json::json!({"min":"100","max":"100"}),
        ),
        (
            "/components/0/concentration",
            serde_json::json!({"min":"1","max":"0"}),
        ),
        ("/sources/qa/url", serde_json::json!("")),
    ] {
        let mut data = original.clone();
        *data.pointer_mut(pointer).unwrap() = value;
        assert!(
            Mixture::from_json(&data.to_string()).is_err(),
            "accepted {pointer}"
        );
    }
}

#[test]
fn json_evaluation_preserves_evidence_and_rejects_invalid_dates_and_documents() {
    let rules = include_str!("fixtures/synthetic-rules.json");
    let mixture = include_str!("fixtures/synthetic-mixture.json");
    let report: serde_json::Value =
        serde_json::from_str(&evaluate_json(rules, mixture, "2026-12-27").unwrap()).unwrap();
    assert_eq!(report["assessments"][0]["status"], "applicable");
    assert!(report["rule_sources"]["qa"].is_object());
    assert!(report["input_sources"]["qa"].is_object());
    assert!(evaluate_json(rules, mixture, "2026-02-29").is_err());
    assert!(evaluate_json("not JSON", mixture, "2026-12-27").is_err());
    assert!(evaluate_json(rules, "not JSON", "2026-12-27").is_err());
}

#[test]
fn exact_decimal_boundary_and_inclusive_exclusive_thresholds() {
    let (mut r, mut m) = fixture();
    assert_eq!(status(&r, &m), Status::Applicable);
    r.rules[0].threshold.inclusive = false;
    assert_eq!(status(&r, &m), Status::NotApplicable);
    r.rules[0].threshold.inclusive = true;
    m.components[0].concentration = range("0.299999999", "0.299999999");
    m.components[1].concentration = range("99.700000001", "99.700000001");
    assert_eq!(status(&r, &m), Status::NotApplicable);
    m.components[0].concentration = range("0.299999999", "0.300000001");
    m.components[1].concentration = range("99.699999999", "99.700000001");
    assert_eq!(status(&r, &m), Status::NeedsReview);
}
#[test]
fn exact_group_aggregation_and_explicit_negative_memberships() {
    let (mut r, mut m) = fixture();
    r.rules[0].target = Target::Group {
        id: "qa-group".into(),
    };
    assert_eq!(status(&r, &m), Status::InsufficientInformation);
    let refs = m.components[0].references.clone();
    for c in &mut m.components {
        c.memberships.push(Membership {
            group_id: "qa-group".into(),
            state: Truth::Yes,
            references: refs.clone(),
        });
    }
    m.components[0].concentration = range("0.1", "0.1");
    m.components[1].concentration = range("0.2", "0.2");
    let mut remainder = m.components[1].clone();
    remainder.id = "rest".into();
    remainder.concentration = range("99.7", "99.7");
    remainder.memberships[0].state = Truth::No;
    m.components.push(remainder);
    let a = &r
        .evaluate(&m, &"2026-12-27".parse().unwrap())
        .unwrap()
        .assessments[0];
    assert_eq!(a.total.min, pct("0.3"));
    assert_eq!(a.status, Status::Applicable);
}
#[test]
fn missing_information_and_exclusions_never_become_implicit_negatives() {
    let (mut r, mut m) = fixture();
    m.facts.clear();
    assert_eq!(status(&r, &m), Status::InsufficientInformation);
    let (rr, mut mm) = fixture();
    mm.facts[1].state = Truth::Yes;
    assert_eq!(status(&rr, &mm), Status::NotApplicable);
    m = fixture().1;
    m.components[0].concentration = None;
    assert_eq!(status(&r, &m), Status::InsufficientInformation);
    m = fixture().1;
    m.components[0].basis = Basis::VolumePercent;
    assert_eq!(status(&r, &m), Status::InsufficientInformation);
    m = fixture().1;
    m.components[0].cas = None;
    assert_eq!(status(&r, &m), Status::InsufficientInformation);
    m = fixture().1;
    r.rules[0].threshold.value = pct("1");
    m.composition_complete = false;
    assert_eq!(status(&r, &m), Status::InsufficientInformation);
}
#[test]
fn salts_hydrates_and_isomers_require_explicit_sourced_relationships() {
    for form in [Form::Salt, Form::Hydrate, Form::Isomer] {
        let (mut r, mut m) = fixture();
        r.rules[0].forms.push(form);
        m.components[0].cas = Some("64-17-5".into());
        m.components[0].form = form;
        assert_eq!(status(&r, &m), Status::InsufficientInformation);
        m.components[0].relationships.push(Relationship {
            parent_cas: "9999999-99-5".into(),
            form,
            state: Truth::Yes,
            references: fixture().1.components[0].references.clone(),
        });
        // Exclude the unrelated remainder explicitly under the extended derivative scope.
        m.components[1].relationships.push(Relationship {
            parent_cas: "9999999-99-5".into(),
            form,
            state: Truth::No,
            references: fixture().1.components[1].references.clone(),
        });
        assert_eq!(status(&r, &m), Status::Applicable);
    }
}
#[test]
fn equivalent_mass_conversion_is_explicit_and_rounds_outward() {
    let (mut r, mut m) = fixture();
    r.rules[0].conversion_basis = Some("QA element".into());
    assert_eq!(status(&r, &m), Status::InsufficientInformation);
    m.components[0].conversions.push(Conversion {
        basis: "QA element".into(),
        numerator: 1,
        denominator: 3,
        references: fixture().1.components[0].references.clone(),
    });
    r.rules[0].threshold.value = pct("0.1");
    assert_eq!(status(&r, &m), Status::Applicable);
    r.rules[0].threshold.value = pct("0.033333333");
    m.components[0].concentration = range("0.1", "0.1");
    m.components[1].concentration = range("99.9", "99.9");
    let a = &r
        .evaluate(&m, &"2026-12-27".parse().unwrap())
        .unwrap()
        .assessments[0];
    assert_eq!(a.total.min, pct("0.033333333"));
    assert_eq!(a.total.max, pct("0.033333334"));
}
#[test]
fn a_date_after_verification_is_calculated_without_a_conclusion() {
    let (rules, mixture) = fixture();
    let mut open = serde_json::to_value(rules).unwrap();
    *open.pointer_mut("/coverage/until").unwrap() = serde_json::Value::Null;
    let rules = RuleSet::from_json(&open.to_string()).unwrap();
    let mut later = serde_json::to_value(mixture).unwrap();
    *later.pointer_mut("/as_of").unwrap() = serde_json::json!("2027-06-01");
    let later = Mixture::from_json(&later.to_string()).unwrap();
    let report = rules
        .evaluate(&later, &"2027-06-01".parse().unwrap())
        .unwrap();
    assert!(!report.assessments.is_empty());
    for a in &report.assessments {
        assert!(!matches!(
            a.status,
            Status::Applicable | Status::NotApplicable
        ));
        assert!(
            a.reasons
                .iter()
                .any(|r| r == "outside_verified_rule_period")
        );
        assert!(!a.contributions.is_empty() || a.reasons.len() > 1);
    }
}

#[test]
fn conflicts_stale_rules_and_invalid_inputs_are_visible() {
    let (r, mut m) = fixture();
    let mut f = m.facts[1].clone();
    f.state = Truth::Yes;
    m.facts.push(f);
    assert_eq!(status(&r, &m), Status::NeedsReview);
    let a = r.evaluate(&m, &"2026-12-28".parse().unwrap()).unwrap();
    assert_eq!(a.assessments[0].status, Status::InsufficientInformation);
    m.components[0].references[0].source_id = "missing".into();
    assert!(r.evaluate(&m, &"2026-12-27".parse().unwrap()).is_err());
    for s in [
        "NaN",
        "-1",
        "1e-3",
        "100.000000001",
        "0.1234567890",
        "é",
        "0.",
    ] {
        assert!(s.parse::<Percent>().is_err(), "{s}");
    }
}

#[test]
fn official_prtr_rules_keep_special_thresholds_exemptions_and_element_bases() {
    let mut r = RuleSet::japan_prtr().unwrap();
    assert_eq!(r.rules.len(), 649);
    assert_eq!(
        r.rules
            .iter()
            .filter(|r| r.threshold.value == pct("0.1"))
            .count(),
        23
    );
    assert_eq!(
        r.rules
            .iter()
            .filter(|r| r.conversion_basis.is_some())
            .count(),
        25
    );
    r.rules.retain(|v| v.title == "ベンゼン");
    assert_eq!(r.rules[0].id, "jp-prtr:appendix-1:452");
    let mut m = fixture().1;
    m.components[0].cas = Some("71-43-2".into());
    m.components[0].memberships.push(Membership {
        group_id: r.rules[0].id.clone(),
        state: Truth::Yes,
        references: fixture().1.components[0].references.clone(),
    });
    m.components[1].cas = Some("64-17-5".into());
    m.components[1].memberships.push(Membership {
        group_id: r.rules[0].id.clone(),
        state: Truth::No,
        references: fixture().1.components[1].references.clone(),
    });
    m.facts.clear();
    let refs = m.components[0].references.clone();
    for key in &r.rules[0].required_facts {
        m.facts.push(Fact {
            key: key.clone(),
            state: Truth::Yes,
            references: refs.clone(),
        });
    }
    for key in &r.rules[0].exemptions {
        m.facts.push(Fact {
            key: key.clone(),
            state: Truth::No,
            references: refs.clone(),
        });
    }
    // Only membership/exclusions are synthetic reviewed input; the legal rules are real.
    assert_eq!(status(&r, &m), Status::Applicable);
    for i in 1..m.facts.len() {
        m.facts[i].state = Truth::Yes;
        assert_eq!(status(&r, &m), Status::NotApplicable);
        m.facts[i].state = Truth::No;
    }
}

#[test]
fn contradictory_membership_and_derivative_forms_need_review() {
    let (mut r, mut m) = fixture();
    r.rules[0].target = Target::Group { id: "g".into() };
    let refs = m.components[0].references.clone();
    for state in [Truth::Yes, Truth::No] {
        m.components[0].memberships.push(Membership {
            group_id: "g".into(),
            state,
            references: refs.clone(),
        });
    }
    assert_eq!(status(&r, &m), Status::NeedsReview);
    let (mut r, mut m) = fixture();
    r.rules[0].forms.push(Form::Salt);
    m.components[0].cas = Some("64-17-5".into());
    m.components[0].relationships.push(Relationship {
        parent_cas: "9999999-99-5".into(),
        form: Form::Salt,
        state: Truth::Yes,
        references: refs,
    });
    assert_eq!(status(&r, &m), Status::NeedsReview);
}
