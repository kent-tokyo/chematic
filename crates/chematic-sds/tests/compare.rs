//! Synthetic revisions only; no statement about any real substance.
use chematic_sds::*;

fn fixture() -> Document {
    Document::from_json(include_str!("fixtures/synthetic-sds.json")).unwrap()
}

fn component(base: &Component, id: &str, cas: Option<&str>, min: f64, max: f64) -> Component {
    let mut c = base.clone();
    c.id = id.into();
    c.name = format!("Synthetic ingredient {id}");
    c.cas = cas.map(Into::into);
    c.concentration.min = min;
    c.concentration.max = max;
    c
}

fn density(d: &mut Document, value: &str, unit: &str) {
    d.properties[0].name = "Density".into();
    d.properties[0].value = Some(value.into());
    d.properties[0].unit = Some(unit.into());
}

/// The seven rows of the request: revision date, two composition changes, GHS
/// category, density in another unit, regulatory statement and supplier address.
fn revisions() -> (Document, Document) {
    let mut old = fixture();
    let base = old.composition.components[0].clone();
    old.composition.complete = false;
    old.composition.components = vec![component(&base, "a", Some("71-43-2"), 10.0, 15.0)];
    old.ghs[0].record.classifications[0].raw = "区分2".into();
    density(&mut old, "1.20", "g/cm³");
    let mut new = old.clone();
    new.revision = "2".into();
    new.supersedes = Some(old.issued_on.clone());
    new.issued_on = "2027-10-01".parse().unwrap();
    new.composition.components = vec![
        component(&base, "a", Some("71-43-2"), 15.0, 20.0),
        component(&base, "b", Some("108-88-3"), 1.0, 3.0),
    ];
    new.ghs[0].record.classifications[0].raw = "区分1".into();
    density(&mut new, "1200", "kg/m3");
    new.sections[14].text = "Synthetic: now listed.".into();
    new.supplier.address = "Another fictional address".into();
    (old, new)
}

fn find<'a>(diff: &'a Diff, code: &str) -> &'a Change {
    diff.changes
        .iter()
        .find(|c| c.code == code)
        .unwrap_or_else(|| panic!("missing {code}: {diff:?}"))
}

#[test]
fn revision_differences_are_classified_by_meaning() {
    let (old, new) = revisions();
    let diff = compare(&old, &new);
    assert!(diff.requires_review);
    for (code, impact) in [
        ("issued_on_changed", Impact::Administrative),
        ("concentration_changed", Impact::Review),
        ("component_added", Impact::Review),
        ("ghs_classification_changed", Impact::Review),
        ("property_notation_changed", Impact::Equivalent),
        ("section_text_changed", Impact::Review),
        ("supplier_address_changed", Impact::Administrative),
    ] {
        assert_eq!(find(&diff, code).impact, impact, "{code}");
    }
    assert_eq!(diff.changes.len(), 8, "{diff:?}");
    let text = compare_json(&old.to_json().unwrap(), &new.to_json().unwrap()).unwrap();
    assert!(text.contains("\"ghs_classification_changed\""));
}

#[test]
fn identical_and_reordered_documents_have_no_changes() {
    let (_, mut new) = revisions();
    assert!(compare(&new, &new).changes.is_empty());
    let original = new.clone();
    new.composition.components.reverse();
    assert!(compare(&original, &new).changes.is_empty());
    let mut other = original.properties[0].clone();
    other.name = "Another".into();
    new.properties.insert(0, other);
    let mut longer = original.clone();
    longer.properties.push(new.properties[0].clone());
    assert!(compare(&longer, &new).changes.is_empty());
}

#[test]
fn metadata_identity_and_state_changes_are_reported() {
    let (old, mut new) = revisions();
    new.issued_on = "2026-01-01".parse().unwrap();
    new.supersedes = Some("2020-01-01".parse().unwrap());
    new.language = "ja".into();
    new.product.id = "OTHER".into();
    new.composition.complete = true;
    new.sections[0].state = InformationState::NotAvailable;
    new.sections.remove(15);
    let diff = compare(&old, &new);
    for code in [
        "revision_date_order",
        "supersedes_mismatch",
        "language_changed",
        "product_id_changed",
        "composition_completeness_changed",
        "section_state_changed",
        "section_presence_changed",
    ] {
        find(&diff, code);
    }
    assert!(
        !diff
            .changes
            .iter()
            .any(|c| c.code == "section_text_changed")
    );
}

#[test]
fn components_pair_uniquely_or_are_called_ambiguous() {
    let base = fixture().composition.components[0].clone();
    let mut old = fixture();
    let mut new = fixture();
    let mut a = component(&base, "x", None, 1.0, 1.0);
    a.name = "Same".into();
    let mut b = component(&base, "y", None, 2.0, 2.0);
    b.name = "Same".into();
    old.composition.components = vec![a.clone(), b];
    let mut renumbered = a.clone();
    renumbered.id = "z".into();
    renumbered.concentration.max = 4.0;
    new.composition.components = vec![renumbered];
    let diff = compare(&old, &new);
    assert!(diff.changes.iter().all(|c| c.code != "component_removed"));
    assert!(diff.changes.iter().any(|c| c.code == "component_ambiguous"));

    let mut old = fixture();
    let mut new = fixture();
    old.composition.components = vec![component(&base, "a", Some("71-43-2"), 1.0, 2.0)];
    let mut c = component(&base, "a", Some("108-88-3"), 1.0, 2.0);
    c.concentration.basis = Basis::VolumePercent;
    c.identity_note = "changed".into();
    new.composition.components = vec![c];
    let diff = compare(&old, &new);
    for code in [
        "component_identity_changed",
        "concentration_basis_changed",
        "component_identity_note_changed",
    ] {
        find(&diff, code);
    }
    new.composition.components.clear();
    find(&compare(&old, &new), "component_removed");
}

#[test]
fn ghs_notation_labels_and_endpoints() {
    let mut old = fixture();
    old.ghs[0].record.classifications[0].endpoint = "引火性液体".into();
    old.ghs[0].record.classifications[0].raw = "区分2".into();
    let mut new = old.clone();
    new.ghs[0].record.classifications[0].endpoint = "Flammable liquids".into();
    new.ghs[0].record.classifications[0].raw = "Category 2".into();
    new.ghs[0].record.classifications[0].signal_words = vec!["Danger".into(), "Warning".into()];
    let diff = compare(&old, &new);
    assert_eq!(
        find(&diff, "ghs_notation_changed").impact,
        Impact::Equivalent
    );
    assert!(!diff.requires_review, "{diff:?}");
    new.ghs[0].record.classifications[0].raw = "区分2（肝臓）".into();
    find(&compare(&old, &new), "ghs_qualifier_changed");
    new.ghs[0].record.classifications[0].raw = "unreadable".into();
    find(&compare(&old, &new), "ghs_comparison_undetermined");
    new.ghs[0].record.classifications[0]
        .hazard_statements
        .clear();
    find(&compare(&old, &new), "ghs_label_changed");
    new.ghs[0].record.classifications[0].endpoint = "Skin sensitization".into();
    let diff = compare(&old, &new);
    find(&diff, "ghs_endpoint_added");
    find(&diff, "ghs_endpoint_removed");
}

#[test]
fn properties_and_claims_report_what_cannot_be_judged() {
    let mut old = fixture();
    density(&mut old, "1.2", "g/cm3");
    let mut new = old.clone();
    for (value, unit, code) in [
        ("1.5", "g/cm3", "property_value_changed"),
        ("1.2", "furlong", "property_comparison_undetermined"),
    ] {
        density(&mut new, value, unit);
        find(&compare(&old, &new), code);
    }
    new = old.clone();
    new.properties[0].kind = ValueKind::Measured;
    new.properties[0].method = Some("another".into());
    new.properties[0].conditions = "20 C".into();
    let diff = compare(&old, &new);
    for code in [
        "property_kind_changed",
        "property_method_changed",
        "property_conditions_changed",
    ] {
        find(&diff, code);
    }
    new = old.clone();
    new.properties.push(new.properties[0].clone());
    new.properties[1].value = Some("9".into());
    find(&compare(&old, &new), "property_added");
    find(&compare(&new, &old), "property_removed");

    let claim = RegulatoryClaim {
        law: chematic_regulatory::registry::Law::JpIshl,
        subject: Subject::Component { id: "a".into() },
        as_of: old.issued_on.clone(),
        status: chematic_regulatory::Status::NeedsReview,
        conditions_verified: false,
        rationale: "Synthetic".into(),
        references: Vec::new(),
    };
    new = old.clone();
    new.regulations.push(claim);
    find(&compare(&old, &new), "regulatory_claim_added");
    find(&compare(&new, &old), "regulatory_claim_removed");
    let mut changed = new.clone();
    changed.regulations[0].rationale = "Other".into();
    find(&compare(&new, &changed), "regulatory_claim_changed");
}
