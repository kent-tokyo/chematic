use chemilva_sds::{Area, Document, Outcome};
use serde_json::{Value, json};

const FIXTURE: &str = include_str!("fixtures/synthetic-sds.json");

fn base() -> Value {
    serde_json::from_str(FIXTURE).unwrap()
}

/// The fixture plus a matching reviewed claim: every area has something to pass.
fn complete() -> Value {
    let mut d = base();
    d["jurisdiction"] = "JP".into();
    d["regulations"] = json!([{"law": "jp_prtr", "subject": {"kind": "product"}, "as_of": "2026-12-27",
        "status": "applicable", "conditions_verified": true, "rationale": "synthetic",
        "references": [{"source_id": "qa", "locator": "synthetic"}]}]);
    d
}

fn run(d: &Value) -> (Outcome, Vec<(Area, Outcome)>, Vec<String>) {
    let r = Document::from_json(&d.to_string())
        .unwrap()
        .validate_detailed();
    assert_eq!(r.external_verification, "not_performed");
    (
        r.outcome,
        r.checks.iter().map(|c| (c.area, c.outcome)).collect(),
        r.findings.iter().map(|f| f.code.clone()).collect(),
    )
}

fn area(d: &Value, area: Area) -> Outcome {
    run(d).1.iter().find(|c| c.0 == area).unwrap().1
}

fn has(d: &Value, code: &str) -> bool {
    run(d).2.iter().any(|c| c == code)
}

fn component(id: &str, min: &str, max: &str, basis: &str) -> Value {
    let mut c = base()["composition"]["components"][0].clone();
    c["id"] = id.into();
    let number = |s| serde_json::from_str::<Value>(s).unwrap();
    c["concentration"] = json!({"min": number(min), "max": number(max), "basis": basis});
    c
}

#[test]
fn passed_requires_every_area_to_be_evaluated_and_clean() {
    assert_eq!(run(&complete()).0, Outcome::Passed);
    // The plain fixture carries no regulatory claim: not a success.
    assert_eq!(run(&base()).0, Outcome::NeedsReview);
    assert_eq!(area(&base(), Area::Regulatory), Outcome::NotEvaluated);
}

#[test]
fn empty_composition_never_passes() {
    let mut d = complete();
    d["composition"]["components"] = json!([]);
    assert_eq!(area(&d, Area::Composition), Outcome::Failed);
    assert_eq!(run(&d).0, Outcome::Failed);
    d["composition"]["complete"] = false.into();
    assert_eq!(area(&d, Area::Composition), Outcome::NeedsReview);
    assert!(has(&d, "composition_not_disclosed"));
}

#[test]
fn totals_are_exact_at_the_100_percent_boundary() {
    let with = |components: Vec<Value>, complete_flag: bool| {
        let mut d = complete();
        d["composition"]["components"] = components.into();
        d["composition"]["complete"] = complete_flag.into();
        d
    };
    let two = |a: &str, b: &str| {
        vec![
            component("a", a, a, "mass_percent"),
            component("b", b, b, "mass_percent"),
        ]
    };
    assert_eq!(
        area(
            &with(two("99.999999999", "0.000000001"), true),
            Area::Composition
        ),
        Outcome::Passed
    );
    // Within the legacy float tolerance, but exactly over 100.
    let over = with(two("100", "0.000000001"), false);
    assert!(has(&over, "composition_total_over"));
    let under = with(two("99", "0.999999999"), true);
    assert!(has(&under, "composition_total_under"));
}

#[test]
fn mixed_bases_are_not_summed_but_ranges_are_checked() {
    let mut d = complete();
    d["composition"]["components"] = json!([
        component("a", "90", "90", "mass_percent"),
        component("b", "90", "90", "mole_percent")
    ]);
    assert!(has(&d, "composition_total_not_evaluated"));
    assert!(!has(&d, "composition_total_over"));
    assert_eq!(area(&d, Area::Composition), Outcome::NeedsReview);
    d["composition"]["components"][1]["concentration"]["max"] = 101.into();
    assert_eq!(area(&d, Area::Composition), Outcome::Failed);
}

#[test]
fn section_problems_name_their_cause_and_place() {
    let mut d = complete();
    d["sections"].as_array_mut().unwrap().remove(3);
    assert!(has(&d, "section_missing"));
    let mut d = complete();
    d["sections"][1]["number"] = 1.into();
    assert!(has(&d, "section_duplicate"));
    let mut d = complete();
    d["sections"].as_array_mut().unwrap().swap(0, 1);
    assert!(has(&d, "section_order"));
    assert_eq!(area(&d, Area::Structure), Outcome::Failed);
    let mut d = complete();
    d["sections"][0]["references"][0]["source_id"] = "none".into();
    let r = Document::from_json(&d.to_string())
        .unwrap()
        .validate_detailed();
    let f = r
        .findings
        .iter()
        .find(|f| f.code == "broken_reference")
        .unwrap();
    assert_eq!(f.path, "sections.1");
    assert_eq!(f.references[0].source_id, "none");
}

#[test]
fn identity_states_stay_distinct() {
    let mut d = complete();
    d["composition"]["components"][0]["cas"] = "71-43-3".into();
    assert!(has(&d, "invalid_cas"));
    assert_eq!(area(&d, Area::Identity), Outcome::Failed);
    d["composition"]["components"][0]["cas"] = Value::Null;
    assert!(has(&d, "identity_not_disclosed"));
    d["composition"]["components"][0]["identity_note"] = "".into();
    assert!(has(&d, "unresolved_identity"));
    let mut d = complete();
    d["ghs"][0]["record"]["cas_numbers"] = json!(["9999999-99-5", "71-43-2"]);
    assert!(has(&d, "ghs_group"));
}

#[test]
fn ingredient_evidence_is_not_a_product_classification() {
    let mut d = complete();
    d["ghs"][0]["subject"] = json!({"kind": "component", "id": "a"});
    assert!(has(&d, "product_classification_unverified"));
    assert_eq!(area(&d, Area::Ghs), Outcome::NeedsReview);
    d["ghs"] = json!([]);
    assert_eq!(area(&d, Area::Ghs), Outcome::NotEvaluated);
}

#[test]
fn only_explicitly_equivalent_classifications_are_merged() {
    let second = |raw: &str| {
        let mut d = complete();
        let mut e = d["ghs"][0].clone();
        e["record"]["classifications"][0]["raw"] = raw.into();
        d["ghs"].as_array_mut().unwrap().push(e);
        d
    };
    let raw = base()["ghs"][0]["record"]["classifications"][0]["raw"]
        .as_str()
        .unwrap()
        .to_string();
    let variant = second(&raw.replace('1', "１"));
    assert!(has(&variant, "ghs_notation_variant"));
    assert_eq!(area(&variant, Area::Ghs), Outcome::Passed);
    let different = second("区分1（条件C）、区分3（条件B）");
    assert!(has(&different, "ghs_conflict"));
    assert_eq!(area(&different, Area::Ghs), Outcome::NeedsReview);
    let mut undated = second(&raw);
    undated["ghs"][1]["record"]["classifications"][0]["classified_in"] = "2019".into();
    assert!(has(&undated, "ghs_condition_missing"));
}

#[test]
fn regulatory_claims_keep_their_errors_warnings_and_basis_date() {
    let mut d = complete();
    d["regulations"][0]["conditions_verified"] = false.into();
    assert_eq!(area(&d, Area::Regulatory), Outcome::Failed);
    let mut d = complete();
    d["regulations"][0]["as_of"] = "2026-01-01".into();
    assert!(has(&d, "regulatory_date"));
    let mut d = complete();
    d["regulations"][0]["status"] = "needs_review".into();
    assert!(has(&d, "regulatory_claim_unresolved"));
    let mut d = complete();
    d["regulations"] = json!([]);
    d["sections"][14]["state"] = "not_applicable".into();
    let r = Document::from_json(&d.to_string())
        .unwrap()
        .validate_detailed();
    assert_eq!(r.as_of.to_string(), "2026-12-27");
    assert_eq!(r.checks[5].reasons, ["declared_not_applicable"]);
}

#[test]
fn property_kinds_and_provenance_survive_and_legacy_report_is_unchanged() {
    for kind in ["measured", "calculated", "predicted"] {
        let mut d = complete();
        d["properties"][0]["kind"] = kind.into();
        let doc = Document::from_json(&d.to_string()).unwrap();
        let back: Value = serde_json::from_str(&doc.to_json().unwrap()).unwrap();
        assert_eq!(back["properties"], d["properties"]);
        assert_eq!(area(&d, Area::Properties), Outcome::Passed);
    }
    let mut d = complete();
    d["properties"][0] = json!({"section": 9, "name": "n", "kind": "not_available", "value": null,
        "unit": null, "conditions": "", "method": null, "references": []});
    assert_eq!(area(&d, Area::Properties), Outcome::NotEvaluated);
    let mut d = complete();
    d["composition"]["components"] = json!([]);
    let legacy = Document::from_json(&d.to_string()).unwrap().validate();
    assert!(legacy.consistent, "the legacy judgement must not change");
}
