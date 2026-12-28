//! Synthetic data only; the codes and classes describe no real product.
use chematic_sds::*;
use serde_json::{Value, json};

const BASE: &str = include_str!("fixtures/synthetic-sds.json");

fn with_details(details: Value, edit: impl FnOnce(&mut Value)) -> StructuredDocument {
    let mut v: Value = serde_json::from_str(BASE).unwrap();
    v["schema_version"] = json!(2);
    v["ghs"] = json!([]);
    v["details"] = details;
    edit(&mut v);
    StructuredDocument::from_json(&v.to_string()).unwrap()
}

fn summary(classes: &[(&str, &str)], codes: &[&str]) -> Value {
    let classes: Vec<_> = classes
        .iter()
        .map(|(e, c)| json!({"endpoint": e, "category": c}))
        .collect();
    let signal = (!codes.is_empty()).then_some("Danger");
    json!({"classifications": classes, "hazard_statements": codes, "signal_word": signal})
}

fn flash(v: &mut Value, value: &str, unit: &str) {
    v["properties"][0]["name"] = json!("引火点");
    v["properties"][0]["value"] = json!(value);
    v["properties"][0]["unit"] = json!(unit);
}

fn codes(d: &StructuredDocument) -> Vec<String> {
    d.validate().issues.into_iter().map(|i| i.code).collect()
}

fn has(d: &StructuredDocument, code: &str) -> bool {
    codes(d).iter().any(|c| c == code)
}

#[test]
fn version_one_roundtrips_and_version_two_requires_its_number() {
    let d = StructuredDocument::from_json(BASE).unwrap();
    assert!(d.details.is_empty());
    assert_eq!(d.to_json().unwrap(), d.document.to_json().unwrap());
    let mut v: Value = serde_json::from_str(BASE).unwrap();
    v["details"] = json!({});
    assert!(StructuredDocument::from_json(&v.to_string()).is_err());
    v["schema_version"] = json!(2);
    assert!(Document::from_json(&v.to_string()).is_err());
    let duplicated = BASE.replacen('{', "{\"id\":\"again\",", 1);
    assert!(StructuredDocument::from_json(&duplicated).is_err());
    let precise = BASE.replace("\"min\": 100", "\"min\": 0.099999999999999999999");
    assert!(StructuredDocument::from_json(&precise).is_err());
    assert!(StructuredDocument::from_json("[]").is_err());

    let two = with_details(json!({"identification": {"product_code": "P-1"}}), |_| {});
    let text = two.to_json().unwrap();
    assert!(text.contains("\"schema_version\": 2"));
    assert_eq!(
        StructuredDocument::from_json(&text).unwrap().details,
        two.details
    );
}

#[test]
fn flash_point_is_checked_against_the_flammable_liquid_category() {
    let check = |category: &str, value: &str, unit: &str| {
        let details = json!({"hazard_summary": summary(&[("引火性液体", category)], &["H225"])});
        codes(&with_details(details, |v| flash(v, value, unit)))
    };
    let bad = "flash_point_classification".to_string();
    assert!(!check("区分2", "-4", "°C").contains(&bad));
    assert!(!check("区分3", "40", "°C").contains(&bad));
    assert!(!check("区分4", "70", "°C").contains(&bad));
    assert!(check("区分2", "120", "°C").contains(&bad));
    assert!(check("区分2", "70", "°C").contains(&bad));
    assert!(check("区分4", "40", "°C").contains(&bad));
    assert!(check("区分に該当しない", "40", "°C").contains(&bad));
    assert!(!check("区分に該当しない", "200", "°F").contains(&bad));
    let unknown = "flash_point_undetermined".to_string();
    assert!(check("区分3", "50-70", "°C").contains(&unknown));
    assert!(check("区分3", "約40", "°C").contains(&unknown));
    assert!(check("区分3", "40", "furlong").contains(&unknown));
}

#[test]
fn labels_and_statements_must_have_a_classification() {
    let labelled = |classes: &[(&str, &str)], codes_: &[&str]| {
        with_details(json!({"hazard_summary": summary(classes, codes_)}), |_| {})
    };
    let good = labelled(&[("Flammable liquids", "Category 2")], &["H225"]);
    assert!(!has(&good, "statement_without_classification"));
    assert!(!has(&good, "label_elements_missing"));
    assert!(has(
        &labelled(&[], &["H225"]),
        "statement_without_classification"
    ));
    assert!(has(
        &labelled(&[], &["H225"]),
        "label_without_classification"
    ));
    assert!(has(
        &labelled(&[("Flammable liquids", "Category 2")], &[]),
        "label_elements_missing"
    ));
    let bad = with_details(
        json!({"hazard_summary": {"pictograms": ["GHS10"], "hazard_statements": ["X1"],
               "precautionary_statements": ["P303+P361"], "signal_word": "maybe"}}),
        |_| {},
    );
    for code in ["pictogram_code", "statement_code", "signal_word"] {
        assert!(has(&bad, code), "{code}");
    }
    assert_eq!(bad.review().status, CheckStatus::Failed);
}

#[test]
fn transport_is_checked_against_physical_hazards() {
    let case = |category: Option<&str>, transport: Value| {
        let classes: Vec<_> = category.map(|c| ("引火性液体", c)).into_iter().collect();
        let details = json!({"hazard_summary": summary(&classes, &[]), "transport": transport});
        codes(&with_details(details, |_| {}))
    };
    let missing = "transport_class_missing".to_string();
    let unsupported = "transport_class_unsupported".to_string();
    let three = json!({"regulated": true, "un_number": "1234", "hazard_class": "3",
                       "packing_group": "II"});
    let ok = case(Some("区分2"), three.clone());
    assert!(!ok.contains(&missing) && !ok.contains(&unsupported));
    assert!(case(Some("区分2"), json!({"regulated": false})).contains(&missing));
    assert!(case(Some("区分に該当しない"), three.clone()).contains(&unsupported));
    let unknown = case(None, three);
    assert!(!unknown.contains(&missing) && !unknown.contains(&unsupported));
    let bad = case(
        None,
        json!({"regulated": false, "un_number": "12", "packing_group": "4"}),
    );
    for code in ["un_number", "packing_group", "transport_contradiction"] {
        assert!(bad.iter().any(|c| c == code), "{code}");
    }
}

#[test]
fn component_details_and_designations_must_match_section_three() {
    let d = with_details(
        json!({
            "composition": {"kind": "substance", "components": [
                {"id": "a", "inchikey": "bad"}, {"id": "absent"}]},
            "designations": [{"law": "jp_ishl", "component_id": "absent",
                              "designation": " ", "listed": true}]
        }),
        |v| {
            let mut second = v["composition"]["components"][0].clone();
            second["id"] = json!("b");
            v["composition"]["components"]
                .as_array_mut()
                .unwrap()
                .push(second);
        },
    );
    for code in [
        "substance_with_components",
        "invalid_inchikey",
        "component_id",
        "unknown_subject",
        "required",
        "regulatory_jurisdiction",
    ] {
        assert!(has(&d, code), "{code}: {:?}", codes(&d));
    }
}

#[test]
fn detail_changes_are_reported_by_meaning() {
    let details = |category: &str, class: &str, listed: bool, phone: &str| {
        json!({
            "identification": {"telephone": phone},
            "hazard_summary": summary(&[("引火性液体", category)], &["H225"]),
            "composition": {"kind": "mixture", "components": [{"id": "a", "ec_number": class}]},
            "transport": {"hazard_class": class},
            "designations": [{"law": "jp_prtr", "designation": "第一種", "listed": listed}]
        })
    };
    let old = with_details(details("区分2", "3", false, "1"), |_| {});
    assert!(compare_structured(&old, &old).changes.is_empty());
    let same = with_details(details("Category 2", "3", false, "1"), |_| {});
    let diff = compare_structured(&old, &same);
    assert!(!diff.requires_review);
    assert_eq!(diff.changes[0].impact, Impact::Equivalent);
    let new = with_details(details("区分1", "8", true, "2"), |_| {});
    let diff = compare_structured(&old, &new);
    let areas: Vec<_> = diff.changes.iter().map(|c| c.area).collect();
    for area in [
        ChangeArea::Product,
        ChangeArea::Ghs,
        ChangeArea::Composition,
        ChangeArea::Transport,
        ChangeArea::Regulatory,
    ] {
        assert!(areas.contains(&area), "{area:?}: {diff:?}");
    }
    let json = compare_json(&old.to_json().unwrap(), &new.to_json().unwrap()).unwrap();
    assert!(json.contains("declared_classification_changed"));
}

#[test]
fn section_nine_names_are_recognised_across_languages() {
    assert_eq!(property_key("引火点"), Some("flash_point"));
    assert_eq!(property_key("Flash point"), Some("flash_point"));
    assert_eq!(property_key("ｐＨ"), Some("ph"));
    assert_eq!(property_key("unknown"), None);
}
