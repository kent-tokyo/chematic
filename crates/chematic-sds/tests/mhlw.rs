//! Synthetic data only; the values describe no real product.
use chematic_sds::*;
use serde_json::{Value, json};

const BASE: &str = include_str!("fixtures/synthetic-sds.json");

fn sample() -> Value {
    let substance = |name: &str, cas: &str| {
        json!({"SubstanceNames": {"GenericName": name},
               "SubstanceIdentity": {"CASno": {"FullText": [cas]},
                                     "OtherNo": [{"IdentityName": "EC番号", "FullText": "200-000-0"}]}})
    };
    let range = |range: Value| json!({"NumericRangeWithUnitAndQualifier": range});
    json!({
        "Datasheet": {"IssueDate": "2025-04-01", "VersionNo": ["2"], "SDS-SchemaVersionNo": "1.0"},
        "Identification": {
            "TradeProductIdentity": {"TradeNameJP": "試験用混合物", "ProductNoUser": ["T-1"]},
            "SupplierInformation": {"CompanyName": "架空株式会社", "Address": "架空市1-1",
                "Phone": "00-0000-0000", "EmergencyContact": [{"Phone": "00-0000-0001"}]},
            "UseAndUseAdvisedAgainst": {"Use": ["試験"]}
        },
        "HazardIdentification": {
            "Classification": {
                "PhysicochemicalEffect": {"FlammableLiquids": "区分2"},
                "HealthEffect": {"SpecificTargetOrganSE": [{"Category": "区分3", "TargetOrgan": ["麻酔作用"]}]}
            },
            "HazardLabelling": {"HazardPictogram": ["炎", "感嘆符"], "SignalWord": "危険",
                "HazardStatement": [{"HazardStatementCode": "H225", "FullText": "架空の文"}],
                "PrecautionaryStatements": {"Prevention": [{"PrecautionaryStatementCode": "P210"}]}}
        },
        "Composition": {"CompositionType": "混合物", "CompositionAndConcentration": [
            {"SubstanceIdentifiers": substance("架空A", "64-17-5"),
             "Concentration": range(json!({"LowerValue": {"ValueSymbol": "ge", "Value": 10},
                 "UpperValue": {"ValueSymbol": "lt", "Value": 20}, "Unit": "Weight-%"}))},
            {"SubstanceIdentifiers": substance("架空B", "営業秘密"),
             "Concentration": range(json!({"ExactValue": {"ValueSymbol": "ca", "Value": 5}, "Unit": "%"}))}
        ]},
        "PhysicalChemicalProperties": {"FlashPoint": [
            {"NumericRangeWithUnitAndQualifier": {"ExactValue": {"ValueSymbol": "eq", "Value": 13}, "Unit": "°C"},
             "Method": "密閉式"}]},
        "TransportInformation": {"InternationalRegulations": [{"RegulationName": [
            {"UnNo": "UN1993", "DangerReleasingSubstance": "3", "PackingGroup": "II"}]}]},
        "RegulatoryInformation": {"PRTRLaw": {"Composition": [
            {"SubstanceIdentifiers": substance("架空A", "64-17-5"),
             "Classification": "第一種指定化学物質", "JPSNo": "1", "isApplicable": true}]}},
        "OtherInformation": {"Desclaimer": "架空の免責"},
        "VendorExtension": {"Note": "独自項目"}
    })
}

fn source() -> chematic_regulatory::Source {
    let base: Value = serde_json::from_str(BASE).unwrap();
    serde_json::from_value(base["sources"]["qa"].clone()).unwrap()
}

fn read(v: &Value) -> MhlwImport {
    from_mhlw(&v.to_string(), Some(source())).unwrap()
}

fn has_path(items: &[MhlwItem], path: &str) -> bool {
    items.iter().any(|i| i.path == path)
}

#[test]
fn import_maps_the_structured_items_and_lists_the_rest() {
    let read = read(&sample());
    let d = &read.document.document;
    assert_eq!((d.id.as_str(), d.revision.as_str()), ("T-1", "2"));
    assert_eq!(d.product.name, "試験用混合物");
    assert_eq!(d.supplier.emergency_contact, "00-0000-0001");
    let [a, b] = &d.composition.components[..] else {
        panic!("two components")
    };
    assert_eq!(
        (a.cas.as_deref(), a.concentration.min, a.concentration.max),
        (Some("64-17-5"), 10.0, 20.0)
    );
    // "About 5" bounds nothing.
    assert_eq!(
        (b.cas.as_deref(), b.concentration.min, b.concentration.max),
        (None, 0.0, 100.0)
    );
    assert_eq!(b.identity_note, "営業秘密");
    assert!(!d.composition.complete);
    // No kind is claimed for a value whose source states none.
    assert!(d.properties.is_empty());
    assert_eq!(read.document.details.unclassified_values[0].value, "13");

    let details = &read.document.details;
    let hazard = details.hazard_summary.as_ref().unwrap();
    assert_eq!(hazard.pictograms, ["GHS02", "GHS07"]);
    assert_eq!(hazard.classifications.len(), 2);
    assert_eq!(
        details.transport.as_ref().unwrap().un_number.as_deref(),
        Some("1993")
    );
    assert_eq!(details.designations[0].component_id.as_deref(), Some("c1"));
    assert_eq!(
        details.composition.as_ref().unwrap().components[0]
            .ec_number
            .as_deref(),
        Some("200-000-0")
    );

    for path in [
        "HazardIdentification.HazardLabelling.HazardStatement.0.FullText",
        "Composition.CompositionAndConcentration.1.Concentration.NumericRangeWithUnitAndQualifier.ExactValue.Value",
        "OtherInformation.Desclaimer",
        "VendorExtension.Note",
    ] {
        assert!(has_path(&read.text_only, path), "{path}");
    }
    assert!(!has_path(
        &read.text_only,
        "Identification.TradeProductIdentity.TradeNameJP"
    ));
    assert!(has_path(
        &read.assumed,
        "Composition.CompositionAndConcentration.1.Concentration"
    ));
    // The imported document is a valid chematic document.
    let text = read.document.to_json().unwrap();
    assert!(StructuredDocument::from_json(&text).is_ok());
    let codes: Vec<String> = read
        .document
        .validate()
        .issues
        .into_iter()
        .map(|i| i.code)
        .collect();
    assert!(
        !codes
            .iter()
            .any(|c| c == "missing_source" || c == "statement_code"),
        "{codes:?}"
    );
}

#[test]
fn an_imported_document_is_written_back_unchanged() {
    let read = read(&sample());
    let written = to_mhlw(&read.document).unwrap();
    assert_eq!(
        serde_json::from_str::<Value>(&written.json).unwrap(),
        sample()
    );
    assert_eq!(written.not_written, []);
}

#[test]
fn an_edit_that_the_source_text_cannot_carry_is_reported() {
    let mut document = read(&sample()).document;
    document.document.composition.components[0]
        .concentration
        .max = 30.0;
    let written = to_mhlw(&document).unwrap();
    assert!(
        written
            .not_written
            .iter()
            .any(|i| i.path.starts_with("composition.components"))
    );
}

#[test]
fn a_changed_source_item_shows_in_the_comparison() {
    let mut newer = sample();
    newer["OtherInformation"]["Desclaimer"] = json!("改訂した免責");
    let diff = compare_structured(&read(&sample()).document, &read(&newer).document);
    assert!(diff.requires_review);
}

#[test]
fn a_native_document_is_written_and_what_is_lost_is_listed() {
    let native = StructuredDocument::from_json(BASE).unwrap();
    let written = to_mhlw(&native).unwrap();
    let out: Value = serde_json::from_str(&written.json).unwrap();
    assert_eq!(out["Datasheet"]["IssueDate"], "2026-12-27");
    assert_eq!(
        out["Identification"]["TradeProductIdentity"]["TradeNameEN"],
        "Synthetic QA material"
    );
    assert!(out["FirstAidMeasures"]["AdditionalInfo"][0]["FullText"][0].is_string());
    assert!(!written.json.contains("null") && !written.json.contains("\"\""));
    let paths = |p: &str| written.not_written.iter().any(|i| i.path.starts_with(p));
    // Completeness, jurisdiction and sources have no place in the format.
    assert!(paths("composition.complete") && paths("jurisdiction") && paths("sources"));
    assert!(
        !paths("product.name")
            && !paths("supplier.name")
            && !paths("composition.components.0.concentration")
    );
    assert!(paths("composition.components.0.identity_note"));
    let back = from_mhlw(&written.json, None).unwrap();
    assert_eq!(
        back.document.document.composition.components[0]
            .concentration
            .min,
        100.0
    );
}

#[test]
fn unreadable_input_is_refused_rather_than_filled_in() {
    assert!(from_mhlw("[]", None).is_err());
    assert!(from_mhlw("{}", None).is_err());
    let repeated = r#"{"Datasheet":{"IssueDate":"2025-04-01","IssueDate":"2025-05-01"}}"#;
    assert!(from_mhlw(repeated, None).is_err());
    let bare = from_mhlw(r#"{"Datasheet":{"IssueDate":"2025-04-01"}}"#, None).unwrap();
    assert!(bare.document.document.product.name.is_empty());
    assert!(!bare.document.validate().consistent);
}

#[test]
fn json_entry_points_report_both_directions() {
    let read: Value =
        serde_json::from_str(&from_mhlw_json(&sample().to_string(), None).unwrap()).unwrap();
    assert!(read["text_only"].is_array() && read["assumed"].is_array());
    let written: Value =
        serde_json::from_str(&to_mhlw_json(&read["document"].to_string()).unwrap()).unwrap();
    assert_eq!(written["mhlw"], sample());
}

#[test]
fn an_unstated_value_kind_is_reviewed_checked_and_compared() {
    let mut newer = sample();
    newer["PhysicalChemicalProperties"]["FlashPoint"][0]["NumericRangeWithUnitAndQualifier"]["ExactValue"]
        ["Value"] = json!(120);
    let (old, new) = (read(&sample()).document, read(&newer).document);
    let codes: Vec<String> = new.validate().issues.into_iter().map(|i| i.code).collect();
    assert!(codes.iter().any(|c| c == "property_kind_unstated"));
    assert!(
        codes.iter().any(|c| c == "flash_point_classification"),
        "{codes:?}"
    );
    assert_eq!(new.review().checks.properties, CheckStatus::NeedsReview);
    let changes = compare_structured(&old, &new).changes;
    assert!(changes.iter().any(|c| c.code == "property_value_changed"));
}

#[test]
fn writing_a_measured_value_reports_only_its_kind_as_lost() {
    let mut native = StructuredDocument::from_json(BASE).unwrap();
    native.document.properties[0].name = "引火点".into();
    native.document.properties[0].unit = Some("°C".into());
    let written = to_mhlw(&native).unwrap();
    let lost: Vec<&str> = written
        .not_written
        .iter()
        .map(|i| i.path.as_str())
        .filter(|p| p.starts_with("properties") || p.starts_with("details.unclassified"))
        .collect();
    assert_eq!(lost, ["properties.0.kind"], "{:?}", written.not_written);
}
