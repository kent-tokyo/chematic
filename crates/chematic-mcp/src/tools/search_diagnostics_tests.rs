use serde_json::{Value, json};

use super::*;

fn list(smiles: &[&str]) -> Value {
    json!({ "smiles_list": smiles })
}

fn shared(v: &Value) -> Value {
    json!({ "mcs": v["mcs"], "atom_count": v["atom_count"], "bond_count": v["bond_count"] })
}

#[test]
fn checked_matches_find_mcs_when_exhaustive() {
    for case in [
        &["c1ccccc1", "c1ccccc1O"][..],
        &["CCO", "CCN"],
        &["c1ccncc1", "c1ccccc1", "Cc1ccccc1"],
        &["CC(=O)Oc1ccccc1C(=O)O", "OC(=O)c1ccccc1O"],
        &["C", "N"],
    ] {
        let plain = tool_find_mcs(&list(case)).unwrap();
        let checked = tool_find_mcs_checked(&list(case)).unwrap();
        assert_eq!(checked["search_status"], "exhaustive", "{case:?}");
        assert_eq!(shared(&checked), plain, "{case:?}");
        assert_eq!(checked.as_object().unwrap().len(), 4);
    }
}

#[test]
fn exhaustive_null_means_no_common_structure() {
    let v = tool_find_mcs_checked(&list(&["C", "N"])).unwrap();
    assert_eq!(v["mcs"], Value::Null);
    assert_eq!(v["atom_count"], 0);
    assert_eq!(v["search_status"], "exhaustive");
}

#[test]
fn timeout_before_any_candidate_reports_timed_out_null() {
    let config = McsConfig {
        timeout_ms: Some(0),
        ..mcs_config()
    };
    let v = find_mcs_checked_with_config(&list(&["c1ccccc1", "c1ccccc1O"]), &config).unwrap();
    assert_eq!(v["search_status"], "timed_out");
    assert_eq!(v["mcs"], Value::Null);
    assert_eq!(v["atom_count"], 0);
    assert_eq!(v["bond_count"], 0);
}

#[test]
fn node_budget_reports_resource_limited() {
    let config = McsConfig {
        max_search_nodes: Some(0),
        ..mcs_config()
    };
    let v = find_mcs_checked_with_config(&list(&["c1ccccc1", "c1ccccc1O"]), &config).unwrap();
    assert_eq!(v["search_status"], "resource_limited");
}

#[test]
fn small_node_budget_returns_unproven_candidate() {
    // A few nodes find a common fragment but cannot prove it maximal.
    let pair = list(&["CCCCCCCCCCc1ccccc1", "CCCCCCCCc1ccccc1CC"]);
    let full = tool_find_mcs_checked(&pair).unwrap();
    assert_eq!(full["search_status"], "exhaustive");
    let mut found = false;
    for nodes in 1..=64 {
        let config = McsConfig {
            max_search_nodes: Some(nodes),
            ..mcs_config()
        };
        let v = find_mcs_checked_with_config(&pair, &config).unwrap();
        if v["search_status"] == "resource_limited" && !v["mcs"].is_null() {
            assert!(v["atom_count"].as_u64() <= full["atom_count"].as_u64());
            found = true;
            break;
        }
    }
    assert!(found, "no budget produced a partial candidate");
}

#[test]
fn input_checks_are_shared_and_name_the_tool() {
    let err = tool_find_mcs_checked(&list(&["CCO"])).unwrap_err();
    assert!(err.is_invalid_args());
    assert!(err.legacy_message().contains("find_mcs_checked"));
    let many: Vec<&str> = vec!["C"; 21];
    assert!(
        tool_find_mcs_checked(&list(&many))
            .unwrap_err()
            .is_invalid_args()
    );
    assert!(
        tool_find_mcs_checked(&json!({}))
            .unwrap_err()
            .is_invalid_args()
    );
    assert!(
        tool_find_mcs_checked(&json!({ "smiles_list": ["C", 1] }))
            .unwrap_err()
            .is_invalid_args()
    );
    let big = "C".repeat(201);
    let err = tool_find_mcs_checked(&list(&[&big, "CC"])).unwrap_err();
    assert_eq!(err.to_structured_error()["code"], "MOLECULE_TOO_LARGE");
    let err = tool_find_mcs_checked(&list(&["C1CC", "CC"])).unwrap_err();
    assert!(!err.is_invalid_args());
}
