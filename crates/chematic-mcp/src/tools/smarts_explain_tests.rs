use serde_json::{Value, json};

use super::*;
use crate::tools::tool_smarts_match;

/// The chematic-smarts explainer fixtures (319 molecule/SMARTS pairs).
const FIXTURES: &str = include_str!("../../../chematic-smarts/tests/data/explain_fixtures.tsv");

fn call(smiles: &str, smarts: &str) -> Result<Value, ToolCallError> {
    tool_explain_smarts(&json!({ "smiles": smiles, "smarts": smarts }))
}

fn smarts_match(smiles: &str, smarts: &str) -> Result<Value, ToolCallError> {
    tool_smarts_match(&json!({ "smiles": smiles, "smarts": smarts }))
}

/// Checks one pair against `smarts_match`; returns the number of
/// alternative SMARTS confirmed.
fn assert_consistent(smiles: &str, smarts: &str) -> usize {
    let explained = call(smiles, smarts);
    let matched = smarts_match(smiles, smarts);
    let (explained, matched) = match (explained, matched) {
        (Ok(e), Ok(m)) => (e, m),
        (Err(a), Err(b)) => {
            assert_eq!(
                a.to_structured_error(),
                b.to_structured_error(),
                "{smiles} {smarts}"
            );
            return 0;
        }
        (Ok(e), Err(_)) => {
            // smarts_match hit its limits: the explainer must say so.
            assert_eq!(e["status"], "limit_exceeded", "{smiles} {smarts}");
            assert_eq!(e["matches"], Value::Null);
            return 0;
        }
        (Err(e), Ok(_)) => panic!("{smiles} {smarts}: explain refused: {e:?}"),
    };
    assert_eq!(
        explained["matches"], matched["matches"],
        "{smiles} {smarts}"
    );
    let status = explained["status"].as_str().unwrap();
    assert_eq!(
        status == "matched",
        matched["matches"] == true,
        "{smiles} {smarts}"
    );
    if status == "matched" {
        assert_eq!(explained["match_atoms"], matched["atom_maps"][0]);
    }
    let mut confirmed = 0;
    for cause in explained["causes"].as_array().unwrap() {
        for key in ["alternative_smarts", "relaxed_smarts"] {
            if let Some(alt) = cause[key].as_str() {
                let again = smarts_match(smiles, alt).unwrap();
                assert_eq!(again["matches"], true, "{smiles} {smarts}: {key} {alt}");
                if key == "alternative_smarts" {
                    confirmed += 1;
                }
            }
        }
        assert!(!cause["conditions"].as_array().unwrap().is_empty());
    }
    confirmed
}

#[test]
fn fixture_decisions_agree_with_smarts_match() {
    let mut rows = 0;
    let mut alternatives = 0;
    for line in FIXTURES.lines() {
        if line.starts_with('#') || line.trim().is_empty() {
            continue;
        }
        let fields: Vec<&str> = line.split('\t').collect();
        rows += 1;
        alternatives += assert_consistent(fields[0], fields[1]);
    }
    assert!(rows > 300, "only {rows} fixture rows");
    assert!(
        alternatives > 50,
        "only {alternatives} alternatives confirmed"
    );
}

/// Fixed cases per feature: `(smiles, smarts, expected status)`.
const FEATURE_CASES: &[(&str, &str, &str)] = &[
    // aromatic notation
    ("c1ccccc1", "[C]", "explained"),
    ("c1ccccc1", "c", "matched"),
    ("C1CCCCC1", "c1ccccc1", "explained"),
    // Kekulé notation is matched as written: no aromaticity re-perception
    ("C1=CC=CC=C1", "C=C", "matched"),
    ("C1=CC=CC=C1", "c1ccccc1", "explained"),
    ("C1=CC=CC=C1", "[C;R]=[C;R]", "matched"),
    ("CC=CC", "c", "explained"),
    // ring
    ("CCCCCC", "[R]", "explained"),
    ("C1CCCCC1", "[r5]", "explained"),
    ("C1CCCC1", "[r5]", "matched"),
    ("C1CCCCC1C", "[CH3;R]", "explained"),
    // isotope
    ("[13CH4]", "[13C]", "matched"),
    ("C", "[13C]", "explained"),
    ("CC[2H]", "[2H]", "matched"),
    // stereo (smarts_match does not use chirality, so stereo terms never block)
    ("C[C@H](N)O", "[C@@H](C)(N)O", "matched"),
    ("C/C=C/C", "C/C=C\\C", "matched"),
    // recursive SMARTS
    ("CCO", "[$(CO)]", "matched"),
    ("CCN", "[$(CO)]", "explained"),
    ("c1ccccc1O", "[$(c[OH])]", "matched"),
    ("c1ccccc1OC", "[$(c[OH])]", "explained"),
    // charge, hydrogens
    ("CC(=O)O", "[O-]", "explained"),
    ("CC(=O)[O-]", "[O-]", "matched"),
    ("CCO", "[CH3][OH]", "explained"),
    // query larger than the molecule
    ("CC", "CCCC", "unexplained"),
];

#[test]
fn feature_cases_have_fixed_outcomes_and_agree_with_smarts_match() {
    for &(smiles, smarts, status) in FEATURE_CASES {
        let v = call(smiles, smarts).unwrap();
        assert_eq!(v["status"], status, "{smiles} {smarts}: {}", v["summary"]);
        assert_consistent(smiles, smarts);
    }
}

#[test]
fn explained_report_names_condition_atoms_and_alternative() {
    let v = call("c1ccccc1", "[C]").unwrap();
    assert_eq!(v["status"], "explained");
    assert_eq!(v["matches"], false);
    assert_eq!(v["cause_search"], "smallest_only");
    assert_eq!(v["search_limit"], Value::Null);
    let cause = &v["causes"][0];
    assert_eq!(cause["conditions"][0]["kind"], "aromaticity");
    assert_eq!(cause["conditions"][0]["site"], "atom");
    assert_eq!(cause["conditions"][0]["query_atom"], 0);
    assert_eq!(cause["observations"][0]["value"], "aromatic");
    assert_eq!(cause["alternative_smarts"], "[c]");
    assert!(
        v["summary"]
            .as_str()
            .unwrap()
            .starts_with("No match for [C].")
    );
    let diag = &v["atom_diagnostics"][0];
    assert_eq!(diag["query_atom"], 0);
    assert!(!diag["terms"].as_array().unwrap().is_empty());
}

#[test]
fn bond_condition_reports_bond_site() {
    let v = call("CC=CC", "C-C-C").unwrap();
    let conditions: Vec<&Value> = v["causes"]
        .as_array()
        .unwrap()
        .iter()
        .flat_map(|c| c["conditions"].as_array().unwrap())
        .collect();
    let bond = conditions
        .iter()
        .find(|c| c["site"] == "bond")
        .unwrap_or_else(|| panic!("no bond condition: {v}"));
    assert!(bond["query_bond"].is_u64());
    assert_eq!(bond["query_atoms"].as_array().unwrap().len(), 2);
    assert_eq!(bond["query_atom"], Value::Null);
}

#[test]
fn recursive_cause_carries_nested_summary() {
    let v = call("c1ccccc1OC", "[$(c[OH])]").unwrap();
    let nested = v["causes"]
        .as_array()
        .unwrap()
        .iter()
        .find_map(|c| c["nested_summary"].as_str());
    assert!(nested.is_some(), "{v}");
}

#[test]
fn unexplained_search_is_complete() {
    let v = call("CC", "CCCC").unwrap();
    assert_eq!(v["status"], "unexplained");
    assert_eq!(v["cause_search"], "complete");
    assert_eq!(v["matches"], false);
}

#[test]
fn invalid_inputs_are_refused_like_smarts_match() {
    let err = call("CCO", "[C").unwrap_err();
    assert_eq!(err.to_structured_error()["code"], "INVALID_SMARTS");
    let err = call("C1CC", "C").unwrap_err();
    assert_eq!(
        err.to_structured_error()["code"],
        smarts_match("C1CC", "C").unwrap_err().to_structured_error()["code"]
    );
    assert!(
        tool_explain_smarts(&json!({ "smiles": "C" }))
            .unwrap_err()
            .is_invalid_args()
    );
    let huge = "C".repeat(100_001);
    assert!(call("C", &huge).unwrap_err().is_invalid_args());
}

#[test]
fn match_limit_is_reported_without_a_verdict() {
    let smiles = [vec!["C"; 101], vec!["N"; 101]].concat().join(".");
    assert!(smarts_match(&smiles, "C.N").is_err());
    let v = call(&smiles, "C.N").unwrap();
    assert_eq!(v["status"], "limit_exceeded");
    assert_eq!(v["matches"], Value::Null);
    assert_eq!(v["search_limit"], "match_budget");
    assert_eq!(v["cause_search"], "not_run");
}

#[test]
fn explainer_limits_are_reported() {
    let args = json!({ "smiles": "c1ccccc1", "smarts": "[C]" });
    let attempts = ExplainConfig {
        max_attempts: 1,
        ..ExplainConfig::default()
    };
    let v = explain_with_config(&args, &attempts).unwrap();
    assert_eq!(v["status"], "limit_exceeded");
    assert_eq!(v["search_limit"], "attempts");
    assert_eq!(v["cause_search"], "stopped_at_limit");
    assert_eq!(v["matches"], false);

    let budget = ExplainConfig {
        attempt_visit_budget: 1,
        ..ExplainConfig::default()
    };
    let v = explain_with_config(
        &json!({ "smiles": "CCCCCCCC", "smarts": "CCCCCCN" }),
        &budget,
    )
    .unwrap();
    assert_eq!(v["search_limit"], "visit_budget", "{v}");
    assert_eq!(v["matches"], false);

    let capped = ExplainConfig {
        max_causes: 1,
        ..ExplainConfig::default()
    };
    let v =
        explain_with_config(&json!({ "smiles": "CCO", "smarts": "[CH3][OH]" }), &capped).unwrap();
    assert_eq!(v["status"], "explained");
    assert_eq!(v["causes"].as_array().unwrap().len(), 1);
    assert_eq!(v["cause_search"], "capped");
}

#[test]
fn matched_report_lists_first_embedding() {
    let v = call("CCO", "CO").unwrap();
    assert_eq!(v["status"], "matched");
    assert_eq!(v["matches"], true);
    assert_eq!(v["match_atoms"], json!([1, 2]));
    assert_eq!(v["cause_search"], "not_run");
    assert!(v["summary"].as_str().unwrap().contains("1 embedding)"));
}
