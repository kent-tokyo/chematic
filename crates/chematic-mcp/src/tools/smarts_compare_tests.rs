use serde_json::{Value, json};

use super::*;
use crate::tools::tool_smarts_match;

/// The four molecules of the SMARTS rewrite reference example.
fn four() -> Value {
    json!([
        { "id": "ethanol", "smiles": "CCO" },
        { "id": "phenol", "smiles": "Oc1ccccc1" },
        { "id": "acetic_acid", "smiles": "CC(=O)O" },
        { "id": "acetone", "smiles": "CC(=O)C" }
    ])
}

fn compare(old: &str, new: &str, molecules: Value) -> Result<Value, ToolCallError> {
    tool_compare_smarts(&json!({ "old_smarts": old, "new_smarts": new, "molecules": molecules }))
}

fn ids(v: &Value) -> Vec<&str> {
    v["ids"]
        .as_array()
        .unwrap()
        .iter()
        .map(|i| i.as_str().unwrap())
        .collect()
}

/// Group totals equal the input count, and each classified id matches two
/// separate `smarts_match` calls.
fn assert_consistent(old: &str, new: &str, molecules: &Value) {
    let v = compare(old, new, molecules.clone()).unwrap();
    let rows = molecules.as_array().unwrap();
    let total: u64 = ["gained", "lost", "both", "neither", "undetermined"]
        .iter()
        .map(|k| v[*k]["count"].as_u64().unwrap())
        .sum();
    assert_eq!(total, rows.len() as u64);
    assert_eq!(v["molecule_count"], rows.len());
    let undetermined: Vec<&str> = v["undetermined"]["molecules"]
        .as_array()
        .unwrap()
        .iter()
        .map(|m| m["id"].as_str().unwrap())
        .collect();
    let (gained, lost) = (ids(&v["gained"]), ids(&v["lost"]));
    let (mut both, mut neither) = (0, 0);
    for row in rows {
        let id = row["id"].as_str().unwrap();
        if undetermined.contains(&id) {
            continue;
        }
        let hit = |smarts: &str| {
            tool_smarts_match(&json!({ "smarts": smarts, "smiles": row["smiles"] })).unwrap()["matches"]
                == true
        };
        match (hit(old), hit(new)) {
            (true, true) => both += 1,
            (false, false) => neither += 1,
            (false, true) => assert!(gained.contains(&id), "{id} should be gained"),
            (true, false) => assert!(lost.contains(&id), "{id} should be lost"),
        }
    }
    assert_eq!(v["both"]["count"], both);
    assert_eq!(v["neither"]["count"], neither);
}

#[test]
fn hydroxyl_rewrite_loses_phenol_and_acetic_acid() {
    let v = compare("[OX2H]", "[OX2H][CX4]", four()).unwrap();
    assert_eq!(v["lost"]["count"], 2);
    assert_eq!(ids(&v["lost"]), ["phenol", "acetic_acid"]);
    assert_eq!(v["gained"]["count"], 0);
    assert_eq!(v["gained"]["example"], Value::Null);
    assert_eq!(v["both"]["count"], 1);
    assert_eq!(v["neither"]["count"], 1);
    assert_eq!(v["undetermined"]["count"], 0);
    // Fewest heavy atoms: acetic acid (4) before phenol (7).
    assert_eq!(v["lost"]["example"]["id"], "acetic_acid");
    assert_eq!(v["lost"]["example"]["heavy_atoms"], 4);
    assert_consistent("[OX2H]", "[OX2H][CX4]", &four());
}

#[test]
fn reversed_rewrite_gains_the_same_two() {
    let v = compare("[OX2H][CX4]", "[OX2H]", four()).unwrap();
    assert_eq!(ids(&v["gained"]), ["phenol", "acetic_acid"]);
    assert_eq!(v["lost"]["count"], 0);
    assert_eq!(v["gained"]["example"]["id"], "acetic_acid");
    assert_consistent("[OX2H][CX4]", "[OX2H]", &four());
}

#[test]
fn example_ties_keep_input_order() {
    let molecules = json!([
        { "id": "b", "smiles": "CCN" },
        { "id": "a", "smiles": "NCC" },
        { "id": "c", "smiles": "N" }
    ]);
    let v = compare("O", "N", molecules.clone()).unwrap();
    assert_eq!(v["gained"]["example"]["id"], "c");
    let v = compare("O", "CN", molecules).unwrap();
    assert_eq!(v["gained"]["example"]["id"], "b");
}

#[test]
fn invalid_molecules_and_match_limits_are_undetermined_per_row() {
    let big = [vec!["C"; 101], vec!["N"; 101]].concat().join(".");
    let molecules = json!([
        { "id": "bad", "smiles": "C1CC" },
        { "id": "big", "smiles": big },
        { "id": "ok", "smiles": "CN" }
    ]);
    let v = compare("O", "C.N", molecules.clone()).unwrap();
    let rows = v["undetermined"]["molecules"].as_array().unwrap();
    assert_eq!(rows.len(), 2);
    assert_eq!(rows[0]["id"], "bad");
    assert_eq!(rows[0]["reason"], "invalid_molecule");
    assert_eq!(rows[1]["id"], "big");
    assert_eq!(rows[1]["reason"], "new_match_limit");
    assert_eq!(ids(&v["gained"]), ["ok"]);
    assert_consistent("O", "C.N", &molecules);

    let v = compare("C.N", "O", molecules.clone()).unwrap();
    assert_eq!(
        v["undetermined"]["molecules"][1]["reason"],
        "old_match_limit"
    );
    let v = compare("C.N", "C.N", molecules).unwrap();
    assert_eq!(
        v["undetermined"]["molecules"][1]["reason"],
        "both_match_limit"
    );
}

#[test]
fn request_level_refusals() {
    let err = compare("[C", "C", four()).unwrap_err();
    let e = err.to_structured_error();
    assert_eq!(e["code"], "INVALID_SMARTS");
    assert_eq!(e["details"]["argument"], "old_smarts");
    let e = compare("C", "[C", four())
        .unwrap_err()
        .to_structured_error();
    assert_eq!(e["details"]["argument"], "new_smarts");

    let dup = json!([{ "id": "x", "smiles": "C" }, { "id": "x", "smiles": "N" }]);
    let e = compare("C", "N", dup).unwrap_err().to_structured_error();
    assert_eq!(e["code"], "DUPLICATE_ID");
    assert_eq!(e["details"]["id"], "x");

    assert!(compare("C", "N", json!([])).unwrap_err().is_invalid_args());
    let many: Vec<Value> = (0..=MAX_COMPARE_MOLECULES)
        .map(|i| json!({ "id": i.to_string(), "smiles": "C" }))
        .collect();
    assert!(
        compare("C", "N", json!(many))
            .unwrap_err()
            .is_invalid_args()
    );
    assert!(
        compare("C", "N", json!([{ "id": 1, "smiles": "C" }]))
            .unwrap_err()
            .is_invalid_args()
    );
    assert!(
        tool_compare_smarts(&json!({ "old_smarts": "C", "new_smarts": "N" }))
            .unwrap_err()
            .is_invalid_args()
    );
    assert!(
        tool_compare_smarts(&json!({ "new_smarts": "N", "molecules": four() }))
            .unwrap_err()
            .is_invalid_args()
    );
}

#[test]
fn hundred_molecules_agree_with_smarts_match() {
    let pool = [
        "CCO",
        "Oc1ccccc1",
        "CC(=O)O",
        "CC(=O)C",
        "C1=CC=CC=C1",
        "c1ccncc1",
        "CCN",
        "C[C@H](N)O",
        "OCC(O)CO",
        "c1ccc2ccccc2c1",
    ];
    let molecules: Vec<Value> = (0..MAX_COMPARE_MOLECULES)
        .map(|i| json!({ "id": format!("m{i}"), "smiles": pool[i % pool.len()] }))
        .collect();
    let molecules = json!(molecules);
    for (old, new) in [
        ("[OX2H]", "[OX2H][CX4]"),
        ("c", "[c;R1]"),
        ("[#6]=[#6]", "c1ccccc1"),
        ("[$(CO)]", "[$(C[OH])]"),
    ] {
        assert_consistent(old, new, &molecules);
        assert_consistent(new, old, &molecules);
    }
}
