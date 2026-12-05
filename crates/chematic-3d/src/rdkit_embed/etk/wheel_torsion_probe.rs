
use super::*;
use serde_json::{Value, json};
fn term(v: &Value) -> Torsion {
    Torsion {
        idx: serde_json::from_value(v["atomIndices"].clone()).unwrap(),
        fc: serde_json::from_value(v["V"].clone()).unwrap(),
        signs: serde_json::from_value(v["signs"].clone()).unwrap(),
    }
}
fn evaluate(pos: &[f64], terms: Vec<Torsion>) -> Value {
    let field = Etk3dField {
        contribs: vec![Contrib::Torsions(terms)],
    };
    let mut gradient = vec![0.0; pos.len()];
    field.grad(pos, &mut gradient);
    json!({"energy": field.energy(pos), "gradient": gradient})
}
#[test]
#[ignore = "manual differential probe; requires ETK_TORSION_INPUT and ETK_TORSION_OUTPUT"]
fn compare_wheel_torsion_energy_grad() {
    let input = std::env::var("ETK_TORSION_INPUT").unwrap();
    let output = std::env::var("ETK_TORSION_OUTPUT").unwrap();
    let doc: Value = serde_json::from_slice(&std::fs::read(input).unwrap()).unwrap();
    let mut cases = Vec::new();
    for case in doc["cases"].as_array().unwrap() {
        let pos: Vec<f64> = serde_json::from_value(case["coords"].clone()).unwrap();
        let terms = case["terms"].as_array().unwrap();
        cases.push(json!({"index": case["index"], "seed": case["seed"],
                "aggregate": evaluate(&pos, terms.iter().map(term).collect()),
                "per_term": terms.iter().map(|v| evaluate(&pos, vec![term(v)])).collect::<Vec<_>>() }));
    }
    std::fs::write(output, serde_json::to_vec(&cases).unwrap()).unwrap();
}

#[test]
#[ignore = "manual torsion-only minimization probe"]
fn compare_wheel_torsion_minimize() {
    let input = std::env::var("ETK_TORSION_INPUT").unwrap();
    let output = std::env::var("ETK_TORSION_OUTPUT").unwrap();
    let doc: Value = serde_json::from_slice(&std::fs::read(input).unwrap()).unwrap();
    let mut cases = Vec::new();
    for case in doc["cases"].as_array().unwrap() {
        let initial: Vec<f64> = serde_json::from_value(case["coords"].clone()).unwrap();
        let terms = case["terms"].as_array().unwrap();
        for iterations in [1, 2, 4, 8, 9, 10, 11, 12, 13, 14, 15, 16, 32] {
            let mut pos = initial.clone();
            let field = Etk3dField {
                contribs: vec![Contrib::Torsions(terms.iter().map(term).collect())],
            };
            let status = field.minimize(&mut pos, iterations, 1.0e-3);
            cases.push(json!({"index": case["index"], "seed": case["seed"],
                    "iterations": iterations, "status": status, "coords": pos}));
        }
    }
    std::fs::write(output, serde_json::to_vec(&cases).unwrap()).unwrap();
}
