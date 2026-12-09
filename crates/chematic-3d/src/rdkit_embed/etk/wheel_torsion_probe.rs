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
fn energy_grad_cases(doc: &Value) -> Vec<Value> {
    let mut cases = Vec::new();
    for case in doc["cases"].as_array().unwrap() {
        let pos: Vec<f64> = serde_json::from_value(case["coords"].clone()).unwrap();
        let terms = case["terms"].as_array().unwrap();
        cases.push(json!({"index": case["index"], "seed": case["seed"],
                "aggregate": evaluate(&pos, terms.iter().map(term).collect()),
                "per_term": terms.iter().map(|v| evaluate(&pos, vec![term(v)])).collect::<Vec<_>>() }));
    }
    cases
}
fn minimize_cases(doc: &Value, iteration_budgets: &[u32]) -> Vec<Value> {
    let mut cases = Vec::new();
    for case in doc["cases"].as_array().unwrap() {
        let initial: Vec<f64> = serde_json::from_value(case["coords"].clone()).unwrap();
        let terms = case["terms"].as_array().unwrap();
        for &iterations in iteration_budgets {
            let mut pos = initial.clone();
            let field = Etk3dField {
                contribs: vec![Contrib::Torsions(terms.iter().map(term).collect())],
            };
            let status = field.minimize(&mut pos, iterations, 1.0e-3);
            cases.push(json!({"index": case["index"], "seed": case["seed"],
                    "iterations": iterations, "status": status, "coords": pos}));
        }
    }
    cases
}
fn run_probe_files(
    input: &std::path::Path,
    output: &std::path::Path,
    probe: impl Fn(&Value) -> Vec<Value>,
) {
    let doc: Value = serde_json::from_slice(&std::fs::read(input).unwrap()).unwrap();
    std::fs::write(output, serde_json::to_vec(&probe(&doc)).unwrap()).unwrap();
}
/// Manual differential probe: runs only when both `ETK_TORSION_INPUT` and
/// `ETK_TORSION_OUTPUT` are set, otherwise does nothing.
fn run_probe(probe: impl Fn(&Value) -> Vec<Value>) {
    let (Some(input), Some(output)) = (
        std::env::var_os("ETK_TORSION_INPUT"),
        std::env::var_os("ETK_TORSION_OUTPUT"),
    ) else {
        return;
    };
    run_probe_files(input.as_ref(), output.as_ref(), probe);
}
#[test]
fn compare_wheel_torsion_energy_grad() {
    run_probe(energy_grad_cases);
}

#[test]
fn compare_wheel_torsion_minimize() {
    run_probe(|doc| minimize_cases(doc, &[1, 2, 4, 8, 9, 10, 11, 12, 13, 14, 15, 16, 32]));
}

#[test]
fn probe_cases_report_aggregate_and_per_term_torsions() {
    // A butane-like dihedral twisted away from the torsion minimum.
    let doc = json!({"cases": [{
        "index": 0,
        "seed": 42,
        "coords": [0.0, 1.0, 0.2, 0.0, 0.0, 0.0, 1.5, 0.0, 0.0, 1.5, 1.0, 0.8],
        "terms": [
            {"atomIndices": [0, 1, 2, 3], "V": [0.0, 1.0, 0.0, 0.5, 0.0, 0.0], "signs": [1, -1, 1, -1, 1, -1]},
            {"atomIndices": [3, 2, 1, 0], "V": [0.7, 0.0, 0.0, 0.0, 0.0, 0.0], "signs": [1, 1, 1, 1, 1, 1]}
        ]
    }]});
    let cases = energy_grad_cases(&doc);
    assert_eq!(cases.len(), 1);
    let aggregate = cases[0]["aggregate"]["energy"].as_f64().unwrap();
    let per_term: f64 = cases[0]["per_term"]
        .as_array()
        .unwrap()
        .iter()
        .map(|v| v["energy"].as_f64().unwrap())
        .sum();
    assert!((aggregate - per_term).abs() < 1e-12);
    assert_eq!(
        cases[0]["aggregate"]["gradient"].as_array().unwrap().len(),
        12
    );

    let dir = std::env::temp_dir().join(format!("wheel-torsion-probe-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let (input, output) = (dir.join("in.json"), dir.join("out.json"));
    std::fs::write(&input, serde_json::to_vec(&doc).unwrap()).unwrap();
    run_probe_files(&input, &output, energy_grad_cases);
    let written: Value = serde_json::from_slice(&std::fs::read(&output).unwrap()).unwrap();
    assert_eq!(written, Value::Array(cases));
    std::fs::remove_dir_all(&dir).unwrap();

    let minimized = minimize_cases(&doc, &[1, 32]);
    assert_eq!(minimized.len(), 2);
    for case in &minimized {
        assert_eq!(case["coords"].as_array().unwrap().len(), 12);
        assert!(case["status"].is_number());
    }
}
