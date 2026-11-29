//! CJSON -> MOL2 conversion writes triple and aromatic CJSON bond orders as
//! MOL2 `3` and `ar` bond types.
use chematic_mol::{ConversionPolicy as Policy, convert_with_report};
use serde_json::json;

fn mol2_bond_types(output: &str) -> Vec<String> {
    output
        .split("@<TRIPOS>BOND\n")
        .nth(1)
        .unwrap()
        .lines()
        .take_while(|line| !line.starts_with("@<TRIPOS>"))
        .filter_map(|line| line.split_whitespace().nth(3).map(str::to_owned))
        .collect()
}

#[test]
fn acetonitrile_triple_bond_is_written_as_mol2_order_3() {
    let text = json!({
        "chemicalJson": 1,
        "atoms": {
            "elements": {"number": [6, 6, 7]},
            "coords": {"3d": [0.0, 0.0, 0.0, 1.46, 0.0, 0.0, 2.62, 0.0, 0.0]}
        },
        "bonds": {"connections": {"index": [0, 1, 1, 2]}, "order": [1, 3]}
    })
    .to_string();
    let report = convert_with_report(&text, "cjson", "mol2", Policy::AllowLoss).unwrap();
    let output = report.output.expect("acetonitrile converts");
    assert_eq!(mol2_bond_types(&output), ["1", "3"]);
}

#[test]
fn aromatic_cjson_bond_order_is_written_as_mol2_ar() {
    let mut coords = Vec::new();
    for i in 0..6 {
        let angle = std::f64::consts::PI / 3.0 * i as f64;
        coords.extend([1.39 * angle.cos(), 1.39 * angle.sin(), 0.0]);
    }
    let text = json!({
        "chemicalJson": 1,
        "atoms": {"elements": {"number": [6, 6, 6, 6, 6, 6]}, "coords": {"3d": coords}},
        "bonds": {
            "connections": {"index": [0, 1, 1, 2, 2, 3, 3, 4, 4, 5, 5, 0]},
            "order": [1.5, 1.5, 1.5, 1.5, 1.5, 1.5]
        }
    })
    .to_string();
    let report = convert_with_report(&text, "cjson", "mol2", Policy::AllowLoss).unwrap();
    let output = report.output.expect("benzene converts");
    assert_eq!(mol2_bond_types(&output), ["ar"; 6]);
}
