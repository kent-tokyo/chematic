//! chematic's Gaussian shape alignment against RDKit 2026.09.3
//! `rdShapeAlign.AlignMol` / `ScoreMol`.

use chematic_3d::{RdkitShapeAlignOptions, rdkit_shape_align, rdkit_shape_score};
use chematic_core::Molecule;
use serde_json::Value;

const FIXTURE: &str = include_str!("data/rdkit-shape-align-2026.09.3.json");

fn rows(v: &Value) -> Vec<[f64; 3]> {
    v.as_array()
        .unwrap()
        .iter()
        .map(|p| {
            let p = p.as_array().unwrap();
            [
                p[0].as_f64().unwrap(),
                p[1].as_f64().unwrap(),
                p[2].as_f64().unwrap(),
            ]
        })
        .collect()
}

fn coords_of(block: &str) -> Vec<[f64; 3]> {
    let lines: Vec<&str> = block.lines().collect();
    let n: usize = lines[3][..3].trim().parse().unwrap();
    lines[4..4 + n]
        .iter()
        .map(|l| {
            let f: Vec<f64> = l
                .split_whitespace()
                .take(3)
                .map(|x| x.parse().unwrap())
                .collect();
            [f[0], f[1], f[2]]
        })
        .collect()
}

#[test]
fn shape_align_matches_rdkit_2026_09_3() {
    let fixture: Value = serde_json::from_str(FIXTURE).unwrap();
    let mols: Vec<(String, Molecule, Vec<[f64; 3]>)> = fixture["molecules"]
        .as_array()
        .unwrap()
        .iter()
        .map(|m| {
            let block = m["molblock"].as_str().unwrap();
            (
                m["smiles"].as_str().unwrap().to_string(),
                chematic_mol::parse_mol(block).unwrap().0,
                coords_of(block),
            )
        })
        .collect();
    for case in fixture["cases"].as_array().unwrap() {
        let (s1, m1, x1) = &mols[case["ref"].as_u64().unwrap() as usize];
        let (s2, m2, x2) = &mols[case["probe"].as_u64().unwrap() as usize];
        let opts = RdkitShapeAlignOptions {
            use_colors: case["use_colors"].as_bool().unwrap(),
            opt_param: case["opt_param"].as_f64().unwrap(),
            ..Default::default()
        };
        let label = format!("{s1} <- {s2} {opts:?}");
        let got = rdkit_shape_align(m1, x1, m2, x2, &opts).unwrap();
        assert_eq!(
            got.shape_tanimoto,
            case["shape"].as_f64().unwrap(),
            "{label}"
        );
        assert_eq!(
            got.color_tanimoto,
            case["color"].as_f64().unwrap(),
            "{label}"
        );
        assert_eq!(got.coords, rows(&case["coords"]), "{label}");
        let score = rdkit_shape_score(m1, x1, m2, x2, opts.use_colors).unwrap();
        let exp = case["score"].as_array().unwrap();
        assert_eq!(
            [score.0, score.1],
            [exp[0].as_f64().unwrap(), exp[1].as_f64().unwrap()],
            "{label}"
        );
    }
}
