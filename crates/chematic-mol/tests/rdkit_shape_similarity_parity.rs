//! chematic's grid shape scores against RDKit 2026.09.3 `rdShapeHelpers`.

use chematic_3d::{
    RdkitShapeError, RdkitShapeGridOptions, rdkit_shape_protrude_distance,
    rdkit_shape_tanimoto_distance, rdkit_shape_tversky_index,
};
use serde_json::Value;

const FIXTURE: &str = include_str!("data/rdkit-shape-similarity-2026.09.3.json");

fn coords(block: &str) -> Vec<[f64; 3]> {
    let lines: Vec<&str> = block.lines().collect();
    let n: usize = lines[3][0..3].trim().parse().unwrap();
    (0..n)
        .map(|i| {
            let l = lines[4 + i];
            [
                l[0..10].trim().parse().unwrap(),
                l[10..20].trim().parse().unwrap(),
                l[20..30].trim().parse().unwrap(),
            ]
        })
        .collect()
}

#[test]
fn shape_scores_match_rdkit_2026_09_3() {
    let fixture: Value = serde_json::from_str(FIXTURE).unwrap();
    for pair in fixture["pairs"].as_array().unwrap() {
        let a = pair["a"].as_str().unwrap();
        let b = pair["b"].as_str().unwrap();
        let (ma, _) = chematic_mol::parse_mol(a).unwrap();
        let (mb, _) = chematic_mol::parse_mol(b).unwrap();
        let (ca, cb) = (coords(a), coords(b));
        let d = RdkitShapeGridOptions::default();
        let with_h = RdkitShapeGridOptions {
            ignore_hs: false,
            ..d
        };
        let custom = RdkitShapeGridOptions {
            grid_spacing: 0.4,
            bits_per_point: 4,
            max_layers: 2,
            vdw_scale: 1.0,
            step_size: 0.3,
            ignore_hs: true,
        };
        let expect = |k: &str| pair[k].as_f64().unwrap();
        assert_eq!(
            rdkit_shape_tanimoto_distance(&ma, &ca, &mb, &cb, &d).unwrap(),
            expect("tan")
        );
        assert_eq!(
            rdkit_shape_protrude_distance(&ma, &ca, &mb, &cb, &d, true).unwrap(),
            expect("pro")
        );
        assert_eq!(
            rdkit_shape_protrude_distance(&ma, &ca, &mb, &cb, &d, false).unwrap(),
            expect("pro_noreorder")
        );
        assert_eq!(
            rdkit_shape_tversky_index(&ma, &ca, &mb, &cb, 0.3, 0.7, &d).unwrap(),
            expect("tv")
        );
        assert_eq!(
            rdkit_shape_tanimoto_distance(&ma, &ca, &mb, &cb, &with_h).unwrap(),
            expect("tan_h")
        );
        assert_eq!(
            rdkit_shape_tanimoto_distance(&ma, &ca, &mb, &cb, &custom).unwrap(),
            expect("tan_g")
        );
        assert_eq!(
            rdkit_shape_tanimoto_distance(&ma, &ca, &ma, &ca, &d).unwrap(),
            0.0
        );
    }
}

#[test]
fn shape_inputs_are_checked() {
    let block = "\n  t\n\n  2  1  0  0  0  0  0  0  0  0999 V2000\n    0.0000    0.0000    0.0000 C   0  0\n    1.5000    0.0000    0.0000 O   0  0\n  1  2  1  0\nM  END\n";
    let (m, _) = chematic_mol::parse_mol(block).unwrap();
    let x = [[0.0, 0.0, 0.0], [1.5, 0.0, 0.0]];
    let d = RdkitShapeGridOptions::default();
    assert_eq!(
        rdkit_shape_tanimoto_distance(&m, &x[..1], &m, &x, &d),
        Err(RdkitShapeError::LengthMismatch { atoms: 2, rows: 1 })
    );
    assert_eq!(
        rdkit_shape_tanimoto_distance(&m, &x, &m, &[[0.0, 0.0, 0.0], [f64::NAN, 0.0, 0.0]], &d),
        Err(RdkitShapeError::NonFiniteCoordinate { atom_index: 1 })
    );
    for bad in [
        RdkitShapeGridOptions {
            grid_spacing: 0.0,
            ..d
        },
        RdkitShapeGridOptions {
            step_size: -1.0,
            ..d
        },
        RdkitShapeGridOptions {
            bits_per_point: 3,
            ..d
        },
        RdkitShapeGridOptions {
            vdw_scale: f64::NAN,
            ..d
        },
    ] {
        let e = rdkit_shape_tanimoto_distance(&m, &x, &m, &x, &bad).unwrap_err();
        assert!(matches!(e, RdkitShapeError::InvalidOptions(_)));
        assert!(e.to_string().contains("invalid"));
    }
    let far = [[0.0, 0.0, 0.0], [5000.0, 5000.0, 5000.0]];
    let e = rdkit_shape_tanimoto_distance(&m, &x, &m, &far, &d).unwrap_err();
    assert!(matches!(e, RdkitShapeError::GridTooLarge { .. }));
    assert!(e.to_string().contains("2^27"));
    let (h2, _) = chematic_mol::parse_mol(
        "\n  t\n\n  2  1  0  0  0  0  0  0  0  0999 V2000\n    0.0000    0.0000    0.0000 H   0  0\n    0.7400    0.0000    0.0000 H   0  0\n  1  2  1  0\nM  END\n",
    )
    .unwrap();
    let hx = [[0.0, 0.0, 0.0], [0.74, 0.0, 0.0]];
    assert_eq!(
        rdkit_shape_tanimoto_distance(&h2, &hx, &m, &x, &d),
        Err(RdkitShapeError::NoHeavyAtoms)
    );
    let empty = chematic_core::MoleculeBuilder::new().build();
    assert_eq!(
        rdkit_shape_tversky_index(&empty, &[], &m, &x, 1.0, 1.0, &d),
        Err(RdkitShapeError::ZeroAtoms)
    );
    // Hydrogens alone in the second shape still give a defined score.
    let t = rdkit_shape_tanimoto_distance(&m, &x, &h2, &hx, &d).unwrap();
    assert_eq!(t, 1.0);
    // Layer cap and one-bit grids run through the same encoder.
    let one_bit = RdkitShapeGridOptions {
        bits_per_point: 1,
        max_layers: 1,
        ..d
    };
    assert_eq!(
        rdkit_shape_tanimoto_distance(&m, &x, &m, &x, &one_bit).unwrap(),
        0.0
    );
    for e in [
        RdkitShapeError::ZeroAtoms,
        RdkitShapeError::NoHeavyAtoms,
        RdkitShapeError::LengthMismatch { atoms: 1, rows: 2 },
        RdkitShapeError::NonFiniteCoordinate { atom_index: 0 },
    ] {
        assert!(!e.to_string().is_empty());
    }
}
