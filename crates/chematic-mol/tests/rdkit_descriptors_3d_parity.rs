//! chematic's RDKit-compatible 3D descriptor vectors against RDKit 2026.09.3
//! `rdMolDescriptors` values recorded on the same MOL blocks.

use chematic_3d::{
    Rdkit3dDescriptorError, rdkit_autocorr3d, rdkit_autocorr3d_custom, rdkit_coulomb_matrix,
    rdkit_getaway, rdkit_getaway_custom, rdkit_morse, rdkit_morse_custom, rdkit_rdf,
    rdkit_rdf_custom, rdkit_whim, rdkit_whim_custom,
};
use serde_json::Value;

const FIXTURE: &str = include_str!("data/rdkit-3d-descriptors-2026.09.3.json");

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

fn floats(v: &Value) -> Vec<f64> {
    v.as_array()
        .unwrap()
        .iter()
        .map(|x| x.as_f64().unwrap_or(f64::NAN))
        .collect()
}

fn assert_same(case: &str, family: &str, got: &[f64], expected: &[f64]) {
    assert_eq!(got.len(), expected.len(), "{case} {family}: length");
    for (k, (g, e)) in got.iter().zip(expected).enumerate() {
        assert!(
            g == e || (g.is_nan() && e.is_nan()),
            "{case} {family}[{k}]: chematic {g}, RDKit {e}"
        );
    }
}

#[test]
fn rdkit_3d_descriptor_vectors_match_rdkit_2026_09_3() {
    let fixture: Value = serde_json::from_str(FIXTURE).unwrap();
    let cases = fixture["cases"].as_array().unwrap();
    assert_eq!(cases.len(), 4);
    for case in cases {
        let name = case["name"].as_str().unwrap();
        let block = case["molblock"].as_str().unwrap();
        let (mol, _) = chematic_mol::parse_mol(block).unwrap();
        let xyz = coords(block);
        assert_same(
            name,
            "autocorr3d",
            &rdkit_autocorr3d(&mol, &xyz).unwrap(),
            &floats(&case["autocorr3d"]),
        );
        assert_same(
            name,
            "rdf",
            &rdkit_rdf(&mol, &xyz).unwrap(),
            &floats(&case["rdf"]),
        );
        assert_same(
            name,
            "morse",
            &rdkit_morse(&mol, &xyz).unwrap(),
            &floats(&case["morse"]),
        );
        assert_same(
            name,
            "whim",
            &rdkit_whim(&mol, &xyz, 0.001).unwrap(),
            &floats(&case["whim"]),
        );
        assert_same(
            name,
            "getaway",
            &rdkit_getaway(&mol, &xyz, 2).unwrap(),
            &floats(&case["getaway"]),
        );
        let cm = rdkit_coulomb_matrix(&mol, &xyz).unwrap();
        let expected: Vec<Vec<f64>> = case["coulomb"]
            .as_array()
            .unwrap()
            .iter()
            .map(floats)
            .collect();
        assert_eq!(cm.len(), expected.len());
        for (row, erow) in cm.iter().zip(&expected) {
            for (g, e) in row.iter().zip(erow) {
                assert!(
                    (g - e).abs() <= 1e-9 * e.abs().max(1.0),
                    "{name} coulomb {g} vs {e}"
                );
            }
        }
        if let Some(w) = case.get("weights") {
            let w = floats(w);
            assert_same(
                name,
                "autocorr3d custom",
                &rdkit_autocorr3d_custom(&mol, &xyz, &w).unwrap(),
                &floats(&case["autocorr3d_custom"]),
            );
            assert_same(
                name,
                "rdf custom",
                &rdkit_rdf_custom(&mol, &xyz, &w).unwrap(),
                &floats(&case["rdf_custom"]),
            );
            assert_same(
                name,
                "morse custom",
                &rdkit_morse_custom(&mol, &xyz, &w).unwrap(),
                &floats(&case["morse_custom"]),
            );
            assert_same(
                name,
                "whim custom",
                &rdkit_whim_custom(&mol, &xyz, 0.001, &w).unwrap(),
                &floats(&case["whim_custom"]),
            );
            assert_same(
                name,
                "getaway custom",
                &rdkit_getaway_custom(&mol, &xyz, 2, &w).unwrap(),
                &floats(&case["getaway_custom"]),
            );
        }
    }
}

#[test]
fn rdkit_3d_descriptor_inputs_are_checked() {
    let (mol, _) = chematic_mol::parse_mol(
        "\n  test\n\n  2  1  0  0  0  0  0  0  0  0999 V2000\n    0.0000    0.0000    0.0000 C   0  0\n    1.5000    0.0000    0.0000 O   0  0\n  1  2  1  0\n M  END\n",
    )
    .unwrap();
    let xyz = [[0.0, 0.0, 0.0], [1.5, 0.0, 0.0]];
    assert!(matches!(
        rdkit_rdf(&mol, &xyz[..1]),
        Err(Rdkit3dDescriptorError::LengthMismatch { atoms: 2, rows: 1 })
    ));
    assert!(matches!(
        rdkit_morse(&mol, &[[0.0, 0.0, 0.0], [f64::NAN, 0.0, 0.0]]),
        Err(Rdkit3dDescriptorError::NonFiniteCoordinate { atom_index: 1 })
    ));
    assert!(matches!(
        rdkit_coulomb_matrix(&mol, &[[0.0, 0.0, 0.0], [f64::INFINITY, 0.0, 0.0]]),
        Err(Rdkit3dDescriptorError::NonFiniteCoordinate { atom_index: 1 })
    ));
    assert!(matches!(
        rdkit_whim_custom(&mol, &xyz, 0.001, &[1.0]),
        Err(Rdkit3dDescriptorError::LengthMismatch { atoms: 2, rows: 1 })
    ));
    assert_eq!(rdkit_autocorr3d(&mol, &xyz).unwrap().len(), 80);
    assert_eq!(rdkit_getaway(&mol, &xyz, 2).unwrap().len(), 273);
    let (dummy, _) = chematic_mol::parse_mol(
        "\n  test\n\n  1  0  0  0  0  0  0  0  0  0999 V2000\n    0.0000    0.0000    0.0000 *   0  0\nM  END\n",
    )
    .unwrap();
    let err = rdkit_rdf(&dummy, &[[0.0, 0.0, 0.0]]).unwrap_err();
    assert!(matches!(
        err,
        Rdkit3dDescriptorError::UnsupportedElement {
            atom_index: 0,
            atomic_number: 0
        }
    ));
    assert!(err.to_string().contains("1..=110"));
    let empty = chematic_core::MoleculeBuilder::new().build();
    assert_eq!(
        rdkit_rdf(&empty, &[]),
        Err(Rdkit3dDescriptorError::ZeroAtoms)
    );
    assert_eq!(
        rdkit_coulomb_matrix(&empty, &[]),
        Err(Rdkit3dDescriptorError::ZeroAtoms)
    );
    assert!(rdkit_coulomb_matrix(&mol, &xyz[..1]).is_err());
    for e in [
        Rdkit3dDescriptorError::ZeroAtoms,
        Rdkit3dDescriptorError::LengthMismatch { atoms: 2, rows: 1 },
        Rdkit3dDescriptorError::NonFiniteCoordinate { atom_index: 0 },
    ] {
        assert!(!e.to_string().is_empty());
    }
}

#[test]
fn coulomb_matrix_treats_dummy_atoms_as_atomic_number_zero() {
    let (mol, _) = chematic_mol::parse_mol(
        "\n  test\n\n  2  1  0  0  0  0  0  0  0  0999 V2000\n    0.0000    0.0000    0.0000 *   0  0\n    1.0000    0.0000    0.0000 C   0  0\n  1  2  1  0\nM  END\n",
    )
    .unwrap();
    let cm = rdkit_coulomb_matrix(&mol, &[[0.0, 0.0, 0.0], [1.0, 0.0, 0.0]]).unwrap();
    assert_eq!(cm[0], vec![0.0, 0.0]);
    assert!((cm[1][1] - 0.5 * 6f64.powf(2.4)).abs() < 1e-12);
}
