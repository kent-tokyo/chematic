//! Depiction and MOL block outputs pinned to RDKit 2026.09.3
//! (`rdDepictor.Compute2DCoords(Chem.MolFromSmiles(s))`, `Chem.MolToMolBlock`).

use crate::{parse, rdkit_2d_coords, rdkit_mol_block_2d};

fn coords(smiles: &str) -> Vec<[f64; 2]> {
    rdkit_2d_coords(&parse(smiles).unwrap()).unwrap()
}

/// Every coordinate RDKit assigns, allowing for platform-libm last-bit drift.
#[test]
fn small_molecules_match_rdkit_with_platform_tolerance() {
    let cases: &[(&str, &[[u64; 2]])] = &[
        (
            "CCO",
            &[
                [0xbff4c8dc2e423980, 0xbfcffffffffffff5],
                [0x0000000000000000, 0x3fe0000000000001],
                [0x3ff4c8dc2e423980, 0xbfd0000000000006],
            ],
        ),
        (
            "c1ccc2ccccc2c1",
            &[
                [0x4004c8dc2e423980, 0xbfe8000000000001],
                [0x4004c8dc2e423981, 0x3fe7fffffffffffc],
                [0x3ff4c8dc2e423983, 0x3ff8000000000001],
                [0x3c90000000000000, 0x3fe8000000000004],
                [0xbff4c8dc2e42397e, 0x3ff8000000000002],
                [0xc004c8dc2e423980, 0x3fe8000000000003],
                [0xc004c8dc2e423980, 0xbfe7fffffffffffe],
                [0xbff4c8dc2e423983, 0xbff8000000000001],
                [0xbcc6000000000000, 0xbfe7fffffffffffa],
                [0x3ff4c8dc2e42397a, 0xbff8000000000001],
            ],
        ),
        (
            "C/C=C/C(=O)O",
            &[
                [0xc006ff820c828bed, 0xbfcc1e3fb4f1dc38],
                [0xbff7b8637542fa81, 0x3fd5ab7b669c1b8c],
                [0xbfd3631b00c06309, 0xbfe2d0d9120eea82],
                [0x3ff16dd9e3920497, 0xbf9e716e308cb5c0],
                [0x3ff4d4ddd241402f, 0x3ff7482c7a318bb8],
                [0x400226bb4c52732a, 0xbfee9a2236e15df7],
            ],
        ),
        (
            "C1CC2CCC1C2",
            &[
                [0x3ff8d732e136ae02, 0xbfe8000000000000],
                [0x3ff8d732e136ae00, 0x3fe7fffffffffffe],
                [0x3fc01f42961b7206, 0x3ff36a99b4b1f77e],
                [0xbff4cf623bafd17e, 0x3fe7fffffffffffe],
                [0xbff4cf623bafd17f, 0xbfe8000000000000],
                [0x3fc01f42961b7204, 0xbff36a99b4b1f77e],
                [0xbfe82ee3e1292b0b, 0xbca0000000000000],
            ],
        ),
        (
            "CC(C)(C)C(C)(C)C",
            &[
                [0xbfe8000000000000, 0x3ff8000000000000],
                [0xbfe8000000000002, 0x3ca0000000000000],
                [0xbfe8000000000002, 0xbff8000000000000],
                [0xc002000000000001, 0x3cb0000000000000],
                [0x3fe8000000000000, 0x0000000000000000],
                [0x3fe8000000000000, 0xbff8000000000000],
                [0x3fe8000000000002, 0x3ff8000000000000],
                [0x4002000000000000, 0x0000000000000000],
            ],
        ),
        (
            "C1CCC2(CC1)CCCC2",
            &[
                [0x4005e7664ee9ed89, 0xbc93333333333334],
                [0x3fffcecc9dd3db12, 0x3ff4c8dc2e423980],
                [0x3fdf3b32774f6c48, 0x3ff4c8dc2e423981],
                [0xbfd0c4cd88b093c0, 0x3ca0df9fb304f072],
                [0x3fdf3b32774f6c36, 0xbff4c8dc2e42397f],
                [0x3fffcecc9dd3db0d, 0xbff4c8dc2e423983],
                [0xbff24c8da58428b7, 0x3ff36a99b4b1f77e],
                [0xc0048fec19fbb43a, 0x3fe8000000000002],
                [0xc0048fec19fbb43c, 0xbfe7fffffffffffd],
                [0xbff24c8da58428b7, 0xbff36a99b4b1f77d],
            ],
        ),
        (
            "CC.O",
            &[
                [0xbfe8000000000000, 0x3c90000000000000],
                [0x3fe8000000000000, 0xbc90000000000000],
                [0x0000000000000000, 0x3ff0000000000000],
            ],
        ),
    ];
    for (smiles, expected) in cases {
        let got = coords(smiles);
        assert_eq!(got.len(), expected.len(), "{smiles}");
        for (atom, (actual, reference)) in got.iter().zip(expected.iter()).enumerate() {
            for axis in 0..2 {
                let reference = f64::from_bits(reference[axis]);
                assert!(
                    (actual[axis] - reference).abs() <= 1e-12,
                    "{smiles}: atom {atom} axis {axis}: {} differs from RDKit {reference}",
                    actual[axis]
                );
            }
        }
    }
}

fn quantized_fnv(coords: &[[f64; 2]]) -> u64 {
    let mut h: u64 = 0xcbf2_9ce4_8422_2325;
    for p in coords {
        for v in p {
            let quantized = (v * 1e9).round() as i64;
            h ^= quantized as u64;
            h = h.wrapping_mul(0x0100_0000_01b3);
        }
    }
    h
}

/// Fused, bridged and crowded systems (ring merging, collision removal by
/// bond flips, angle opening and bond shortening): a nanometre-precision
/// quantized hash of every coordinate RDKit assigns. Quantization keeps this
/// portable across the last-bit differences of platform libm implementations.
#[test]
fn larger_molecules_match_rdkit_with_platform_tolerance() {
    let cases: &[(&str, usize, u64)] = &[
        (
            "CC1=C2[C@@]([C@]([C@H]([C@@H]3[C@]4([C@H](OC4)C[C@@H]([C@]3(C(=O)[C@@H]2OC(=O)C)C)O)OC(=O)C)OC(=O)c5ccccc5)(C[C@@H]1OC(=O)[C@H](O)[C@@H](NC(=O)c6ccccc6)c7ccccc7)O)(C)C",
            62,
            0x73a1f439265ad7ea,
        ),
        (
            "c12c3c4c5c1c1c6c7c2c2c8c3c3c9c4c4c%10c5c5c1c1c6c6c%11c7c2c2c7c8c3c3c8c9c4c4c9c%10c5c5c1c1c6c6c%11c2c2c7c3c3c8c4c4c9c5c1c1c6c2c3c41",
            60,
            0xefccc9e41862ef6e,
        ),
        (
            "CC(C)(C)C(C(C)(C)C)(C(C)(C)C)C(C)(C)C",
            17,
            0xd0e8e45e5e056385,
        ),
        ("C1CCCCCCCCCCCCCCCCCCCCCCC1", 24, 0x4b1e0d2c5f51dc35),
        (
            "CCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCC",
            48,
            0x00a10efcaacac169,
        ),
        ("C1CCCCC/C=C/CCCC1", 12, 0xf8ba6f25ee2b1396),
    ];
    for &(smiles, n, hash) in cases {
        let got = coords(smiles);
        assert_eq!(got.len(), n, "{smiles}");
        assert_eq!(quantized_fnv(&got), hash, "{smiles}");
    }
}

/// Wedges, crossed double bonds, charges, isotopes and a ring closure
/// whose bond symbol is written at the closing digit.
#[test]
fn mol_blocks_match_rdkit() {
    let cases: &[(&str, &str)] = &[
        (
            "C[C@H](O)F",
            "\n     RDKit          2D\n\n  4  3  0  0  0  0  0  0  0  0999 V2000\n   -1.2990   -0.7500    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n    0.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n    1.2990   -0.7500    0.0000 O   0  0  0  0  0  0  0  0  0  0  0  0\n    0.0000    1.5000    0.0000 F   0  0  0  0  0  0  0  0  0  0  0  0\n  2  1  1  1\n  2  3  1  0\n  2  4  1  0\nM  END\n",
        ),
        (
            "C[N+](C)(C)C.[Cl-]",
            "\n     RDKit          2D\n\n  6  4  0  0  0  0  0  0  0  0999 V2000\n   -1.2990   -0.7500    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n    0.0000   -0.0000    0.0000 N   0  0  0  0  0  0  0  0  0  0  0  0\n    1.2990    0.7500    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n    0.7500   -1.2990    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n   -0.7500    1.2990    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n    2.2990    0.0000    0.0000 Cl  0  0  0  0  0  0  0  0  0  0  0  0\n  1  2  1  0\n  2  3  1  0\n  2  4  1  0\n  2  5  1  0\nM  CHG  2   2   1   6  -1\nM  END\n",
        ),
        (
            "CC=CC",
            "\n     RDKit          2D\n\n  4  3  0  0  0  0  0  0  0  0999 V2000\n   -1.9796   -0.1365    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n   -0.5994    0.4508    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n    0.5994   -0.4508    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n    1.9796    0.1365    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n  1  2  1  0\n  2  3  2  3\n  3  4  1  0\nM  END\n",
        ),
        (
            "c1ccccc1/C=C/C",
            "\n     RDKit          2D\n\n  9  9  0  0  0  0  0  0  0  0999 V2000\n    0.9405   -1.4059    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n    2.3984   -1.0531    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n    2.8217    0.3860    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n    1.7872    1.4721    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n    0.3293    1.1192    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n   -0.0941   -0.3198    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n   -1.5520   -0.6727    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n   -2.5865    0.4135    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n   -4.0444    0.0606    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n  1  2  1  0\n  2  3  2  0\n  3  4  1  0\n  4  5  2  0\n  5  6  1  0\n  6  7  1  0\n  7  8  2  0\n  8  9  1  0\n  6  1  2  0\nM  END\n",
        ),
        (
            "[13CH3]C(=O)[O-]",
            "\n     RDKit          2D\n\n  4  3  0  0  0  0  0  0  0  0999 V2000\n   -1.2990   -0.7500    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n    0.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n    0.0000    1.5000    0.0000 O   0  0  0  0  0  0  0  0  0  0  0  0\n    1.2990   -0.7500    0.0000 O   0  0  0  0  0  0  0  0  0  0  0  0\n  1  2  1  0\n  2  3  2  0\n  2  4  1  0\nM  CHG  1   4  -1\nM  ISO  1   1  13\nM  END\n",
        ),
        (
            "N#Cc1cc2c(cc1[N+](=O)[O-])=NC(=O)C(=O)N=2",
            "\n     RDKit          2D\n\n 17 18  0  0  0  0  0  0  0  0999 V2000\n   -4.3013   -2.4367    0.0000 N   0  0  0  0  0  0  0  0  0  0  0  0\n   -3.0196   -1.6574    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n   -1.7380   -0.8780    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n   -0.4222   -1.5983    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n    0.8594   -0.8189    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n    0.8253    0.6807    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n   -0.4905    1.4010    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n   -1.7721    0.6216    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n   -3.0879    1.3419    0.0000 N   0  0  0  0  0  0  0  0  0  0  0  0\n   -4.3695    0.5625    0.0000 O   0  0  0  0  0  0  0  0  0  0  0  0\n   -3.1220    2.8415    0.0000 O   0  0  0  0  0  0  0  0  0  0  0  0\n    2.1069    1.4601    0.0000 N   0  0  0  0  0  0  0  0  0  0  0  0\n    3.4227    0.7398    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n    4.7043    1.5192    0.0000 O   0  0  0  0  0  0  0  0  0  0  0  0\n    3.4568   -0.7598    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n    4.7726   -1.4801    0.0000 O   0  0  0  0  0  0  0  0  0  0  0  0\n    2.1752   -1.5392    0.0000 N   0  0  0  0  0  0  0  0  0  0  0  0\n  1  2  3  0\n  2  3  1  0\n  3  4  2  0\n  4  5  1  0\n  5  6  1  0\n  6  7  1  0\n  7  8  2  0\n  8  9  1  0\n  9 10  2  0\n  9 11  1  0\n  6 12  2  0\n 12 13  1  0\n 13 14  2  0\n 13 15  1  0\n 15 16  2  0\n 15 17  1  0\n  8  3  1  0\n 17  5  2  0\nM  CHG  2   9   1  11  -1\nM  END\n",
        ),
        // Bridged system: RDKit 2026.09 wedges the innermost bond.
        (
            "C[C@@H]1CC[C@H]2[C@@H](C)C(=O)O[C@@H]3O[C@@]4(C)CC[C@@H]1C32OO4",
            "\n     RDKit          2D\n\n 20 23  0  0  0  0  0  0  0  0999 V2000\n    1.9492    3.6072    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n    0.7707    2.6793    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n   -0.6222    3.2361    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n   -1.8008    2.3082    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n   -1.5865    0.8236    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n   -2.7651   -0.1043    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n   -4.1579    0.4524    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n   -2.5508   -1.5889    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n   -3.7294   -2.5168    0.0000 O   0  0  0  0  0  0  0  0  0  0  0  0\n   -1.1579   -2.1457    0.0000 O   0  0  0  0  0  0  0  0  0  0  0  0\n    0.0206   -1.2178    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n    1.2869   -0.8779    0.0000 O   0  0  0  0  0  0  0  0  0  0  0  0\n    2.4283   -1.8511    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n    3.3562   -3.0296    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n    3.0876   -0.5037    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n    2.4452    0.8518    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n    0.9849    1.1947    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n   -0.1936    0.2668    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n    1.0205   -0.7139    0.0000 O   0  0  0  0  0  0  0  0  0  0  0  0\n    1.2142   -0.8704    0.0000 O   0  0  0  0  0  0  0  0  0  0  0  0\n  2  1  1  1\n  2  3  1  0\n  3  4  1  0\n  4  5  1  0\n  5  6  1  0\n  6  7  1  6\n  6  8  1  0\n  8  9  2  0\n  8 10  1  0\n 10 11  1  0\n 11 12  1  0\n 12 13  1  0\n 13 14  1  6\n 13 15  1  0\n 15 16  1  0\n 16 17  1  0\n 17 18  1  6\n 18 19  1  0\n 19 20  1  0\n 17  2  1  0\n  5 18  1  6\n 11 18  1  1\n 20 13  1  0\nM  END\n",
        ),
    ];
    for (smiles, expected) in cases {
        let got = rdkit_mol_block_2d(&parse(smiles).unwrap()).unwrap();
        assert_eq!(&got, expected, "{smiles}");
    }
}

#[test]
fn v3000_and_unsupported_inputs_are_refused() {
    // Dative bonds switch RDKit's writer to V3000 (written, not refused).
    let block = rdkit_mol_block_2d(&parse("[NH3]->[Pt](Cl)(Cl)<-[NH3]").unwrap()).unwrap();
    assert!(block.contains("999 V3000\nM  V30 BEGIN CTAB\nM  V30 COUNTS 5 4 0 0 0\n"));
    // Non-tetrahedral centres take RDKit's fixed templates.
    let xy = rdkit_2d_coords(&parse("[Pt@SP1](Cl)(Cl)(N)N").unwrap()).unwrap();
    let r = 1.060_660_5; // RDKit's ISQRT2 (0.707107) * BOND_LEN (1.5)
    let close = |p: [f64; 2], q: [f64; 2]| (p[0] - q[0]).abs() < 1e-9 && (p[1] - q[1]).abs() < 1e-9;
    assert!(close(xy[0], [0.0, 0.0]));
    assert!(close(xy[1], [-r, -r]));
    assert!(close(xy[3], [r, r]));
}
