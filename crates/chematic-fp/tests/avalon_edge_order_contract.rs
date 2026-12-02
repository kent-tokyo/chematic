use chematic_fp::rdkit_avalon::{
    AvalonAtom, AvalonBond, AvalonMolecule, RDKIT_AVALON_DEFAULT_BIT_FLAGS, avalon_fp_bytes,
};

#[test]
fn cyclic_fingerprint_is_stable_under_reordering_bond_records() {
    let atom = AvalonAtom {
        symbol: "C".into(),
        charge: 0,
        radical: 0,
        atext: String::new(),
    };
    let mut molecule = AvalonMolecule {
        atoms: vec![atom; 6],
        bonds: [[1, 2], [3, 4], [2, 3], [4, 5], [5, 6], [6, 1], [2, 5]]
            .into_iter()
            .map(|atoms| AvalonBond {
                atoms,
                bond_type: 1,
            })
            .collect(),
    };
    let first = avalon_fp_bytes(&molecule, 512, RDKIT_AVALON_DEFAULT_BIT_FLAGS);
    molecule.bonds.reverse();
    let reordered = avalon_fp_bytes(&molecule, 512, RDKIT_AVALON_DEFAULT_BIT_FLAGS);
    assert!(first.iter().any(|&byte| byte != 0));
    assert_eq!(first, reordered);
}

#[test]
fn shortcut_labels_affect_fingerprint_only_when_enabled() {
    let r = |label: &str| AvalonAtom {
        symbol: "R".into(),
        charge: 0,
        radical: 0,
        atext: label.into(),
    };
    let carbon = AvalonAtom {
        symbol: "C".into(),
        charge: 0,
        radical: 0,
        atext: String::new(),
    };
    let molecule = |label: &str| AvalonMolecule {
        atoms: vec![r(label), carbon.clone()],
        bonds: vec![AvalonBond {
            atoms: [1, 2],
            bond_type: 1,
        }],
    };
    // Avalon USE_SHORTCUT_LABELS bit, part of the bitFlags input.
    let without_labels = RDKIT_AVALON_DEFAULT_BIT_FLAGS & !0x800000;
    let labeled_a = avalon_fp_bytes(&molecule("Et"), 2048, RDKIT_AVALON_DEFAULT_BIT_FLAGS);
    let labeled_b = avalon_fp_bytes(&molecule("Me"), 2048, RDKIT_AVALON_DEFAULT_BIT_FLAGS);
    assert_ne!(labeled_a, labeled_b);
    assert_eq!(
        avalon_fp_bytes(&molecule("Et"), 2048, without_labels),
        avalon_fp_bytes(&molecule("Me"), 2048, without_labels)
    );
}

#[test]
fn distinct_cyclic_graphs_keep_fingerprints_when_bond_rows_are_reordered() {
    let atom = AvalonAtom {
        symbol: "C".into(),
        charge: 0,
        radical: 0,
        atext: String::new(),
    };
    let cases: &[&[[i32; 2]]] = &[
        &[[1, 2], [2, 3], [3, 1]],
        &[[1, 2], [2, 3], [3, 4], [4, 1], [2, 5], [5, 6], [6, 3]],
        &[[1, 2], [2, 3], [3, 1], [4, 5], [5, 6], [6, 4]],
        &[[1, 2], [2, 3], [3, 4], [4, 1], [1, 5], [5, 6], [6, 3]],
        &[
            [1, 2],
            [2, 3],
            [3, 4],
            [4, 5],
            [5, 1],
            [2, 6],
            [6, 7],
            [7, 4],
        ],
    ];
    for edges in cases {
        let count = edges.iter().flatten().copied().max().unwrap() as usize;
        let mut molecule = AvalonMolecule {
            atoms: vec![atom.clone(); count],
            bonds: edges
                .iter()
                .copied()
                .map(|atoms| AvalonBond {
                    atoms,
                    bond_type: 1,
                })
                .collect(),
        };
        let before = avalon_fp_bytes(&molecule, 512, RDKIT_AVALON_DEFAULT_BIT_FLAGS);
        molecule.bonds.reverse();
        let after = avalon_fp_bytes(&molecule, 512, RDKIT_AVALON_DEFAULT_BIT_FLAGS);
        assert_eq!(before, after, "{edges:?}");
    }
}

#[test]
fn molblock_reader_matches_rdkit_for_aromatic_bonds_and_special_symbols() {
    // RDKit 2026.09.2 pyAvalonTools.GetAvalonFP(molblock, False, 512):
    // aromatic (type 4) bonds, a deuterium "D" and a generic "X" atom.
    let cases: [(&str, &[usize]); 3] = [
        (
            "\n  test\n\n  7  7  0  0  0  0  0  0  0  0999 V2000\n    0.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n    1.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n    2.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n    3.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n    4.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n    5.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n    6.0000    0.0000    0.0000 D   0  0  0  0  0  0  0  0  0  0  0  0\n  1  2  4  0\n  2  3  4  0\n  3  4  4  0\n  4  5  4  0\n  5  6  4  0\n  6  1  4  0\n  1  7  1  0\nM  END\n",
            &[67, 138, 157, 293, 341, 343, 351, 455, 464],
        ),
        (
            "\n  test\n\n  7  7  0  0  0  0  0  0  0  0999 V2000\n    0.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n    1.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n    2.0000    0.0000    0.0000 N   0  0  0  0  0  0  0  0  0  0  0  0\n    3.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n    4.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n    5.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n    6.0000    0.0000    0.0000 X   0  0  0  0  0  0  0  0  0  0  0  0\n  1  2  4  0\n  2  3  4  0\n  3  4  4  0\n  4  5  4  0\n  5  6  4  0\n  6  1  4  0\n  1  7  1  0\nM  END\n",
            &[
                16, 67, 81, 116, 138, 145, 157, 251, 274, 281, 293, 304, 305, 319, 341, 343, 350,
                351, 370, 399, 464, 488, 492,
            ],
        ),
        (
            "\n  test\n\n 10 11  0  0  0  0  0  0  0  0999 V2000\n    0.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n    1.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n    2.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n    3.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n    4.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n    5.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n    6.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n    7.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n    8.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n    9.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n  1  2  4  0\n  2  3  4  0\n  3  4  4  0\n  4  5  4  0\n  5  6  4  0\n  6  1  4  0\n  5  7  4  0\n  7  8  4  0\n  8  9  4  0\n  9 10  4  0\n 10  6  4  0\nM  END\n",
            &[
                13, 41, 138, 157, 203, 214, 293, 305, 320, 343, 351, 371, 383, 405, 417, 440, 455,
                464, 502,
            ],
        ),
    ];
    for (block, want) in cases {
        let mol = chematic_fp::rdkit_avalon::read_molblock(block).unwrap();
        let fp = avalon_fp_bytes(&mol, 512, RDKIT_AVALON_DEFAULT_BIT_FLAGS);
        assert_eq!(chematic_fp::rdkit_avalon::on_bits(&fp), want, "{block}");
    }
}

#[test]
fn molblock_query_symbols_match_rdkit() {
    // RDKit 2026.09.2 pyAvalonTools.GetAvalonFP(molblock, False, 512) for a
    // three-membered aromatic ring carrying T / Q / M / A / R atoms.
    let cases: [(&str, &[usize]); 5] = [
        (
            "\n  test\n\n  4  4  0  0  0  0  0  0  0  0999 V2000\n    0.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n    1.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n    2.0000    0.0000    0.0000 N   0  0  0  0  0  0  0  0  0  0  0  0\n    3.0000    0.0000    0.0000 T   0  0  0  0  0  0  0  0  0  0  0  0\n  1  2  4  0\n  2  3  4  0\n  3  1  4  0\n  1  4  1  0\nM  END\n",
            &[
                7, 10, 24, 67, 118, 145, 157, 183, 185, 212, 251, 281, 293, 304, 310, 350, 370,
                403, 412, 484, 489,
            ],
        ),
        (
            "\n  test\n\n  4  4  0  0  0  0  0  0  0  0999 V2000\n    0.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n    1.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n    2.0000    0.0000    0.0000 N   0  0  0  0  0  0  0  0  0  0  0  0\n    3.0000    0.0000    0.0000 Q   0  0  0  0  0  0  0  0  0  0  0  0\n  1  2  4  0\n  2  3  4  0\n  3  1  4  0\n  1  4  1  0\nM  END\n",
            &[
                7, 10, 24, 67, 118, 145, 157, 183, 185, 212, 251, 274, 281, 293, 304, 310, 319,
                350, 370, 403, 412, 484, 489,
            ],
        ),
        (
            "\n  test\n\n  4  4  0  0  0  0  0  0  0  0999 V2000\n    0.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n    1.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n    2.0000    0.0000    0.0000 N   0  0  0  0  0  0  0  0  0  0  0  0\n    3.0000    0.0000    0.0000 M   0  0  0  0  0  0  0  0  0  0  0  0\n  1  2  4  0\n  2  3  4  0\n  3  1  4  0\n  1  4  1  0\nM  END\n",
            &[
                7, 10, 24, 67, 118, 145, 157, 183, 185, 212, 251, 274, 281, 293, 304, 310, 319,
                350, 370, 403, 412, 484, 489,
            ],
        ),
        (
            "\n  test\n\n  4  4  0  0  0  0  0  0  0  0999 V2000\n    0.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n    1.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n    2.0000    0.0000    0.0000 N   0  0  0  0  0  0  0  0  0  0  0  0\n    3.0000    0.0000    0.0000 A   0  0  0  0  0  0  0  0  0  0  0  0\n  1  2  4  0\n  2  3  4  0\n  3  1  4  0\n  1  4  1  0\nM  END\n",
            &[
                7, 10, 24, 67, 118, 145, 157, 183, 185, 212, 251, 274, 281, 293, 304, 310, 319,
                350, 370, 403, 412, 484, 489,
            ],
        ),
        (
            "\n  test\n\n  4  4  0  0  0  0  0  0  0  0999 V2000\n    0.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n    1.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n    2.0000    0.0000    0.0000 N   0  0  0  0  0  0  0  0  0  0  0  0\n    3.0000    0.0000    0.0000 R   0  0  0  0  0  0  0  0  0  0  0  0\n  1  2  4  0\n  2  3  4  0\n  3  1  4  0\n  1  4  1  0\nM  END\n",
            &[
                7, 10, 24, 67, 118, 145, 157, 183, 185, 212, 251, 274, 281, 293, 304, 310, 319,
                350, 370, 403, 412, 484, 489,
            ],
        ),
    ];
    for (block, want) in cases {
        let mol = chematic_fp::rdkit_avalon::read_molblock(block).unwrap();
        let fp = avalon_fp_bytes(&mol, 512, RDKIT_AVALON_DEFAULT_BIT_FLAGS);
        assert_eq!(chematic_fp::rdkit_avalon::on_bits(&fp), want, "{block}");
    }
}
