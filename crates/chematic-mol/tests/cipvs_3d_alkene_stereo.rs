//! CIP Validation Suite inputs generated with the toolkit-independent
//! isomer-truth referee in both original and permuted atom order.
use chematic_mol::{parse_cdxml, parse_mol, parse_mol_v3000, parse_mol_with_coords, write_cdxml};
use chematic_smiles::canonical_smiles;

#[test]
fn vs249_and_vs254_3d_stereo_survives_atom_order_and_ctab_versions() {
    // Each input and expected output was graded independently against the
    // pinned CIPVS 3D truth by scripts/validation/isomer_truth/referee.
    let cases = [
        (
            [
                include_str!("fixtures/cipvs-3d-alkene/VS249-orig.3d.mol"),
                include_str!("fixtures/cipvs-3d-alkene/VS249-perm.3d.mol"),
            ],
            [
                include_str!("fixtures/cipvs-3d-alkene/VS249-orig.3d.v3000"),
                include_str!("fixtures/cipvs-3d-alkene/VS249-perm.3d.v3000"),
            ],
            "Cl[C@@H](C([C@@H](C)Cl)[C@@H](C)Cl)[C@@H]([C@H](Cl)[C@@H]([C@H](Cl)C)[C@H](C)Cl)[C@@H](Br)C[C@@H](C[C@@H](Br)[C@@H]([C@H]([C@@H]([C@H](Cl)C)[C@@H](Cl)C)Cl)[C@H](Cl)C([C@H](C)Cl)[C@H](C)Cl)O",
        ),
        (
            [
                include_str!("fixtures/cipvs-3d-alkene/VS254-orig.3d.mol"),
                include_str!("fixtures/cipvs-3d-alkene/VS254-perm.3d.mol"),
            ],
            [
                include_str!("fixtures/cipvs-3d-alkene/VS254-orig.3d.v3000"),
                include_str!("fixtures/cipvs-3d-alkene/VS254-perm.3d.v3000"),
            ],
            "[C@@H]1([C@@H](Cl)[C@@H]([C@@H](Cl)[C@H]([C@@H]1Cl)Cl)Cl)Cl",
        ),
    ];
    for (v2000, v3000, expected) in cases {
        for input in v2000 {
            assert_eq!(canonical_smiles(&parse_mol(input).unwrap().0), expected);
        }
        for input in v3000 {
            assert_eq!(
                canonical_smiles(&parse_mol_v3000(input).unwrap().0),
                expected
            );
        }
    }
}

#[test]
fn vs254_nearly_overlapping_2d_branches_remain_unspecified() {
    use chematic_core::AtomIdx;
    use chematic_mol::mol2000::read_mol_with_diagnostics;
    use chematic_perception::stereo2d_local::StereoRejectionReason;

    for (input, centers) in [
        (
            include_str!("fixtures/cipvs-3d-alkene/VS254-orig.2d.mol"),
            [1, 4],
        ),
        (
            include_str!("fixtures/cipvs-3d-alkene/VS254-perm.2d.mol"),
            [7, 11],
        ),
    ] {
        let report = read_mol_with_diagnostics(input).unwrap();
        for center in centers {
            let atom = AtomIdx(center);
            assert!(!report.mol.atom(atom).chirality.is_tetrahedral());
            assert!(report.stereo_diagnostics.iter().any(|diagnostic| {
                diagnostic.atom == atom
                    && diagnostic.reason == StereoRejectionReason::DegenerateGeometry
            }));
        }
    }
}

#[test]
fn vs293_bridgehead_stereo_depends_on_ring_alkenes() {
    let expected = r"C/1=C/2CC/C=C\3CC/C=C(\C[C@@H](C3)C2)CC1";
    let mirror = r"C/1=C/2CC/C=C\3CC/C=C(\C[C@H](C3)C2)CC1";
    for input in [
        include_str!("fixtures/cipvs-3d-alkene/VS293-orig.mol"),
        include_str!("fixtures/cipvs-3d-alkene/VS293-perm.mol"),
    ] {
        let (mol, _) = parse_mol(input).unwrap();
        assert_eq!(canonical_smiles(&mol), expected);
        let mut lines: Vec<String> = input.lines().map(str::to_owned).collect();
        let count: usize = lines[3][0..3].trim().parse().unwrap();
        for line in &mut lines[4..4 + count] {
            let z: f64 = line[20..30].trim().parse().unwrap();
            line.replace_range(20..30, &format!("{:10.4}", -z));
        }
        let (mirrored, _) = parse_mol(&(lines.join("\n") + "\n")).unwrap();
        assert_eq!(canonical_smiles(&mirrored), mirror);
    }
    for input in [
        include_str!("fixtures/cipvs-3d-alkene/VS293-orig.v3000"),
        include_str!("fixtures/cipvs-3d-alkene/VS293-perm.v3000"),
    ] {
        let (mol, _) = parse_mol_v3000(input).unwrap();
        assert_eq!(canonical_smiles(&mol), expected);
    }
}

#[test]
fn vs191_distinguishes_alkene_branches_by_their_own_3d_geometry() {
    // The independent referee graded this spelling against 3D suite truth.
    let expected = r"C(/C/C(=C\[C@H](C=C(C/C=C\C)C/C=C\C)O)C/C=C/C)=C/C";
    for input in [
        include_str!("fixtures/cipvs-3d-alkene/VS191-orig.mol"),
        include_str!("fixtures/cipvs-3d-alkene/VS191-perm.mol"),
    ] {
        let (mol, _) = parse_mol(input).unwrap();
        assert_eq!(canonical_smiles(&mol), expected);
    }
    for input in [
        include_str!("fixtures/cipvs-3d-alkene/VS191-orig.v3000"),
        include_str!("fixtures/cipvs-3d-alkene/VS191-perm.v3000"),
    ] {
        let (mol, _) = parse_mol_v3000(input).unwrap();
        assert_eq!(canonical_smiles(&mol), expected);
    }
}

#[test]
fn alkene_with_enantiomorphic_substituents_survives_3d_reading() {
    for (input, truth) in [
        (
            include_str!("fixtures/cipvs-3d-alkene/VS229-orig.mol"),
            r"[C@@H](C)(/C(=C/C)[C@@H](Cl)C)Cl",
        ),
        (
            include_str!("fixtures/cipvs-3d-alkene/VS229-perm.mol"),
            r"[C@@H](C)(/C(=C/C)[C@@H](Cl)C)Cl",
        ),
        (
            include_str!("fixtures/cipvs-3d-alkene/VS245-orig.mol"),
            r"C[C@@H](/C(=C(/[C@@H](Br)C)[C@@H](C)Br)[C@@H](C)Cl)Cl",
        ),
        (
            include_str!("fixtures/cipvs-3d-alkene/VS245-perm.mol"),
            r"C[C@@H](/C(=C(/[C@@H](Br)C)[C@@H](C)Br)[C@@H](C)Cl)Cl",
        ),
    ] {
        let (mol, _) = parse_mol(input).unwrap();
        // These spellings were independently graded against the suite truth;
        // equivalent directional spellings need not canonicalize identically.
        assert_eq!(canonical_smiles(&mol), truth);
    }
}

#[test]
fn drawings_keep_alkene_stereo_when_converted_to_cdxml() {
    for (input, truth) in [
        (
            include_str!("fixtures/cipvs-3d-alkene/VS229-orig.2d.mol"),
            r"[C@@H](C)(/C(=C/C)[C@@H](Cl)C)Cl",
        ),
        (
            include_str!("fixtures/cipvs-3d-alkene/VS229-perm.2d.mol"),
            r"[C@@H](C)(/C(=C/C)[C@@H](Cl)C)Cl",
        ),
        (
            include_str!("fixtures/cipvs-3d-alkene/VS245-orig.2d.mol"),
            r"C[C@@H](/C(=C(/[C@@H](Br)C)[C@@H](C)Br)[C@@H](C)Cl)Cl",
        ),
        (
            include_str!("fixtures/cipvs-3d-alkene/VS245-perm.2d.mol"),
            r"C[C@@H](/C(=C([C@@H](Br)C)\[C@@H](C)Br)[C@@H](C)Cl)Cl",
        ),
    ] {
        let (mol, _, coords) = parse_mol_with_coords(input).unwrap();
        let cdxml = write_cdxml(&mol, &coords);
        let (parsed, _) = parse_cdxml(&cdxml).unwrap();
        assert_eq!(canonical_smiles(&parsed), truth);
    }
}

#[test]
fn v3000_alkenes_keep_the_same_stereo_in_both_atom_orders() {
    for (input, truth) in [
        (
            include_str!("fixtures/cipvs-3d-alkene/VS229-orig.v3000"),
            r"[C@@H](C)(/C(=C/C)[C@@H](Cl)C)Cl",
        ),
        (
            include_str!("fixtures/cipvs-3d-alkene/VS229-perm.v3000"),
            r"[C@@H](C)(/C(=C/C)[C@@H](Cl)C)Cl",
        ),
        (
            include_str!("fixtures/cipvs-3d-alkene/VS245-orig.v3000"),
            r"C[C@@H](/C(=C(/[C@@H](Br)C)[C@@H](C)Br)[C@@H](C)Cl)Cl",
        ),
        (
            include_str!("fixtures/cipvs-3d-alkene/VS245-perm.v3000"),
            r"C[C@@H](/C(=C(/[C@@H](Br)C)[C@@H](C)Br)[C@@H](C)Cl)Cl",
        ),
    ] {
        let (mol, _) = parse_mol_v3000(input).unwrap();
        assert_eq!(canonical_smiles(&mol), truth);
    }
}

#[test]
fn multiple_stereo_dependent_alkenes_survive_vs272() {
    // The referee independently graded both directional spellings as the
    // same suite truth. The canonical writer may choose different carriers.
    for (input, truth) in [
        (
            include_str!("fixtures/cipvs-3d-alkene/VS272-orig.mol3d.mol"),
            r"[C@@H](Cl)(C(/[C@@H](C([C@@H](Cl)C)[C@@H](Cl)C)Cl)=C/1[C@@H](C(=C(/[C@@H]([C@@H]([C@H](Cl)C)[C@@H](Cl)C)Cl)[C@H](C([C@H](C)Cl)[C@H](C)Cl)Cl)\[C@@H]1Br)Br)[C@@H]([C@H](C)Cl)[C@@H](C)Cl",
        ),
        (
            include_str!("fixtures/cipvs-3d-alkene/VS272-perm.mol3d.mol"),
            r"[C@@H](Cl)(/C([C@@H](C([C@@H](Cl)C)[C@@H](Cl)C)Cl)=C/1[C@@H](C(=C(/[C@H](C([C@@H](Cl)C)[C@@H](Cl)C)Cl)[C@@H]([C@@H]([C@@H](C)Cl)[C@H](C)Cl)Cl)/[C@@H]1Br)Br)[C@@H]([C@H](C)Cl)[C@@H](C)Cl",
        ),
    ] {
        let (mol, _) = parse_mol(input).unwrap();
        assert_eq!(canonical_smiles(&mol), truth);
    }
}

#[test]
fn vs272_mol_to_cdxml_keeps_both_alkenes() {
    let input = include_str!("fixtures/cipvs-3d-alkene/VS272-orig.mol.mol");
    let (mol, _, coords) = parse_mol_with_coords(input).unwrap();
    let (parsed, _) = parse_cdxml(&write_cdxml(&mol, &coords)).unwrap();
    let got = canonical_smiles(&parsed);
    // This exact spelling was graded against the original 3D truth by the
    // independent referee, including both E/Z and all tetrahedral centers.
    assert_eq!(
        got,
        r"[C@@H]/1(/C([C@H](C1=C([C@H]([C@@]([C@@H](C)Cl)([H])[C@@H](Cl)C)Cl)\[C@@H]([C@@]([C@H](C)Cl)([C@H](C)Cl)[H])Cl)Br)=C(/[C@@H]([C@@]([C@@H](Cl)C)([H])[C@H](Cl)C)Cl)[C@@H](Cl)[C@@]([C@@H](Cl)C)([C@H](C)Cl)[H])Br"
    );
}
