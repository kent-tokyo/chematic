//! Constrained nitrogen 3D stereo, independently graded with the CIPVS referee.
use chematic_mol::{parse_mol, parse_mol_v3000};
use chematic_smiles::canonical_smiles;

const DIR: &str = concat!(
    env!("CARGO_MANIFEST_DIR"),
    "/tests/fixtures/cipvs-3d-bridge-n/"
);

#[test]
fn bridgehead_nitrogen_retains_geometry_in_both_orders_and_mirrors() {
    for order in ["orig", "perm"] {
        for suffix in ["", "-v3000", "-mirror"] {
            let path = format!("{DIR}VS132-{order}{suffix}.mol");
            let input = std::fs::read_to_string(path).unwrap();
            let (mol, _) = if suffix == "-v3000" {
                parse_mol_v3000(&input).unwrap()
            } else {
                parse_mol(&input).unwrap()
            };
            let expected = if suffix == "-mirror" {
                "C=4C3=C(C=C(C=4)C)C[N@@]2C1=C(C[N@]3C2)C=C(C=C1)C"
            } else {
                "C=4C3=C(C=C(C=4)C)C[N@]2C1=C(C[N@@]3C2)C=C(C=C1)C"
            };
            assert_eq!(canonical_smiles(&mol), expected, "{order}{suffix}");
        }
    }
}

#[test]
fn explicitly_unknown_bond_blocks_bridge_nitrogen_recovery() {
    let input = std::fs::read_to_string(format!("{DIR}VS132-orig.mol")).unwrap();
    let mut lines: Vec<String> = input.lines().map(str::to_owned).collect();
    let atoms: usize = lines[3][..3].trim().parse().unwrap();
    let bonds: usize = lines[3][3..6].trim().parse().unwrap();
    let line = (4 + atoms..4 + atoms + bonds)
        .find(|&i| lines[i][6..9].trim() == "1")
        .unwrap();
    lines[line].replace_range(9..12, "  4");
    let (mol, _) = parse_mol(&(lines.join("\n") + "\n")).unwrap();
    assert!(
        mol.bonds()
            .any(|(idx, _)| mol.bond_stereo_is_unspecified(idx))
    );
    let output = canonical_smiles(&mol);
    assert!(!output.contains("[N@"), "{output}");
}

#[test]
fn generated_heterocycle_recovers_3d_nitrogen_stereo() {
    for order in ["0", "7"] {
        for mirror in [false, true] {
            let suffix = if mirror { "-mirror" } else { "" };
            let input =
                std::fs::read_to_string(format!("{DIR}heterocycle-{order}{suffix}.mol")).unwrap();
            let (mol, _) = parse_mol(&input).unwrap();
            let expected = if mirror {
                "C2=C(C5=NC[C@]4(O5)[C@H]3CC[N@@](C4)C3)C1=CC=CC=C1N2C"
            } else {
                "C2=C(C5=NC[C@@]4(O5)[C@@H]3CC[N@](C4)C3)C1=CC=CC=C1N2C"
            };
            assert_eq!(canonical_smiles(&mol), expected, "{order}{suffix}");
        }
    }
}
