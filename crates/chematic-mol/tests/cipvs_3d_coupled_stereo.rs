//! Geometry and stereo-symmetry refinement for coupled ring stereochemistry.
//! The expected spellings were independently graded against the CIPVS truth.

use chematic_mol::{parse_mol, parse_mol_v3000};
use chematic_smiles::canonical_smiles;

const DIR: &str = concat!(
    env!("CARGO_MANIFEST_DIR"),
    "/tests/fixtures/cipvs-3d-coupled/"
);

#[test]
fn coupled_ring_3d_centres_and_exocyclic_bonds_survive_both_atom_orders() {
    let table = std::fs::read_to_string(format!("{DIR}graded.tsv")).unwrap();
    for row in table.lines() {
        let [id, order, expected] = row.split('\t').collect::<Vec<_>>()[..] else {
            panic!("invalid fixture row: {row}");
        };
        let input = std::fs::read_to_string(format!("{DIR}{id}-{order}.mol")).unwrap();
        let (mol, _) = if order.ends_with("-v3000") {
            parse_mol_v3000(&input).unwrap()
        } else {
            parse_mol(&input).unwrap()
        };
        assert_eq!(canonical_smiles(&mol), expected, "{id} {order}");
    }
}

#[test]
fn explicitly_unspecified_double_bond_does_not_gain_coupled_stereo() {
    let input = std::fs::read_to_string(format!("{DIR}VS246-orig.mol")).unwrap();
    let mut lines: Vec<String> = input.lines().map(str::to_owned).collect();
    let atoms: usize = lines[3][0..3].trim().parse().unwrap();
    let bonds: usize = lines[3][3..6].trim().parse().unwrap();
    let line = (4 + atoms..4 + atoms + bonds)
        .find(|&i| lines[i][6..9].trim() == "2")
        .expect("fixture has a double bond");
    lines[line].replace_range(9..12, "  3");
    let (mol, _) = parse_mol(&(lines.join("\n") + "\n")).unwrap();
    assert!(
        mol.bonds()
            .any(|(bond, _)| mol.bond_stereo_is_unspecified(bond))
    );
    let output = canonical_smiles(&mol);
    assert!(!output.contains('/') && !output.contains('\\'), "{output}");
    assert!(!output.contains('@'), "{output}");
}

#[test]
fn symmetric_ring_3d_does_not_gain_stereo() {
    for name in ["symmetric-0", "symmetric-1"] {
        let input = std::fs::read_to_string(format!("{DIR}{name}.mol")).unwrap();
        let (mol, _) = parse_mol(&input).unwrap();
        let output = canonical_smiles(&mol);
        assert!(
            !output.contains('/') && !output.contains('\\'),
            "{name}: {output}"
        );
        assert!(!output.contains('@'), "{name}: {output}");
    }
}

#[test]
fn acyclic_ligands_respect_remote_stereo_and_identical_substituents() {
    for (name, expected) in [
        ("same", "F[C@@H](CC(C)(C[C@@H](Cl)F)O)Cl"),
        ("opposite", "F[C@@H](C[C@](C)(C[C@H](Cl)F)O)Cl"),
    ] {
        let input = std::fs::read_to_string(format!("{DIR}acyclic-{name}.mol")).unwrap();
        let (mol, _) = parse_mol(&input).unwrap();
        assert_eq!(canonical_smiles(&mol), expected, "{name}");
    }
}

#[test]
fn isotopically_distinct_terminal_ligands_remain_stereogenic() {
    for (name, expected) in [
        ("isotope-methyl", "[C@@H](C)([13CH3])O"),
        ("isotope-fluoro", "[18F][C@@](Br)(Cl)F"),
    ] {
        let input = std::fs::read_to_string(format!("{DIR}{name}.mol")).unwrap();
        let (mol, _) = parse_mol(&input).unwrap();
        assert_eq!(canonical_smiles(&mol), expected, "{name}");
    }
}

#[test]
fn explicitly_wavy_bond_blocks_provisional_recovery() {
    let input = std::fs::read_to_string(format!("{DIR}VS246-orig.mol")).unwrap();
    let mut lines: Vec<String> = input.lines().map(str::to_owned).collect();
    let atoms: usize = lines[3][0..3].trim().parse().unwrap();
    let bonds: usize = lines[3][3..6].trim().parse().unwrap();
    let line = (4 + atoms..4 + atoms + bonds)
        .find(|&i| lines[i][6..9].trim() == "1")
        .expect("fixture has a single bond");
    lines[line].replace_range(9..12, "  4");
    let (mol, _) = parse_mol(&(lines.join("\n") + "\n")).unwrap();
    assert!(
        mol.bonds()
            .any(|(bond, _)| mol.bond_stereo_is_unspecified(bond))
    );
    let output = canonical_smiles(&mol);
    assert!(!output.contains('/') && !output.contains('\\'), "{output}");
    assert!(!output.contains('@'), "{output}");
}

#[test]
fn explicit_hydrogens_do_not_override_unknown_double_bond() {
    let input = std::fs::read_to_string(format!("{DIR}VS246-orig-explicit.mol")).unwrap();
    assert!(input.contains("  2  3  2  0"));
    let input = input.replacen("  2  3  2  0", "  2  3  2  3", 1);
    let (mol, _) = parse_mol(&input).unwrap();
    assert!(
        mol.bonds()
            .any(|(bond, _)| mol.bond_stereo_is_unspecified(bond))
    );
    let output = canonical_smiles(&mol);
    assert!(!output.contains('/') && !output.contains('\\'), "{output}");
    assert!(!output.contains('@'), "{output}");
}

#[test]
fn explicitly_unknown_v3000_double_bond_blocks_recovery() {
    let input = std::fs::read_to_string(format!("{DIR}VS246-orig-v3000.mol")).unwrap();
    assert!(input.contains("M  V30 2 2 2 3\n"));
    let input = input.replacen("M  V30 2 2 2 3\n", "M  V30 2 2 2 3 CFG=2\n", 1);
    let (mol, _) = parse_mol_v3000(&input).unwrap();
    assert!(
        mol.bonds()
            .any(|(bond, _)| mol.bond_stereo_is_unspecified(bond))
    );
    let output = canonical_smiles(&mol);
    assert!(!output.contains('/') && !output.contains('\\'), "{output}");
    assert!(!output.contains('@'), "{output}");
}

#[test]
fn symmetric_cages_and_spiro_rings_preserve_graded_baseline() {
    let table = std::fs::read_to_string(format!("{DIR}ring-controls.tsv")).unwrap();
    for row in table.lines() {
        let (number, expected) = row.split_once('\t').unwrap();
        let input = std::fs::read_to_string(format!("{DIR}ring-control-{number}.mol")).unwrap();
        let (mol, _) = parse_mol(&input).unwrap();
        assert_eq!(canonical_smiles(&mol), expected, "ring-control-{number}");
    }
}

#[test]
fn unresolved_cage_candidates_do_not_gain_false_stereo() {
    // This PDB-derived ligand has two tentative ring centres that accurate
    // CIP does not resolve. Retain the other stereocentres while abstaining
    // on these candidates, even if their ranking requires deeper symmetry.
    let input = std::fs::read_to_string(format!("{DIR}hard-symmetry-11gv.mol")).unwrap();
    let (mol, _) = parse_mol(&input).unwrap();
    assert_eq!(
        canonical_smiles(&mol),
        "N1(C)C(C=CN=C1NC5=NNC(=C5)[C@H]4CC[C@H](C4)OC(=O)NC23CC(C3)C2)=O"
    );
}

// Spiro (VS291) and ring-fusion (VS289) centres that RDKit does not list as
// potential stereocentres but that have a true R or S label.
#[test]
fn ring_only_3d_centres_follow_geometry_in_every_layout() {
    for (name, tag) in [
        ("VS289-orig", "C=3[C@@]2([H])"),
        ("VS289-perm", "C=3[C@@]2([H])"),
        ("VS289-orig-v3000", "C=3[C@@]2([H])"),
        ("VS289-mirror", "C=3[C@]2([H])"),
        ("VS291-orig", "O[C@@]2("),
        ("VS291-perm", "O[C@@]2("),
        ("VS291-orig-v3000", "O[C@@]2("),
        ("VS291-mirror", "O[C@]2("),
    ] {
        let input = std::fs::read_to_string(format!("{DIR}{name}.mol")).unwrap();
        let (mol, _) = if name.ends_with("-v3000") {
            parse_mol_v3000(&input).unwrap()
        } else {
            parse_mol(&input).unwrap()
        };
        let output = canonical_smiles(&mol);
        assert!(output.contains(tag), "{name}: {output}");
        assert_eq!(
            output.matches('@').count(),
            tag.matches('@').count(),
            "{name}: {output}"
        );
    }
}

#[test]
fn symmetric_spiro_and_cage_3d_does_not_gain_stereo() {
    // spiro[4.4]nonane, adamantane, cubane, a propellane, spiro[5.5]undecane
    for index in 0..5 {
        let input = std::fs::read_to_string(format!("{DIR}ring-symmetric-{index}.mol")).unwrap();
        let (mol, _) = parse_mol(&input).unwrap();
        let output = canonical_smiles(&mol);
        assert!(!output.contains('@'), "ring-symmetric-{index}: {output}");
    }
}
