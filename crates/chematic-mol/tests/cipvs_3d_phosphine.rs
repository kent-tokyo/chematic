//! Tri-coordinate phosphorus stereochemistry from pinned CIPVS 3D inputs.
use chematic_mol::{parse_mol, parse_mol_v3000, parse_mol2, write_mol2};
use chematic_smiles::canonical_smiles;

#[test]
fn vs138_phosphine_configuration_survives_atom_order_and_reflection() {
    // Both spellings were checked with the toolkit-independent CIPVS referee.
    let expected = "C=1C=C(C=CC=1)[P@](C)CCC";
    let mirror = "C=1C=C(C=CC=1)[P@@](C)CCC";
    assert_ne!(expected, mirror);
    for input in [
        include_str!("fixtures/cipvs-3d-alkene/VS138-orig.3d.mol"),
        include_str!("fixtures/cipvs-3d-alkene/VS138-perm.3d.mol"),
    ] {
        assert_eq!(canonical_smiles(&parse_mol(input).unwrap().0), expected);
        let mut lines: Vec<String> = input.lines().map(str::to_owned).collect();
        let count: usize = lines[3][0..3].trim().parse().unwrap();
        for line in &mut lines[4..4 + count] {
            let z: f64 = line[20..30].trim().parse().unwrap();
            line.replace_range(20..30, &format!("{:10.4}", -z));
        }
        assert_eq!(
            canonical_smiles(&parse_mol(&(lines.join("\n") + "\n")).unwrap().0),
            mirror
        );
        for line in &mut lines[4..4 + count] {
            line.replace_range(20..30, &format!("{:10.4}", 0.0));
        }
        let (flat, _) = parse_mol(&(lines.join("\n") + "\n")).unwrap();
        let phosphorus = flat
            .atoms()
            .find(|(_, atom)| atom.element == chematic_core::Element::P)
            .unwrap()
            .1;
        assert!(!phosphorus.chirality.is_tetrahedral());
    }
    for input in [
        include_str!("fixtures/cipvs-3d-alkene/VS138-orig.3d.v3000"),
        include_str!("fixtures/cipvs-3d-alkene/VS138-perm.3d.v3000"),
    ] {
        assert_eq!(
            canonical_smiles(&parse_mol_v3000(input).unwrap().0),
            expected
        );
    }
}

#[test]
fn phosphine_configuration_survives_a_3d_mol2_round_trip() {
    for input in [
        include_str!("fixtures/cipvs-3d-alkene/VS138-orig.3d.mol"),
        include_str!("fixtures/cipvs-3d-alkene/VS138-perm.3d.mol"),
    ] {
        let (mol, _) = parse_mol(input).unwrap();
        let lines: Vec<_> = input.lines().collect();
        let count: usize = lines[3][0..3].trim().parse().unwrap();
        let coords: Vec<_> = lines[4..4 + count]
            .iter()
            .map(|line| {
                (
                    line[0..10].trim().parse().unwrap(),
                    line[10..20].trim().parse().unwrap(),
                    line[20..30].trim().parse().unwrap(),
                )
            })
            .collect();
        let (reread, _) = parse_mol2(&write_mol2(&mol, &coords)).unwrap();
        assert_eq!(canonical_smiles(&reread), canonical_smiles(&mol));
    }
}
