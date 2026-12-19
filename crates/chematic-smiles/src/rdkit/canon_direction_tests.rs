use super::*;

#[test]
fn directed_side_counts_require_a_reference_and_keep_both_bonds() {
    let molecule = crate::parse("F/C(Cl)=C(/Br)I").unwrap();
    let mut mol = super::super::parse::from_chematic(&molecule).unwrap();
    let double = mol
        .bonds
        .iter()
        .position(|b| b.bt == BondType::Double)
        .unwrap();
    let center = mol.bonds[double].begin;
    let bonds: Vec<_> = mol.atom_bonds[center]
        .iter()
        .copied()
        .filter(|&b| b != double)
        .collect();
    let first = Side {
        bond: bonds[0],
        flipped: false,
    };
    let second = Side {
        bond: bonds[1],
        flipped: false,
    };
    mol.bonds[first.bond].dir = BondDir::EndUpRight;
    mol.bonds[second.bond].dir = BondDir::EndDownRight;
    let state = || DirState {
        bond_dir_counts: vec![0; mol.bonds.len()],
        atom_dir_counts: vec![0; mol.atoms.len()],
        bond_visit: vec![0; mol.bonds.len()],
        atom_visit: vec![0; mol.atoms.len()],
        ring_closure: vec![false; mol.bonds.len()],
    };
    let mut missing = state();
    assert!(count_directed_side(&mut mol.clone(), &mut missing, center, first, None).is_err());
    let mut copied = state();
    copied.bond_dir_counts[second.bond] = 1;
    let chosen =
        count_directed_side(&mut mol.clone(), &mut copied, center, first, Some(second)).unwrap();
    assert_eq!(chosen.bond, second.bond);
    assert_eq!(copied.bond_dir_counts[first.bond], 1);
    assert_eq!(copied.atom_dir_counts[center], 2);
    let mut existing = state();
    existing.bond_dir_counts[first.bond] = 1;
    existing.bond_dir_counts[second.bond] = 1;
    let chosen =
        count_directed_side(&mut mol.clone(), &mut existing, center, first, Some(second)).unwrap();
    assert_eq!(chosen.bond, first.bond);
    assert_eq!(existing.bond_dir_counts[second.bond], 2);
    assert_eq!(existing.atom_dir_counts[center], 2);
    for (first_count, second_count) in [(0, 1), (1, 0), (1, 1)] {
        let mut counts = state();
        counts.bond_dir_counts[first.bond] = first_count;
        counts.bond_dir_counts[second.bond] = second_count;
        let _consistent =
            count_side_with_both_set(&mut mol.clone(), &mut counts, center, first, Some(second));
        assert_eq!(counts.bond_dir_counts[first.bond], first_count + 1);
        assert_eq!(counts.bond_dir_counts[second.bond], second_count + 1);
        assert_eq!(counts.atom_dir_counts[center], 2);
    }
}
