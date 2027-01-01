//! `remove_bonds` equals `remove_bond` from the highest index down.

use chematic_core::{Atom, BondIdx, BondOrder, Element, Molecule, MoleculeBuilder};

fn chain(n: usize) -> Molecule {
    let mut builder = MoleculeBuilder::new();
    let atoms: Vec<_> = (0..n)
        .map(|_| builder.add_atom(Atom::new(Element::C)))
        .collect();
    for (i, pair) in atoms.windows(2).enumerate() {
        let order = [BondOrder::Single, BondOrder::Up, BondOrder::Double][i % 3];
        builder.add_bond(pair[0], pair[1], order).unwrap();
    }
    let mut mol = builder.build();
    for i in (0..n as u32 - 1).step_by(5) {
        mol.set_bond_stereo_unspecified(BondIdx(i));
    }
    mol
}

#[test]
fn bulk_removal_matches_one_at_a_time() {
    let mol = chain(40);
    let mut seed = 7u64;
    for _ in 0..200 {
        let mut cuts = Vec::new();
        for i in 0..45u32 {
            seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
            if seed >> 62 == 0 {
                cuts.push(BondIdx(i)); // includes indices out of range
            }
        }
        let mut one_by_one = mol.clone();
        for &cut in cuts.iter().rev() {
            one_by_one.remove_bond(cut);
        }
        let mut bulk = mol.clone();
        cuts.extend_from_within(..cuts.len().min(2)); // repeats are ignored
        bulk.remove_bonds(&cuts);
        assert_eq!(bulk.bond_count(), one_by_one.bond_count());
        for (idx, bond) in bulk.bonds() {
            let other = one_by_one.bond(idx);
            assert_eq!(
                (bond.atom1, bond.atom2, bond.order),
                (other.atom1, other.atom2, other.order)
            );
            assert_eq!(
                bulk.bond_stereo_is_unspecified(idx),
                one_by_one.bond_stereo_is_unspecified(idx)
            );
        }
        for (atom, _) in bulk.atoms() {
            assert_eq!(
                bulk.neighbors(atom).collect::<Vec<_>>(),
                one_by_one.neighbors(atom).collect::<Vec<_>>()
            );
        }
    }
}
