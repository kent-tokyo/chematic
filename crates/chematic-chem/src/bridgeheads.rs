//! Bridgehead atoms with RDKit's unified definition (RDKit's
//! `MolOps::findBridgeheads` / `findBridgeheadAtoms`, merged into RDKit
//! master for the release after 2026.09; `CalcNumBridgeheadAtoms` version
//! 3.0.0):
//!
//! > A bridgehead is defined by two smallest rings that share at least two
//! > bonds and two bridgehead atoms that are members of those rings and
//! > which each have at least three ring bonds from the shared rings.
//!
//! For each pair of rings sharing two or more bonds, the candidate atoms are
//! the ends of the shared bonds that lie in both rings and have at least
//! three bonds in the union of the two rings. The pair is a bridgehead when
//! there are exactly two such atoms. Cubane has none: its face pairs share
//! one bond, its opposite faces none.
//!
//! Rings are the molecule's relevant cycles (RDKit 2026.09's symmetrized
//! ring list), or its symmetrized SSSR when there are more than
//! [`MAX_RELEVANT_CYCLES`]. RDKit notes the atom set is the same over the
//! plain SSSR.
//!
//! [`crate::num_bridgehead_atoms`] keeps the definition RDKit 2026.09 and
//! earlier use (descriptor version 2.0.0).

use chematic_core::{AtomIdx, BondIdx, Molecule};

/// Above this many relevant cycles the symmetrized SSSR is used instead.
pub const MAX_RELEVANT_CYCLES: usize = 100_000;

/// One bridgehead: two atoms and the two rings (atom lists, in ring order)
/// that they bridge. `atom1 < atom2`.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Bridgehead {
    pub atom1: AtomIdx,
    pub atom2: AtomIdx,
    pub ring1: Vec<AtomIdx>,
    pub ring2: Vec<AtomIdx>,
}

fn ring_list(mol: &Molecule, max_cycles: usize) -> Vec<Vec<AtomIdx>> {
    chematic_perception::relevant_cycles(mol, max_cycles).unwrap_or_else(|_| {
        chematic_perception::find_symmetrized_sssr(mol)
            .rings()
            .to_vec()
    })
}

/// Every bridgehead of `mol`, ordered by ring pair (ring list order).
/// `only_with_atoms`, when not empty, keeps the bridgeheads with at least one
/// of those atoms (RDKit's `onlyWithAtoms`).
pub fn find_bridgeheads(mol: &Molecule, only_with_atoms: &[AtomIdx]) -> Vec<Bridgehead> {
    bridgeheads_in(mol, &ring_list(mol, MAX_RELEVANT_CYCLES), only_with_atoms)
}

fn bridgeheads_in(
    mol: &Molecule,
    rings: &[Vec<AtomIdx>],
    only_with_atoms: &[AtomIdx],
) -> Vec<Bridgehead> {
    let bond_rings: Vec<Vec<BondIdx>> = rings
        .iter()
        .map(|ring| {
            let n = ring.len();
            let mut bonds: Vec<BondIdx> = (0..n)
                .filter_map(|i| mol.bond_between(ring[i], ring[(i + 1) % n]).map(|(b, _)| b))
                .collect();
            bonds.sort_unstable_by_key(|b| b.0);
            bonds
        })
        .collect();
    let use_ring: Vec<bool> = rings
        .iter()
        .map(|ring| only_with_atoms.is_empty() || ring.iter().any(|a| only_with_atoms.contains(a)))
        .collect();
    let mut out = Vec::new();
    for i in 0..rings.len() {
        if !use_ring[i] {
            continue;
        }
        for j in (i + 1)..rings.len() {
            if !use_ring[j] {
                continue;
            }
            let shared: Vec<BondIdx> = bond_rings[i]
                .iter()
                .copied()
                .filter(|b| bond_rings[j].binary_search_by_key(&b.0, |x| x.0).is_ok())
                .collect();
            if shared.len() < 2 {
                continue;
            }
            let in_pair = |b: BondIdx| {
                bond_rings[i].binary_search_by_key(&b.0, |x| x.0).is_ok()
                    || bond_rings[j].binary_search_by_key(&b.0, |x| x.0).is_ok()
            };
            let mut common: Vec<AtomIdx> = Vec::new();
            for &b in &shared {
                let bond = mol.bond(b);
                for a in [bond.atom1, bond.atom2] {
                    if common.contains(&a) || !rings[i].contains(&a) || !rings[j].contains(&a) {
                        continue;
                    }
                    let pair_bonds = mol.neighbors(a).filter(|&(_, bi)| in_pair(bi)).count();
                    if pair_bonds >= 3 {
                        common.push(a);
                    }
                }
            }
            if common.len() != 2 {
                continue;
            }
            common.sort_unstable_by_key(|a| a.0);
            let (atom1, atom2) = (common[0], common[1]);
            if !only_with_atoms.is_empty()
                && !only_with_atoms.contains(&atom1)
                && !only_with_atoms.contains(&atom2)
            {
                continue;
            }
            out.push(Bridgehead {
                atom1,
                atom2,
                ring1: rings[i].clone(),
                ring2: rings[j].clone(),
            });
        }
    }
    out
}

/// The bridgehead atoms of `mol`, sorted (RDKit's `findBridgeheadAtoms`).
pub fn bridgehead_atoms(mol: &Molecule) -> Vec<AtomIdx> {
    let mut atoms: Vec<AtomIdx> = find_bridgeheads(mol, &[])
        .into_iter()
        .flat_map(|b| [b.atom1, b.atom2])
        .collect();
    atoms.sort_unstable_by_key(|a| a.0);
    atoms.dedup();
    atoms
}

/// Number of bridgehead atoms under RDKit's unified definition
/// (`CalcNumBridgeheadAtoms` 3.0.0, the RDKit release after 2026.09).
pub fn num_bridgehead_atoms_v3(mol: &Molecule) -> usize {
    bridgehead_atoms(mol).len()
}

#[cfg(test)]
mod tests {
    use super::*;

    fn atoms(smiles: &str) -> Vec<u32> {
        let mol = chematic_smiles::parse(smiles).unwrap();
        bridgehead_atoms(&mol).into_iter().map(|a| a.0).collect()
    }

    fn pairs(smiles: &str) -> Vec<(u32, u32, Vec<u32>, Vec<u32>)> {
        let mol = chematic_smiles::parse(smiles).unwrap();
        let sorted = |r: &[AtomIdx]| {
            let mut v: Vec<u32> = r.iter().map(|a| a.0).collect();
            v.sort_unstable();
            v
        };
        let mut out: Vec<_> = find_bridgeheads(&mol, &[])
            .iter()
            .map(|b| {
                let (r1, r2) = (sorted(&b.ring1), sorted(&b.ring2));
                let (r1, r2) = if r1 <= r2 { (r1, r2) } else { (r2, r1) };
                (b.atom1.0, b.atom2.0, r1, r2)
            })
            .collect();
        out.sort();
        out
    }

    // Expected values from RDKit's catch_bridgeheads.cpp (ring atom lists
    // compared as sets).
    #[test]
    fn rdkit_bridgehead_cases() {
        let norbornane = vec![(2, 5, vec![0, 1, 2, 5, 6], vec![2, 3, 4, 5, 6])];
        assert_eq!(pairs("C1CC2CCC1C2"), norbornane);
        assert_eq!(pairs("C1CC23CCC14C2.C3.C4"), norbornane);
        assert_eq!(pairs("C1CC2CCC1C23CCC3"), norbornane);
        assert_eq!(
            pairs("C12(C3CCC1CC3)C1CCC2CC1"),
            vec![
                (1, 4, vec![0, 1, 2, 3, 4], vec![0, 1, 4, 5, 6]),
                (7, 10, vec![0, 7, 8, 9, 10], vec![0, 7, 10, 11, 12]),
            ]
        );
        assert!(pairs("C12C3C4C1C5C2C3C45").is_empty());
        assert_eq!(pairs("C1C3CC2CC(CC1C2)C3").len(), 6);
        let adamantane_pairs: Vec<(u32, u32)> = pairs("C1C3CC2CC(CC1C2)C3")
            .into_iter()
            .map(|p| (p.0, p.1))
            .collect();
        assert_eq!(
            adamantane_pairs,
            vec![(1, 3), (1, 5), (1, 7), (3, 5), (3, 7), (5, 7)]
        );
    }

    #[test]
    fn rdkit_bridgehead_atom_cases() {
        assert_eq!(atoms("C1CC2CCC1C2"), vec![2, 5]);
        assert_eq!(atoms("C1C3CC2CC(CC1C2)C3"), vec![1, 3, 5, 7]);
        assert_eq!(atoms("C1CC2CCC1C23CCC3"), vec![2, 5]);
        assert_eq!(atoms("C1CC2CCC1CC2"), vec![2, 5]);
        // Fused and spiro systems have none.
        assert!(atoms("c1ccc2ccccc2c1").is_empty());
        assert!(atoms("C1CCC2(CC1)CCCC2").is_empty());
        let mol = chematic_smiles::parse("C1CC2CCC1C2").unwrap();
        assert_eq!(num_bridgehead_atoms_v3(&mol), 2);
    }

    #[test]
    fn symmetrized_sssr_fallback_finds_the_same_bridgeheads() {
        let adamantane = chematic_smiles::parse("C1C3CC2CC(CC1C2)C3").unwrap();
        let capped = bridgeheads_in(&adamantane, &ring_list(&adamantane, 0), &[]);
        assert_eq!(capped.len(), find_bridgeheads(&adamantane, &[]).len());
    }

    #[test]
    fn only_with_atoms_keeps_bridgeheads_touching_them() {
        let mol = chematic_smiles::parse("C1C3CC2CC(CC1C2)C3").unwrap();
        let found = find_bridgeheads(&mol, &[AtomIdx(1), AtomIdx(5)]);
        assert_eq!(found.len(), 5);
        for b in found {
            assert!([1, 5].contains(&b.atom1.0) || [1, 5].contains(&b.atom2.0));
        }
    }
}
