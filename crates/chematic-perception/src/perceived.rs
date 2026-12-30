//! Aromaticity for inputs that were written without it.
//!
//! A Mol block or a Kekulé SMILES (`C1=CC=CC=C1`) carries alternating double
//! bonds instead of aromatic flags. Fingerprints and MCS read the flags, so
//! they start from [`with_perceived_aromaticity`].

use std::borrow::Cow;

use chematic_core::{AtomIdx, BondOrder, DerivedSlot, Molecule};

use crate::aromaticity::finish_molecule_with_flags;
use crate::rdkit_parity::apply_aromaticity_rdkit_parity_shared;

/// `mol` with the aromatic atoms and bonds RDKit's model perceives, in
/// addition to those already flagged. Atom and bond indices, charges and
/// hydrogen counts are unchanged.
///
/// Flags are only added, never removed: a molecule read from a SMILES whose
/// aromatic rings are all written as aromatic is returned as it is. So is
/// one that RDKit's model cannot perceive. The result is borrowed: the flagged
/// copy is kept with `mol`, so later calls, and what they derive from it, are
/// not computed again.
pub fn with_perceived_aromaticity(mol: &Molecule) -> Cow<'_, Molecule> {
    if !may_have_kekule_ring(mol) {
        return Cow::Borrowed(mol);
    }
    let flagged = mol.derived_ref(DerivedSlot::PerceivedAromatic, || flag_kekule_rings(mol));
    Cow::Borrowed(flagged.as_ref().unwrap_or(mol))
}

/// `mol` with the flags RDKit's model adds; `None` when it adds none.
fn flag_kekule_rings(mol: &Molecule) -> Option<Molecule> {
    let view = apply_aromaticity_rdkit_parity_shared(mol);
    let view = view.as_ref().as_ref().ok()?;
    if view.atom_count() != mol.atom_count() || view.bond_count() != mol.bond_count() {
        return None;
    }
    let mut added = false;
    let atoms: Vec<bool> = mol
        .atoms()
        .map(|(idx, atom)| {
            added |= !atom.aromatic && view.atom(idx).aromatic;
            atom.aromatic || view.atom(idx).aromatic
        })
        .collect();
    let bonds: Vec<BondOrder> = mol
        .bonds()
        .map(|(idx, bond)| {
            let perceived = view.bond(idx).order == BondOrder::Aromatic;
            added |= perceived && bond.order != BondOrder::Aromatic;
            if perceived {
                BondOrder::Aromatic
            } else {
                bond.order
            }
        })
        .collect();
    added.then(|| finish_molecule_with_flags(mol, &atoms, &bonds))
}

/// Whether some ring could be an aromatic ring that is not flagged: a double
/// bond left after repeatedly removing the atoms with fewer than two bonds to
/// other atoms that can take part in an aromatic ring. Saves the full
/// perception for molecules without one.
fn may_have_kekule_ring(mol: &Molecule) -> bool {
    let unflagged_double = |order| order == BondOrder::Double;
    if !mol.bonds().any(|(_, bond)| {
        unflagged_double(bond.order) && mol.degree(bond.atom1) > 1 && mol.degree(bond.atom2) > 1
    }) {
        return false;
    }
    // A saturated carbon cannot; every other atom might.
    let mut eligible: Vec<bool> = mol
        .atoms()
        .map(|(idx, atom)| {
            atom.element.atomic_number() != 6
                || atom.aromatic
                || atom.charge != 0
                || mol.neighbors(idx).any(|(_, bond)| {
                    !matches!(
                        mol.bond(bond).order,
                        BondOrder::Single | BondOrder::Up | BondOrder::Down
                    )
                })
        })
        .collect();
    let mut links: Vec<usize> = (0..mol.atom_count())
        .map(|i| {
            mol.neighbors(AtomIdx(i as u32))
                .filter(|(other, _)| eligible[other.0 as usize])
                .count()
        })
        .collect();
    let mut queue: Vec<usize> = (0..mol.atom_count())
        .filter(|&i| eligible[i] && links[i] < 2)
        .collect();
    while let Some(i) = queue.pop() {
        if !std::mem::replace(&mut eligible[i], false) {
            continue;
        }
        for (other, _) in mol.neighbors(AtomIdx(i as u32)) {
            let other = other.0 as usize;
            links[other] = links[other].saturating_sub(1);
            if eligible[other] && links[other] < 2 {
                queue.push(other);
            }
        }
    }
    mol.bonds().any(|(_, bond)| {
        unflagged_double(bond.order)
            && eligible[bond.atom1.0 as usize]
            && eligible[bond.atom2.0 as usize]
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use chematic_smiles::parse;

    fn aromatic_atoms(smiles: &str) -> usize {
        let mol = parse(smiles).unwrap();
        let perceived = with_perceived_aromaticity(&mol);
        perceived.atoms().filter(|(_, a)| a.aromatic).count()
    }

    #[test]
    fn kekule_rings_become_aromatic() {
        assert_eq!(aromatic_atoms("C1=CC=CC=C1"), 6);
        assert_eq!(aromatic_atoms("C1=CNC=C1"), 5);
        assert_eq!(aromatic_atoms("O=C1C=CC=CN1"), 6);
        // One ring flagged, the other not.
        assert_eq!(aromatic_atoms("c1ccccc1C1=CC=CC=C1"), 12);
    }

    #[test]
    fn hydrogens_and_charges_are_kept() {
        for smiles in ["C1=CNC=C1", "C1=CC=C(C=C1)N(=O)=O"] {
            let mol = parse(smiles).unwrap();
            let perceived = with_perceived_aromaticity(&mol);
            for (idx, atom) in mol.atoms() {
                assert_eq!(
                    chematic_core::implicit_hcount(&mol, idx),
                    chematic_core::implicit_hcount(&perceived, idx)
                );
                assert_eq!(atom.charge, perceived.atom(idx).charge);
            }
        }
    }

    #[test]
    fn the_flagged_copy_is_kept_until_the_molecule_changes() {
        let mut mol = parse("C1=CC=CC=C1").unwrap();
        let first: *const Molecule = &*with_perceived_aromaticity(&mol);
        assert!(std::ptr::eq(first, &*with_perceived_aromaticity(&mol)));
        mol.set_tag(AtomIdx(0), Some(3));
        let tagged = with_perceived_aromaticity(&mol);
        assert_eq!(tagged.atom_tag(AtomIdx(0)).map(|tag| tag.get()), Some(3));
    }

    #[test]
    fn nothing_to_add_borrows_the_input() {
        for smiles in [
            "c1ccccc1",
            "C1=CCCCC1",
            "CC=CC",
            "O=C1C=CC(=O)C=C1",
            "c1cc[nH]c1",
        ] {
            let mol = parse(smiles).unwrap();
            assert!(
                std::ptr::eq(&*with_perceived_aromaticity(&mol), &mol),
                "{smiles}"
            );
        }
    }
}
