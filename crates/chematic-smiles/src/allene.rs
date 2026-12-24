use std::collections::HashMap;

use chematic_core::{
    AtomIdx, BondIdx, BondOrder, Chirality, Molecule, STEREO_H_SENTINEL, implicit_hcount,
};

/// The position of an opening ring digit before its bond can be created.
pub(crate) struct RingOpening {
    pub bond: BondIdx,
    pub atom: AtomIdx,
    pub before_bond: u32,
    pub slot: u32,
}

/// One side of an allene/cumulene axis.
#[derive(Debug, Clone, Copy)]
pub(crate) struct AlleneArm {
    pub terminal: AtomIdx,
    pub axis_neighbor: AtomIdx,
}

/// Follow both double-bond arms from `center` to their terminal atoms.
///
/// `axis_order` is the order in which the two bonds at the tagged center were
/// encountered or will be written.  Equal arm lengths are required by the
/// OpenSMILES allene class.  Cycles and non-double axis bonds are rejected.
pub(crate) fn allene_arms(
    mol: &Molecule,
    center: AtomIdx,
    axis_order: &[u32],
) -> Option<[AlleneArm; 2]> {
    let mut first_steps = Vec::with_capacity(2);
    for &raw in axis_order {
        let atom = AtomIdx(raw);
        if mol
            .neighbors(center)
            .any(|(neighbor, bond)| neighbor == atom && mol.bond(bond).order == BondOrder::Double)
            && !first_steps.contains(&atom)
        {
            first_steps.push(atom);
        }
    }
    if first_steps.len() != 2 || mol.degree(center) != 2 {
        return None;
    }

    let mut lengths = [0usize; 2];
    let mut arms = [
        AlleneArm {
            terminal: center,
            axis_neighbor: center,
        },
        AlleneArm {
            terminal: center,
            axis_neighbor: center,
        },
    ];
    for (slot, &first) in first_steps.iter().enumerate() {
        let mut previous = center;
        let mut current = first;
        let mut length = 1usize;
        let mut seen = vec![false; mol.atom_count()];
        seen[center.0 as usize] = true;
        while mol.degree(current) == 2 {
            let mut next = None;
            for (neighbor, bond) in mol.neighbors(current) {
                if neighbor != previous && mol.bond(bond).order == BondOrder::Double {
                    next = Some(neighbor);
                    break;
                }
            }
            let Some(next_atom) = next else { break };
            if seen[next_atom.0 as usize] {
                return None;
            }
            seen[current.0 as usize] = true;
            previous = current;
            current = next_atom;
            length += 1;
        }
        if !(2..=3).contains(&mol.degree(current)) {
            return None;
        }
        for (neighbor, bond) in mol.neighbors(current) {
            if neighbor != previous
                && !matches!(
                    mol.bond(bond).order,
                    BondOrder::Single | BondOrder::Up | BondOrder::Down
                )
            {
                return None;
            }
        }
        lengths[slot] = length;
        arms[slot] = AlleneArm {
            terminal: current,
            axis_neighbor: previous,
        };
    }
    (lengths[0] == lengths[1]).then_some(arms)
}

/// Whether the allene tag on `center` distinguishes nothing: one end carries
/// two ligands that a symmetry of the molecule exchanges, and no other stereo
/// element sits on them or next to them.  `FC(F)=[C@]=C(Br)C` is one such
/// molecule.  Two coupled axes through one ring (their relative configuration
/// matters) are not: each sees the other's tag.
pub(crate) fn mark_is_meaningless(mol: &Molecule, center: AtomIdx) -> bool {
    let neighbors: Vec<u32> = mol.neighbors(center).map(|(n, _)| n.0).collect();
    let Some(arms) = allene_arms(mol, center, &neighbors) else {
        return false;
    };
    let symmetry = std::cell::OnceCell::new();
    arms.iter().any(|arm| {
        let ligands: Vec<AtomIdx> = mol
            .neighbors(arm.terminal)
            .map(|(n, _)| n)
            .filter(|&n| n != arm.axis_neighbor)
            .collect();
        let &[a, b] = ligands.as_slice() else {
            return false;
        };
        !stereo_beyond(mol, center, arm.terminal, &ligands)
            && symmetry
                .get_or_init(|| crate::canonical_automorphism::MoleculeSymmetry::new(mol))
                .maps_atoms(&[(a, b), (b, a), (arm.terminal, arm.terminal)])
    })
}

/// Any tag other than `center`'s, or a directional bond, on the atoms reachable
/// from `starts` without passing through `terminal`, or next to one of them.
fn stereo_beyond(mol: &Molecule, center: AtomIdx, terminal: AtomIdx, starts: &[AtomIdx]) -> bool {
    let mut seen = vec![false; mol.atom_count()];
    seen[terminal.0 as usize] = true;
    let mut stack = starts.to_vec();
    while let Some(atom) = stack.pop() {
        if std::mem::replace(&mut seen[atom.0 as usize], true) {
            continue;
        }
        if atom != center && mol.atom(atom).chirality != Chirality::None {
            return true;
        }
        for (next, bond) in mol.neighbors(atom) {
            if matches!(mol.bond(bond).order, BondOrder::Up | BondOrder::Down)
                || (next != center && mol.atom(next).chirality != Chirality::None)
            {
                return true;
            }
            stack.push(next);
        }
    }
    false
}

/// Normalize parsed central allene tags into their four virtual terminal
/// ligands, in the order their terminals encountered them in the SMILES.
pub(crate) fn normalize_allene_stereo(
    molecule: &mut Molecule,
    tagged_atoms: &[AtomIdx],
    fragment_starts: &[AtomIdx],
    ring_openings: &[RingOpening],
) {
    // Ordinary tetrahedral stereocentres are common; actual allene/cumulene
    // centres are not. Select the only possible central geometry before doing
    // the component walk needed to reconstruct terminal parse order. This
    // keeps allene support off the hot path for ordinary chiral SMILES.
    let candidates: Vec<_> = tagged_atoms
        .iter()
        .copied()
        .filter(|&atom| {
            molecule.atom(atom).chirality.is_tetrahedral()
                && molecule.degree(atom) == 2
                && molecule
                    .neighbors(atom)
                    .filter(|(_, bond)| molecule.bond(*bond).order == BondOrder::Double)
                    .count()
                    == 2
        })
        .collect();
    if candidates.is_empty() {
        return;
    }
    let opening_by_bond: HashMap<_, _> = ring_openings
        .iter()
        .map(|opening| (opening.bond, opening))
        .collect();

    for center in candidates {
        let stored = molecule.atom(center).chirality;
        let direct = molecule
            .stereo_neighbor_order(center)
            .map(<[u32]>::to_vec)
            .unwrap_or_else(|| molecule.neighbors(center).map(|(n, _)| n.0).collect());
        let arms = allene_arms(molecule, center, &direct);
        let Some(arms) = arms else {
            // Valid class on incompatible geometry is cleaned; malformed class
            // numbers are rejected earlier by the token parser.
            molecule.set_chirality(center, Chirality::None);
            continue;
        };

        let mut virtual_order = Vec::with_capacity(6);
        for arm in arms {
            let mut incident: Vec<_> = molecule.neighbors(arm.terminal).collect();
            incident.sort_by_key(|(_, bond)| {
                // On the opening side the digit occupies a slot even if the
                // actual bond is only added after its other end is parsed.
                match opening_by_bond.get(bond) {
                    Some(opening) if opening.atom == arm.terminal => {
                        (opening.before_bond, false, opening.slot)
                    }
                    _ => (bond.0, true, 0),
                }
            });
            let parent = (fragment_starts.binary_search(&arm.terminal).is_err())
                .then(|| incident.first().map(|(atom, _)| *atom))
                .flatten();
            let mut local = Vec::with_capacity(3);
            if let Some(atom) = parent {
                local.push(atom.0);
            }
            if implicit_hcount(molecule, arm.terminal) > 0 {
                local.push(STEREO_H_SENTINEL);
            }
            local.extend(
                incident
                    .into_iter()
                    .filter(|(neighbor, _)| Some(*neighbor) != parent)
                    .map(|(neighbor, _)| neighbor.0),
            );
            local.retain(|&atom| atom != arm.axis_neighbor.0);
            if local.len() != 2 {
                virtual_order.clear();
                break;
            }
            virtual_order.push(arm.terminal.0);
            virtual_order.extend(local);
        }
        if virtual_order.len() == 6 {
            molecule.set_chirality(center, stored);
            molecule.set_stereo_neighbor_order(center, virtual_order);
        } else {
            molecule.set_chirality(center, Chirality::None);
        }
    }
}

/// Whether two encoded allene terminal orders differ by one terminal-ligand
/// swap. Each order is `[terminal, ligand_a, ligand_b]` repeated twice.
/// Swapping the two terminal blocks preserves axial configuration; swapping
/// the ligand pair at exactly one end inverts it.
pub(crate) fn allene_order_is_inverted(original: &[u32], written: &[u32]) -> Option<bool> {
    let original: &[u32; 6] = original.try_into().ok()?;
    let written: &[u32; 6] = written.try_into().ok()?;
    let mut inverted = false;
    for written_offset in [0, 3] {
        let original_offset = if original[0] == written[written_offset] {
            0
        } else if original[3] == written[written_offset] {
            3
        } else {
            return None;
        };
        let original_ligands = &original[original_offset + 1..original_offset + 3];
        let written_ligands = &written[written_offset + 1..written_offset + 3];
        if original_ligands == written_ligands {
            continue;
        }
        if original_ligands[0] == written_ligands[1] && original_ligands[1] == written_ligands[0] {
            inverted = !inverted;
        } else {
            return None;
        }
    }
    Some(inverted)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn incompatible_cumulene_geometry_drops_the_axial_tag() {
        for smiles in [
            "C=[C@AL1]=CC",
            "CC=[C@AL1]=C=CC",
            "C1=[C@AL1]=C=1",
            "CC=[C@AL1]=C#N",
        ] {
            let mol = crate::parse(smiles).unwrap();
            assert!(
                mol.atoms()
                    .all(|(_, atom)| atom.chirality == Chirality::None),
                "{smiles}"
            );
        }
    }

    /// Rewriting an allene from another atom keeps its handedness (RDKit
    /// issue 9678).
    #[test]
    fn random_smiles_keep_the_allene_enantiomer() {
        for smiles in ["CC=[C@]=CCC", "CC(F)=[C@]=C(Cl)CC", "CC=C=[C@]=C=CCC"] {
            let mol = crate::parse(smiles).unwrap();
            let expected = crate::canonical_smiles(&mol);
            for text in crate::random_smiles_vect(&mol, 60, 7) {
                let read = crate::parse(&text).unwrap();
                assert_eq!(
                    crate::canonical_smiles(&read),
                    expected,
                    "{smiles} -> {text}"
                );
            }
        }
    }

    #[test]
    fn terminal_order_rejects_remapping_to_different_atoms() {
        let original = [0, 1, 2, 3, 4, 5];
        assert_eq!(
            allene_order_is_inverted(&original, &[0, 2, 1, 3, 4, 5]),
            Some(true)
        );
        assert_eq!(
            allene_order_is_inverted(&original, &[3, 4, 5, 0, 1, 2]),
            Some(false)
        );
        assert_eq!(
            allene_order_is_inverted(&original, &[6, 1, 2, 3, 4, 5]),
            None
        );
        assert_eq!(
            allene_order_is_inverted(&original, &[0, 1, 6, 3, 4, 5]),
            None
        );
    }
}
