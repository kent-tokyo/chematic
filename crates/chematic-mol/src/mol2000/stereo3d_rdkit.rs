//! RDKit's last step for a 3D CTAB: centres its stereo perception keeps
//! once every atom is tagged from the coordinates.

use super::*;

/// RDKit tags every centre of a 3D CTAB from its coordinates and then keeps
/// the ones its stereo perception calls stereogenic, which includes ring
/// and cage atoms that are stereocentres only together (the bridgeheads of
/// a 1-substituted adamantane). Ring atoms the passes above left untagged
/// get the same treatment: tagged on a copy, kept where RDKit's legacy
/// perception of the hydrogen-suppressed copy keeps them. A three-coordinate
/// nitrogen the passes above tagged from coordinates alone is checked the
/// same way: RDKit keeps it only in a three-membered ring or at a
/// bridgehead, so an ordinary ring amine stays untagged.
pub(super) fn perceive_rdkit_ring_centers_from_3d(
    mol: &mut Molecule,
    conformer: &Coords3D,
    file_tagged: &std::collections::HashSet<AtomIdx>,
) {
    let amines: Vec<AtomIdx> = mol
        .atoms()
        .filter(|(idx, atom)| {
            atom.element == Element::N
                && atom.chirality.is_tetrahedral()
                && !file_tagged.contains(idx)
                && mol.degree(*idx) == 3
                && chematic_core::implicit_hcount(mol, *idx) == 0
        })
        .map(|(idx, _)| idx)
        .collect();
    let ring_atoms = chematic_perception::ring_atom_flags(mol);
    let extra: Vec<(AtomIdx, Vec<u32>, Chirality)> = mol
        .atoms()
        .filter(|(idx, atom)| {
            ring_atoms[idx.0 as usize]
                && atom.chirality == Chirality::None
                && !atom.aromatic
                && atom.element != Element::H
                && matches!(mol.degree(*idx), 3 | 4)
                && !has_disallowed_3d_tetrahedral_bond(mol, *idx)
        })
        .filter_map(|(idx, _)| {
            let mut order: Vec<u32> = mol.neighbors(idx).map(|(n, _)| n.0).collect();
            if order.len() == 3 {
                // An implicit hydrogen; a lone pair (a ring nitrogen) is
                // left to the passes above.
                if chematic_core::implicit_hcount(mol, idx) != 1 {
                    return None;
                }
                order.push(STEREO_H_SENTINEL);
            }
            let chirality = tetrahedral_chirality_from_3d(&order, idx, conformer)?;
            Some((idx, order, chirality))
        })
        .collect();
    if extra.is_empty() && amines.is_empty() {
        return;
    }
    let mut trial = mol.clone();
    // CTAB hydrogens are atoms of the file, as `[H]` is in SMILES; RDKit
    // removes them before perception either way.
    let hydrogens: Vec<AtomIdx> = trial
        .atoms()
        .filter(|(_, atom)| atom.element == Element::H && atom.hydrogen_count.is_none())
        .map(|(idx, _)| idx)
        .collect();
    for idx in hydrogens {
        trial.set_hydrogen_count(idx, Some(0));
    }
    for (idx, order, chirality) in &extra {
        trial.set_stereo_neighbor_order(*idx, order.clone());
        trial.set_chirality(*idx, *chirality);
    }
    let kept_tags: Vec<bool> = match chematic_smiles::rdkit_hydrogen_suppressed_with_map(&trial) {
        Some((suppressed, kept)) => {
            let mut tagged = vec![false; mol.atom_count()];
            for (j, &original) in kept.iter().enumerate() {
                tagged[original] = suppressed
                    .atom(AtomIdx(j as u32))
                    .chirality
                    .is_tetrahedral();
            }
            tagged
        }
        None => match chematic_smiles::rdkit_legacy_stereo(&trial) {
            Ok(legacy) => legacy.atom_tagged,
            Err(_) => return,
        },
    };
    for (idx, order, chirality) in extra {
        if kept_tags.get(idx.0 as usize) == Some(&true) {
            mol.set_stereo_neighbor_order(idx, order);
            mol.set_chirality(idx, chirality);
        }
    }
    for idx in amines {
        if kept_tags.get(idx.0 as usize) == Some(&false) {
            mol.set_chirality(idx, Chirality::None);
            mol.clear_stereo_neighbor_order(idx);
        }
    }
}
