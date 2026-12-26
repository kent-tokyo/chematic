//! RDKit's last step for a 3D CTAB: every centre is tagged from the
//! coordinates, as `assignChiralTypesFrom3D` does, and its stereo perception
//! then keeps the stereogenic ones.

use super::*;

/// RDKit's tolerance for a trans pair of neighbours: their unit vectors from
/// the centre have a dot product below `-(1 - tolerance)`.
const RDKIT_TRANS_PAIR_TOL: f64 = 0.1;

/// RDKit's `bondAffectsAtomChirality`: a zero-order bond, or a dative bond
/// the atom donates, is not a stereo neighbour.
fn bond_affects_chirality(mol: &Molecule, idx: AtomIdx, bond: BondIdx) -> bool {
    let bond = mol.bond(bond);
    match bond.order {
        BondOrder::Zero => false,
        BondOrder::Dative => bond.atom1 != idx,
        _ => true,
    }
}

/// What RDKit's 3D perception makes of an atom.
enum Rdkit3dCenter {
    /// Not a centre RDKit tags.
    Untagged,
    /// A tag chematic stores, with its neighbour order.
    Tagged(Vec<u32>, Chirality),
    /// A non-tetrahedral shape (T-shape, see-saw, square pyramid) RDKit
    /// tags with a partial permutation chematic does not store.
    Unsupported,
}

/// RDKit's `assignChiralTypesFrom3D` for one atom.
fn rdkit_3d_center(mol: &Molecule, idx: AtomIdx, conformer: &Coords3D) -> Rdkit3dCenter {
    let atom = mol.atom(idx);
    if atom.element == Element::H && mol.degree(idx) <= 1 {
        return Rdkit3dCenter::Untagged;
    }
    let affecting = mol
        .neighbors(idx)
        .filter(|&(_, bond)| bond_affects_chirality(mol, idx, bond))
        .count();
    let implicit = chematic_core::implicit_hcount(mol, idx) as usize;
    let total = affecting + implicit;
    if affecting < 3 || total > 6 || mol.degree(idx) > 6 {
        return Rdkit3dCenter::Untagged;
    }
    if atom.element.atomic_number() >= 15 {
        match nontetrahedral_from_3d(mol, idx, conformer, implicit) {
            Some(Some((order, chirality))) => return Rdkit3dCenter::Tagged(order, chirality),
            Some(None) => return Rdkit3dCenter::Unsupported,
            None => {}
        }
    }
    let lone_pair_ok = matches!(atom.element, Element::S | Element::SE);
    if total != 4 && !(lone_pair_ok && total == 3) {
        return Rdkit3dCenter::Untagged;
    }
    // A neighbour that is not a stereo neighbour would leave the stored
    // order out of step with the graph; RDKit's case is rare enough to skip.
    if affecting != mol.degree(idx) {
        return Rdkit3dCenter::Untagged;
    }
    let mut order: Vec<u32> = mol.neighbors(idx).map(|(n, _)| n.0).collect();
    if order.len() == 3 {
        // The implicit hydrogen, or the lone pair of S/Se.
        order.push(STEREO_H_SENTINEL);
    }
    match tetrahedral_chirality_from_3d(&order, idx, conformer) {
        Some(chirality) => Rdkit3dCenter::Tagged(order, chirality),
        None => Rdkit3dCenter::Untagged,
    }
}

/// RDKit's `assignNontetrahedralChiralTypeFrom3D`: `None` when no two
/// neighbours are trans (the tetrahedral rule applies), `Some(None)` for a
/// shape RDKit tags but chematic does not store, else the tag.
#[allow(clippy::type_complexity)]
fn nontetrahedral_from_3d(
    mol: &Molecule,
    idx: AtomIdx,
    conformer: &Coords3D,
    implicit: usize,
) -> Option<Option<(Vec<u32>, Chirality)>> {
    let center = conformer.points.get(idx.0 as usize).copied()?;
    let order: Vec<u32> = mol.neighbors(idx).map(|(n, _)| n.0).collect();
    let mut v = Vec::with_capacity(order.len());
    for &n in &order {
        let p = conformer.points.get(n as usize).copied()?;
        v.push(p.sub(&center).try_normalize()?);
    }
    let count = v.len();
    let mut pair = [0usize; 6];
    let mut pairs = 0;
    for i in 0..count {
        for j in (i + 1)..count {
            if v[i].dot(&v[j]) < -(1.0 - RDKIT_TRANS_PAIR_TOL) {
                if pair[i] != 0 || pair[j] != 0 {
                    // RDKit gives up on the atom altogether.
                    return Some(None);
                }
                pair[i] = j + 1;
                pair[j] = i + 1;
                pairs += 1;
            }
        }
    }
    if pairs == 0 {
        return None;
    }
    let vol = |x: usize, y: usize, z: usize| v[x].dot(&v[y].cross(&v[z])) >= 0.0;
    let chirality = match (pairs, count) {
        (2, 4) => Chirality::SquarePlanar(match pair[0] {
            2 => SquarePlanarPermutation::SP2,
            3 => SquarePlanarPermutation::SP1,
            _ => SquarePlanarPermutation::SP3,
        }),
        (1, 5) => Chirality::TrigonalBipyramidal(trigonal_bipyramidal_perm(&pair, &vol)),
        (3, 6) => Chirality::Octahedral(octahedral_perm(&pair, &vol)),
        // RDKit's T-shape, see-saw and square pyramid.
        (1, 3) | (1, 4) | (2, 5) => return Some(None),
        // RDKit assigns nothing and moves on; with five or more neighbours
        // the tetrahedral rule then skips the atom too.
        _ => return Some(None),
    };
    if implicit != 0 {
        // An implicit hydrogen has no position in the stored order.
        return Some(None);
    }
    Some(Some((order, chirality)))
}

/// RDKit's trigonal-bipyramidal permutation for five neighbours with one
/// trans pair: the first `(position, partner)` row that matches, then the
/// handedness of the listed triple.
fn trigonal_bipyramidal_perm(pair: &[usize; 6], vol: &dyn Fn(usize, usize, usize) -> bool) -> u8 {
    const ROWS: [(usize, usize, [usize; 3], u8, u8); 9] = [
        (0, 2, [0, 2, 3], 7, 8),
        (0, 3, [0, 1, 3], 5, 6),
        (0, 4, [0, 1, 2], 3, 4),
        (0, 5, [0, 1, 2], 1, 2),
        (1, 3, [1, 0, 3], 13, 14),
        (1, 4, [1, 0, 2], 10, 12),
        (1, 5, [1, 0, 2], 9, 11),
        (2, 4, [2, 0, 1], 16, 19),
        (2, 5, [2, 0, 1], 15, 20),
    ];
    let (triple, yes, no) = ROWS
        .iter()
        .find(|(position, partner, ..)| pair[*position] == *partner)
        .map_or(([3, 0, 1], 17, 18), |&(_, _, triple, yes, no)| {
            (triple, yes, no)
        });
    if vol(triple[0], triple[1], triple[2]) {
        yes
    } else {
        no
    }
}

/// RDKit's `OctahedralPermFrom3D` for six neighbours in three trans pairs.
fn octahedral_perm(pair: &[usize; 6], vol: &dyn Fn(usize, usize, usize) -> bool) -> u8 {
    let pick = |test: bool, a: u8, b: u8| if test { a } else { b };
    match pair[0] {
        2 => match pair[2] {
            4 => pick(vol(0, 3, 4), 28, 27),
            5 => pick(vol(0, 2, 3), 25, 30),
            _ => pick(vol(0, 2, 3), 26, 29),
        },
        3 => match pair[1] {
            4 => pick(vol(0, 3, 4), 22, 21),
            5 => pick(vol(0, 1, 3), 19, 24),
            _ => pick(vol(0, 1, 3), 20, 23),
        },
        4 => match pair[1] {
            3 => pick(vol(0, 2, 4), 13, 12),
            5 => pick(vol(0, 1, 2), 6, 18),
            _ => pick(vol(0, 1, 2), 7, 17),
        },
        5 => match pair[1] {
            3 => pick(vol(0, 2, 3), 11, 9),
            4 => pick(vol(0, 1, 2), 3, 16),
            _ => pick(vol(0, 1, 2), 5, 15),
        },
        _ => match pair[1] {
            3 => pick(vol(0, 2, 3), 10, 8),
            4 => pick(vol(0, 1, 2), 1, 2),
            _ => pick(vol(0, 1, 2), 4, 14),
        },
    }
}

/// Which of `atom_count` atoms RDKit's stereo perception of `trial` leaves
/// tagged; `None` when it cannot judge the molecule.
fn rdkit_kept_tags(atom_count: usize, trial: &Molecule) -> Option<Vec<bool>> {
    match chematic_smiles::rdkit_hydrogen_suppressed_with_map(trial) {
        Some((suppressed, kept)) => {
            let mut tagged = vec![false; atom_count];
            for (j, &original) in kept.iter().enumerate() {
                tagged[original] = suppressed.atom(AtomIdx(j as u32)).chirality != Chirality::None;
            }
            Some(tagged)
        }
        None => chematic_smiles::rdkit_legacy_stereo(trial)
            .ok()
            .map(|legacy| legacy.atom_tagged),
    }
}

/// Clear the tags read earlier that RDKit does not keep.
fn clear_unkept(
    mol: &mut Molecule,
    checked: Vec<AtomIdx>,
    tags: &[bool],
    newly_retained: &[AtomIdx],
) {
    for idx in checked {
        if tags.get(idx.0 as usize) == Some(&false) && !newly_retained.contains(&idx) {
            mol.set_chirality(idx, Chirality::None);
            mol.clear_stereo_neighbor_order(idx);
        }
    }
}

/// Store the tags [`stereo3d_decided`](super::stereo3d_decided) settled.
fn apply_decided(
    mol: &mut Molecule,
    dropped: Vec<AtomIdx>,
    assigned: Vec<(AtomIdx, Vec<u32>, Chirality)>,
    kept: &[bool],
) {
    for idx in dropped {
        mol.set_chirality(idx, Chirality::None);
        mol.clear_stereo_neighbor_order(idx);
    }
    for ((idx, order, chirality), &keep) in assigned.into_iter().zip(kept) {
        if keep {
            mol.set_stereo_neighbor_order(idx, order);
            mol.set_chirality(idx, chirality);
        }
    }
}

/// RDKit tags every centre of a 3D CTAB from its coordinates and then keeps
/// the tetrahedral ones its stereo perception calls stereogenic, which
/// includes ring and cage atoms that are stereocentres only together (the
/// bridgeheads of a 1-substituted adamantane), sulfoxides and other
/// lone-pair centres. Square-planar, trigonal-bipyramidal and octahedral
/// tags stay as read. A tag the passes above set from the coordinates is
/// checked the same way: it is dropped where RDKit would not tag the atom
/// or would not keep the tag (an ordinary ring amine).
///
/// With `require_tags`, a molecule whose stereo RDKit's perception cannot
/// judge is left untouched and `false` is returned.
pub(super) fn perceive_rdkit_3d_centers(
    mol: &mut Molecule,
    conformer: &Coords3D,
    file_tagged: &std::collections::HashSet<AtomIdx>,
    require_tags: bool,
) -> bool {
    let mut assigned: Vec<(AtomIdx, Vec<u32>, Chirality)> = Vec::new();
    let mut dropped: Vec<AtomIdx> = Vec::new();
    let mut checked: Vec<AtomIdx> = Vec::new();
    for (idx, atom) in mol.atoms() {
        if file_tagged.contains(&idx) {
            continue;
        }
        let tagged = atom.chirality.is_tetrahedral();
        match rdkit_3d_center(mol, idx, conformer) {
            Rdkit3dCenter::Tagged(order, chirality) if !chirality.is_tetrahedral() => {
                assigned.push((idx, order, chirality));
            }
            Rdkit3dCenter::Tagged(order, chirality) => {
                if tagged {
                    checked.push(idx);
                } else {
                    assigned.push((idx, order, chirality));
                }
            }
            Rdkit3dCenter::Untagged | Rdkit3dCenter::Unsupported => {
                if tagged {
                    dropped.push(idx);
                }
            }
        }
    }
    if assigned.is_empty() && dropped.is_empty() && checked.is_empty() {
        return true;
    }
    if checked.is_empty()
        && let Some(kept) = super::stereo3d_decided::decide_all(mol, &assigned)
    {
        apply_decided(mol, dropped, assigned, &kept);
        return true;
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
    for &idx in &dropped {
        trial.set_chirality(idx, Chirality::None);
        trial.clear_stereo_neighbor_order(idx);
    }
    for (idx, order, chirality) in &assigned {
        trial.set_stereo_neighbor_order(*idx, order.clone());
        trial.set_chirality(*idx, *chirality);
    }
    let kept_tags = rdkit_kept_tags(mol.atom_count(), &trial);
    if require_tags && kept_tags.is_none() {
        return false;
    }
    let newly_retained = super::stereo3d_coupled::candidate_centers(
        mol,
        conformer,
        &trial,
        &assigned,
        &checked,
        kept_tags.as_deref(),
    );
    for idx in dropped {
        mol.set_chirality(idx, Chirality::None);
        mol.clear_stereo_neighbor_order(idx);
    }
    for (idx, order, chirality) in assigned {
        let keep = !chirality.is_tetrahedral()
            || kept_tags
                .as_ref()
                .is_some_and(|tags| tags.get(idx.0 as usize) == Some(&true))
            || newly_retained.contains(&idx);
        if keep {
            mol.set_stereo_neighbor_order(idx, order);
            mol.set_chirality(idx, chirality);
        }
    }
    if let Some(tags) = kept_tags {
        clear_unkept(mol, checked, &tags, &newly_retained);
    }
    super::stereo3d_coupled::verify_centers(mol, conformer, &newly_retained);
    true
}

#[cfg(test)]
#[path = "stereo3d_rdkit_tests.rs"]
mod tests;
