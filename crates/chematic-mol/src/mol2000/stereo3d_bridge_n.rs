//! Conservative 3D geometry recovery for constrained trivalent bridgehead nitrogen.
use super::*;

// Cheap necessary conditions; every incident bond must be able to belong to
// a cycle, and conjugated acyl/sulfonyl nitrogens are not inferred from 3D.
fn eligible_nitrogen(mol: &Molecule, idx: AtomIdx) -> bool {
    let atom = mol.atom(idx);
    atom.element == Element::N
        && atom.charge == 0
        && !atom.aromatic
        && atom.chirality == Chirality::None
        && mol.degree(idx) == 3
        && chematic_core::implicit_hcount(mol, idx) == 0
        && mol.neighbors(idx).all(|(neighbor, bond)| {
            mol.bond(bond).order == BondOrder::Single
                && mol.degree(neighbor) >= 2
                && !mol.neighbors(neighbor).any(|(other, adjacent)| {
                    other != idx
                        && mol.bond(adjacent).order == BondOrder::Double
                        && matches!(
                            mol.atom(other).element,
                            Element::O | Element::S | Element::N
                        )
                })
        })
}

// Each pair of ligands must reconnect within six bonds without the nitrogen,
// placing all three incident bonds in small cycles rather than a flexible ring.
fn bridged_nitrogen_candidate(mol: &Molecule, idx: AtomIdx, ring_bonds: &[bool]) -> bool {
    if !eligible_nitrogen(mol, idx) {
        return false;
    }
    let mut neighbors = Vec::new();
    for (neighbor, bond) in mol.neighbors(idx) {
        if !ring_bonds[bond.0 as usize] {
            return false;
        }
        neighbors.push(neighbor);
    }
    for i in 0..3 {
        for j in (i + 1)..3 {
            let mut seen = vec![false; mol.atom_count()];
            seen[idx.0 as usize] = true;
            seen[neighbors[i].0 as usize] = true;
            let mut todo = std::collections::VecDeque::from([(neighbors[i], 0usize)]);
            let mut found = false;
            while let Some((at, depth)) = todo.pop_front() {
                if at == neighbors[j] {
                    found = true;
                    break;
                }
                if depth == 6 {
                    continue;
                }
                for (next, _) in mol.neighbors(at) {
                    if !seen[next.0 as usize] {
                        seen[next.0 as usize] = true;
                        todo.push_back((next, depth + 1));
                    }
                }
            }
            if !found {
                return false;
            }
        }
    }
    chematic_perception::substituent_signatures_distinct(mol, idx, &neighbors)
}

/// Require a clearly pyramidal arrangement, independent of coordinate scale.
/// The cutoff is conservative and may leave weakly pyramidal centres untagged.
fn clearly_pyramidal(conformer: &Coords3D, center: AtomIdx, order: &[u32]) -> bool {
    let Some(pivot) = conformer.points.get(center.0 as usize) else {
        return false;
    };
    let mut directions = Vec::with_capacity(3);
    for &idx in order.iter().take(3) {
        let Some(vector) = conformer
            .points
            .get(idx as usize)
            .and_then(|point| point.sub(pivot).try_normalize())
        else {
            return false;
        };
        directions.push(vector);
    }
    directions.len() == 3
        && directions[0]
            .dot(&directions[1].cross(&directions[2]))
            .abs()
            > 0.25
}

pub(super) fn perceive_bridged_nitrogen_from_3d(mol: &mut Molecule, conformer: &Coords3D) {
    if !mol.atoms().any(|(idx, _)| eligible_nitrogen(mol, idx))
        || mol
            .bonds()
            .any(|(idx, _)| mol.bond_stereo_is_unspecified(idx))
    {
        return;
    }
    let ring_bonds = chematic_perception::ring_bond_flags(mol);
    let candidates: Vec<_> = mol
        .atoms()
        .filter_map(|(idx, atom)| {
            if atom.chirality != Chirality::None
                || !bridged_nitrogen_candidate(mol, idx, &ring_bonds)
            {
                return None;
            }
            let mut order: Vec<u32> = mol.neighbors(idx).map(|(n, _)| n.0).collect();
            if !clearly_pyramidal(conformer, idx, &order) {
                return None;
            }
            order.push(STEREO_H_SENTINEL);
            tetrahedral_chirality_from_3d(&order, idx, conformer).map(|ch| (idx, order, ch))
        })
        .collect();
    for (idx, order, ch) in candidates {
        mol.set_stereo_neighbor_order(idx, order);
        mol.set_chirality(idx, ch);
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn candidate_rejects_flexible_symmetric_and_conjugated_amines() {
        for smiles in [
            "CN(C)CC",
            "CN1CCCCC1",
            "C1CN2CCC1CC2",
            "N12CCCCCCCC1CCCCCCCC2",
            "O=C1N2CCC1CC2",
        ] {
            let mol = chematic_smiles::parse(smiles).unwrap();
            let flags = chematic_perception::ring_bond_flags(&mol);
            let (idx, _) = mol
                .atoms()
                .find(|(_, atom)| atom.element == Element::N)
                .unwrap();
            assert!(!bridged_nitrogen_candidate(&mol, idx, &flags), "{smiles}");
        }
    }

    #[test]
    fn pyramidal_geometry_guard_is_scale_and_reflection_independent() {
        for scale in [0.1, 1.0, 100.0] {
            for sign in [-1.0, 1.0] {
                let coords = |z| Coords3D {
                    points: vec![
                        Point3::new(0.0, 0.0, 0.0),
                        Point3::new(scale, 0.0, 0.0),
                        Point3::new(0.0, scale, 0.0),
                        Point3::new(scale, scale, sign * z * scale),
                    ],
                };
                assert!(!clearly_pyramidal(&coords(0.01), AtomIdx(0), &[1, 2, 3]));
                assert!(clearly_pyramidal(&coords(1.0), AtomIdx(0), &[1, 2, 3]));
                assert!(!clearly_pyramidal(
                    &coords(f64::NAN),
                    AtomIdx(0),
                    &[1, 2, 3]
                ));
            }
        }
    }
}
