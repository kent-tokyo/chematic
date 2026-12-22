//! Wedges that are only meaningful at their narrow end.
//!
//! The regular placement also reads each wedge at its wide end, which is
//! stricter than the formats require: CTAB and CDXML give a wedge a meaning at
//! its narrow (start) atom only. Among neighbouring stereocentres that can
//! leave a centre with no wedge at all, so it was written without stereo.

use super::*;

/// Single bonds of `centre` that can take its wedge, most suitable first:
/// towards a terminal, non-ring, non-stereocentre neighbour that is not on a
/// stereo double bond (a wedge there would sit next to an E/Z marker).
pub(super) fn wedge_candidates(
    mol: &Molecule,
    centre: AtomIdx,
    centres: &[AtomIdx],
    used: &HashMap<BondIdx, Wedge>,
    ez_bonds: &[BondIdx],
    in_ring: &[bool],
) -> Vec<(u32, AtomIdx, BondIdx)> {
    let mut candidates: Vec<(u32, AtomIdx, BondIdx)> = mol
        .neighbors(centre)
        .filter(|&(_, b)| {
            matches!(
                mol.bond(b).order,
                BondOrder::Single | BondOrder::Up | BondOrder::Down
            ) && !used.contains_key(&b)
                // A wiggly bond keeps its own "unknown" mark.
                && !mol.bond_stereo_is_unspecified(b)
        })
        .map(|(nb, b)| {
            let mut rank = 0;
            if mol.neighbors(nb).any(|(_, nbb)| ez_bonds.contains(&nbb)) {
                rank += 8;
            }
            if centres.contains(&nb) {
                rank += 4;
            }
            if in_ring[b.0 as usize] {
                rank += 2;
            }
            if mol.degree(nb) > 1 {
                rank += 1;
            }
            (rank, nb, b)
        })
        .collect();
    candidates.sort_by_key(|&(rank, nb, _)| (rank, nb.0));
    candidates
}

/// Give each still unexpressed centre a wedge that reads correctly from the
/// centre itself, whatever it looks like from the atom at its wide end.
pub(super) fn wedge_by_narrow_end(mol: &Molecule, out: &mut StereoDepiction) {
    if out.unexpressed_centres.is_empty() {
        return;
    }
    let centres = tetrahedral_centres(mol);
    let in_ring = ring_bonds(mol);
    let double_bonds: Vec<BondIdx> = mol
        .bonds()
        .filter(|(_, bond)| bond.order == BondOrder::Double)
        .map(|(idx, _)| idx)
        .collect();
    let mut plain = without_bond_marks(mol, &HashMap::new());
    let StereoDepiction {
        coords,
        wedges,
        unexpressed_centres,
        ..
    } = out;
    unexpressed_centres.retain(|&centre| {
        for (_, nb, bond) in
            wedge_candidates(mol, centre, &centres, wedges, &double_bonds, &in_ring)
        {
            for order in [BondOrder::Up, BondOrder::Down] {
                let stored = match order {
                    _ if mol.bond(bond).atom1 == centre => order,
                    BondOrder::Up => BondOrder::Down,
                    _ => BondOrder::Up,
                };
                plain.set_bond_order(bond, stored);
                let reads = wedge_matches(mol, &plain, coords, centre, nb) == Some(true);
                plain.set_bond_order(bond, BondOrder::Single);
                if reads {
                    wedges.insert(
                        bond,
                        Wedge {
                            start: centre,
                            order,
                        },
                    );
                    return false;
                }
            }
        }
        true
    });
}
