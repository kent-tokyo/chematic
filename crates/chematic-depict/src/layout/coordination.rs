//! Place an acceptor coordinated by donors on one ring.
use super::cages::ON_BOND;
use super::{AtomIdx, BOND_LEN, Molecule, Point, cages::segment_distance, segments_intersect};
use chematic_core::BondOrder;

const BOND_CLEARANCE: f64 = ON_BOND * BOND_LEN;

pub(super) fn clear_ring_donors(
    mol: &Molecule,
    atoms: &[AtomIdx],
    bonds: &[(AtomIdx, AtomIdx)],
    rings: &[Vec<AtomIdx>],
    placed: &mut [Option<Point>],
) {
    // Two donors alone cannot enclose a point in the drawing.
    if rings.is_empty() {
        return;
    }
    for &ion in atoms {
        if mol.degree(ion) < 3
            || !mol.neighbors(ion).all(|(_, bi)| {
                let b = mol.bond(bi);
                b.order == BondOrder::Dative && b.atom2 == ion
            })
        {
            continue;
        }
        let donors: Vec<_> = mol.neighbors(ion).map(|(d, _)| d).collect();
        if !rings
            .iter()
            .any(|ring| donors.iter().all(|d| ring.contains(d)))
        {
            continue;
        }
        // This runs after chain growth and its unplaced-atom fallback.
        let at = |a: AtomIdx| placed[a.0 as usize].unwrap_or(Point::new(0.0, 0.0));
        let center = Point::new(
            donors.iter().map(|&d| at(d).x).sum::<f64>() / donors.len() as f64,
            donors.iter().map(|&d| at(d).y).sum::<f64>() / donors.len() as f64,
        );
        let clear = |p: Point| {
            atoms
                .iter()
                .all(|&a| a == ion || p.dist(&at(a)) >= BOND_LEN / 2.0)
                && donors.iter().all(|&d| {
                    atoms.iter().all(|&a| {
                        a == ion || a == d || segment_distance(at(a), at(d), p) >= BOND_CLEARANCE
                    })
                })
                && bonds
                    .iter()
                    .filter(|&&(a, b)| a != ion && b != ion)
                    .all(|&(a, b)| {
                        segment_distance(p, at(a), at(b)) >= BOND_CLEARANCE
                            && donors.iter().all(|&d| {
                                a == d || b == d || !segments_intersect(at(d), p, at(a), at(b))
                            })
                    })
        };
        // Keep a clean depiction. Move only the acceptor if every new spoke
        // clears the existing atoms and bonds without crossing the ligand.
        if !clear(at(ion)) && clear(center) {
            placed[ion.0 as usize] = Some(center);
        }
    }
}
