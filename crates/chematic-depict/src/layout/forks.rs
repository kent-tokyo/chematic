//! Widening branch points drawn as narrow forks.
//!
//! A crowded component can be laid out with narrow forks (two branches
//! 60° or 90° apart, see `compute_layout`), or a clash relief can turn a
//! branch next to another; where the drawing has room, the branch is turned
//! back to the middle of the widest gap at its branch point.

use super::*;

/// Smallest angle between two bonds of an acyclic three-connected atom
/// below which the fork is widened (RDKit and Indigo draw none so narrow).
const NARROW: f64 = std::f64::consts::FRAC_PI_2 - 1e-6;

/// The atoms on `b`'s side of the bond `a`–`b` (with `b`), or `None` when
/// the bond is in a ring (both sides are one) or that side holds `limit`
/// atoms or more.
fn side(mol: &Molecule, a: AtomIdx, b: AtomIdx, limit: usize) -> Option<Vec<AtomIdx>> {
    let mut seen: HashSet<AtomIdx> = HashSet::default();
    seen.insert(b);
    let mut out = vec![b];
    let mut k = 0;
    while k < out.len() {
        let x = out[k];
        k += 1;
        for (y, _) in mol.neighbors(x) {
            if y == a {
                if x != b {
                    return None;
                }
                continue;
            }
            if seen.insert(y) {
                out.push(y);
                if out.len() >= limit {
                    return None;
                }
            }
        }
    }
    Some(out)
}

/// Whether `atom` is in a ring.
fn in_ring(mol: &Molecule, atom: AtomIdx) -> bool {
    mol.neighbors(atom)
        .any(|(n, _)| side(mol, atom, n, usize::MAX).is_none())
}

fn angle(from: Point, to: Point) -> f64 {
    (to.y - from.y).atan2(to.x - from.x)
}

/// Smallest gap between the bond directions of `atom`.
fn min_gap(mol: &Molecule, atom: AtomIdx, placed: &[Option<Point>]) -> f64 {
    let Some(o) = placed[atom.0 as usize] else {
        return std::f64::consts::TAU;
    };
    let mut dirs: Vec<f64> = mol
        .neighbors(atom)
        .filter_map(|(n, _)| {
            placed[n.0 as usize].map(|p| angle(o, p).rem_euclid(std::f64::consts::TAU))
        })
        .collect();
    if dirs.len() < 2 {
        return std::f64::consts::TAU;
    }
    dirs.sort_by(f64::total_cmp);
    (0..dirs.len())
        .map(|k| {
            let next = if k + 1 < dirs.len() {
                dirs[k + 1]
            } else {
                dirs[0] + std::f64::consts::TAU
            };
            next - dirs[k]
        })
        .fold(std::f64::consts::TAU, f64::min)
}

fn add_fallback_moves(
    pass: usize,
    neighbours: &[AtomIdx],
    sides: &[Option<Vec<AtomIdx>>],
    dir: impl Fn(AtomIdx) -> f64,
    moves: &mut Vec<Vec<(usize, f64)>>,
) {
    if pass == 1 {
        for (k, &neighbour) in neighbours.iter().enumerate() {
            for step in 1..36 {
                moves.push(vec![(
                    k,
                    dir(neighbour) + (step as f64) * std::f64::consts::PI / 18.0,
                )]);
            }
        }
    }
    if pass == 2 {
        let step = std::f64::consts::PI / 18.0;
        for (k, &neighbour) in neighbours.iter().enumerate() {
            let (i, j) = ((k + 1) % 3, (k + 2) % 3);
            if sides[i].is_none() || sides[j].is_none() {
                continue;
            }
            let anchor = dir(neighbour);
            for a in 9..=18 {
                for b in (a + 9)..=27 {
                    moves.push(vec![
                        (i, anchor + a as f64 * step),
                        (j, anchor + b as f64 * step),
                    ]);
                    moves.push(vec![
                        (j, anchor + a as f64 * step),
                        (i, anchor + b as f64 * step),
                    ]);
                }
            }
        }
    }
}

/// Turns branches at narrow forks of one component to the middle of the
/// widest gap left by the other two bonds, keeping a turn only when the
/// component has no more clashes and no more crossings after it. Atoms on a
/// double bond are left alone when the molecule declares any E/Z.
pub(super) fn widen_narrow_forks(mol: &Molecule, atoms: &[AtomIdx], placed: &mut [Option<Point>]) {
    if atoms.len() < 4 || atoms.len() > 300 {
        return;
    }
    let bonds = component_bonds(mol, atoms);
    let counts = |p: &[Option<Point>]| layout_defects(atoms, &bonds, &Bonded(mol), p);
    // With declared E/Z anywhere, atoms on double bonds keep their drawing.
    let declared_ez = !alkene::direction_facts(mol).is_empty();
    let mut sorted = atoms.to_vec();
    sorted.sort_unstable();
    for &atom in &sorted {
        if mol.degree(atom) != 3
            || min_gap(mol, atom, placed) >= NARROW
            || (declared_ez
                && mol
                    .neighbors(atom)
                    .any(|(_, b)| mol.bond(b).order == chematic_core::BondOrder::Double))
            || in_ring(mol, atom)
        {
            continue;
        }
        let Some(o) = placed[atom.0 as usize] else {
            continue;
        };
        let (base_clash, base_cross) = counts(placed);
        let neighbours: Vec<AtomIdx> = mol.neighbors(atom).map(|(n, _)| n).collect();
        let limit = atoms.len() / 2 + 2;
        let sides: Vec<Option<Vec<AtomIdx>>> = neighbours
            .iter()
            .map(|&n| side(mol, atom, n, limit))
            .collect();
        let dir = |n: AtomIdx| angle(o, placed[n.0 as usize].unwrap_or(o));
        // Candidate moves: (side index, new direction) for one or two sides.
        let mut moves: Vec<Vec<(usize, f64)>> = Vec::new();
        for k in 0..3 {
            let (a, b) = (dir(neighbours[(k + 1) % 3]), dir(neighbours[(k + 2) % 3]));
            // One side to either bisector of the other two bonds.
            let mid = (a + b) / 2.0;
            moves.push(vec![(k, mid)]);
            moves.push(vec![(k, mid + std::f64::consts::PI)]);
            // Two sides to 120° either side of the third, which stays.
            let anchor = dir(neighbours[k]);
            let (i, j) = ((k + 1) % 3, (k + 2) % 3);
            let third = 2.0 * std::f64::consts::FRAC_PI_3;
            moves.push(vec![(i, anchor + third), (j, anchor - third)]);
            moves.push(vec![(i, anchor - third), (j, anchor + third)]);
        }
        let mut best: Option<(f64, usize, Vec<Option<Point>>)> = None;
        for pass in 0..3 {
            if pass > 0 && best.is_some() {
                break;
            }
            add_fallback_moves(pass, &neighbours, &sides, &dir, &mut moves);
            for mv in std::mem::take(&mut moves) {
                if mv.iter().any(|&(k, _)| sides[k].is_none()) {
                    continue;
                }
                let mut trial = placed.to_vec();
                let mut size = 0;
                for &(k, target) in &mv {
                    let moved = sides[k].as_ref().unwrap();
                    size += moved.len();
                    let (s, c) = (target - dir(neighbours[k])).sin_cos();
                    for &m in moved {
                        if let Some(p) = placed[m.0 as usize] {
                            let (dx, dy) = (p.x - o.x, p.y - o.y);
                            trial[m.0 as usize] =
                                Some(Point::new(o.x + c * dx - s * dy, o.y + s * dx + c * dy));
                        }
                    }
                }
                let g = min_gap(mol, atom, &trial);
                if g < NARROW {
                    continue;
                }
                let (clash, cross) = counts(&trial);
                if clash > base_clash || cross > base_cross {
                    continue;
                }
                // Fewest atoms moved, then the widest fork.
                if best
                    .as_ref()
                    .is_none_or(|(bg, bn, _)| (size, -g) < (*bn, -*bg))
                {
                    best = Some((g, size, trial));
                }
            }
        }
        if let Some((_, _, trial)) = best {
            placed.copy_from_slice(&trial);
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn narrow_atoms(mol: &Molecule, layout: &Layout) -> usize {
        let placed: Vec<Option<Point>> = layout.coords.iter().copied().map(Some).collect();
        mol.atoms()
            .filter(|(a, _)| {
                mol.degree(*a) == 3 && !in_ring(mol, *a) && min_gap(mol, *a, &placed) < NARROW
            })
            .count()
    }

    #[test]
    fn polyol_and_crowded_branches_are_widened() {
        for smi in [
            "C[CH](O)[CH](O)[CH](O)[CH](O)[CH](O)CO",
            "C=C(C[C@@H](N)C(=O)O)C[C@H](N)C(=O)O",
            "C=C1C(=O)OC(c2ccccc2)(c2ccccc2)C1C(=O)OCC",
        ] {
            let mol = chematic_smiles::parse(smi).unwrap();
            let layout = compute_layout(&mol);
            assert_eq!(narrow_atoms(&mol, &layout), 0, "{smi}");
            let placed: Vec<Option<Point>> = layout.coords.iter().copied().map(Some).collect();
            let atoms: Vec<AtomIdx> = mol.atoms().map(|(a, _)| a).collect();
            let bonds = component_bonds(&mol, &atoms);
            assert_eq!(
                layout_defects(&atoms, &bonds, &Bonded(&mol), &placed),
                (0, 0),
                "{smi}"
            );
        }
    }

    #[test]
    fn ring_bonds_and_large_sides_do_not_move() {
        let mol = chematic_smiles::parse("C1CCCCC1C(C)C").unwrap();
        assert!(side(&mol, AtomIdx(5), AtomIdx(0), 100).is_none());
        assert_eq!(
            side(&mol, AtomIdx(6), AtomIdx(7), 100),
            Some(vec![AtomIdx(7)])
        );
        assert!(side(&mol, AtomIdx(6), AtomIdx(5), 3).is_none());
        assert!(in_ring(&mol, AtomIdx(5)) && !in_ring(&mol, AtomIdx(6)));
        let placed = vec![None; 9];
        assert_eq!(min_gap(&mol, AtomIdx(6), &placed), std::f64::consts::TAU);
    }

    #[test]
    fn crowded_ring_substituent_gets_a_wider_fork() {
        let smi = "CC(C1(CC1)C2=C(C=CC(=C2)OC)[N+](=O)[O-])O";
        let mol = chematic_smiles::parse(smi).unwrap();
        let layout = compute_layout(&mol);
        assert_eq!(narrow_atoms(&mol, &layout), 0);
        let placed: Vec<_> = layout.coords.iter().copied().map(Some).collect();
        let atoms: Vec<_> = mol.atoms().map(|(a, _)| a).collect();
        let bonds = component_bonds(&mol, &atoms);
        assert_eq!(
            layout_defects(&atoms, &bonds, &Bonded(&mol), &placed),
            (0, 0)
        );
    }
}
