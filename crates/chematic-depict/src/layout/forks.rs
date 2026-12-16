//! Widening branch points drawn as narrow forks.
//!
//! A crowded component can be laid out with narrow forks (two branches
//! 60° or 90° apart, see `compute_layout`), or a clash relief can turn a
//! branch next to another; where the drawing has room, the branch is turned
//! back to the middle of the widest gap at its branch point.

use super::*;
use crate::fmath::DetMath;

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
    (to.y - from.y).datan2(to.x - from.x)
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
/// component has no more clashes and no more crossings after it. A fork that
/// no turn can open is tried once more with its group flipped to the other
/// side of a two-connected parent (an isopropoxy group boxed in on one side
/// of the C–O–C angle). Endpoints of declared E/Z bonds are left alone.
pub(super) fn widen_narrow_forks(mol: &Molecule, atoms: &[AtomIdx], placed: &mut [Option<Point>]) {
    if atoms.len() < 4 || atoms.len() > 300 {
        return;
    }
    let bonds = component_bonds(mol, atoms);
    let counts = |p: &[Option<Point>]| layout_defects(atoms, &bonds, &Bonded(mol), p);
    // Only endpoints of declared E/Z bonds need to be fixed. An unrelated
    // carbonyl or imine in the same molecule is not an E/Z pivot.
    let ez_endpoints: HashSet<AtomIdx> = alkene::direction_facts(mol)
        .into_iter()
        .flat_map(|fact| fact.ends.map(|end| end.atom))
        .collect();
    let mut sorted = atoms.to_vec();
    sorted.sort_unstable();
    let limit = atoms.len() / 2 + 2;
    for &atom in &sorted {
        if mol.degree(atom) != 3
            || min_gap(mol, atom, placed) >= NARROW
            || ez_endpoints.contains(&atom)
            || in_ring(mol, atom)
        {
            continue;
        }
        let base = counts(placed);
        let trial = widest_turn(mol, atom, placed, limit, base, &counts).or_else(|| {
            let flipped = flip_at_parent(mol, atom, placed, limit, &ez_endpoints)?;
            widest_turn(mol, atom, &flipped, limit, base, &counts)
        });
        if let Some(trial) = trial {
            placed.copy_from_slice(&trial);
        }
    }
}

/// Clash and crossing counts of a trial placement.
type DefectCount<'a> = dyn Fn(&[Option<Point>]) -> (usize, usize) + 'a;

/// `placed` with `atom`'s group mirrored across the bond line of its
/// parent: the one neighbour on the large side, when that parent is
/// two-connected, acyclic and not an E/Z endpoint. The mirror keeps every
/// bond length and the angle at the parent.
fn flip_at_parent(
    mol: &Molecule,
    atom: AtomIdx,
    placed: &[Option<Point>],
    limit: usize,
    ez_endpoints: &HashSet<AtomIdx>,
) -> Option<Vec<Option<Point>>> {
    let mut large = mol
        .neighbors(atom)
        .map(|(n, _)| n)
        .filter(|&n| side(mol, atom, n, limit).is_none());
    let parent = large.next()?;
    if large.next().is_some() || mol.degree(parent) != 2 || ez_endpoints.contains(&parent) {
        return None;
    }
    let grand = mol.neighbors(parent).map(|(n, _)| n).find(|&n| n != atom)?;
    let group = side(mol, parent, atom, limit)?;
    let (p, g) = (placed[parent.0 as usize]?, placed[grand.0 as usize]?);
    let (ux, uy) = (p.x - g.x, p.y - g.y);
    let norm = (ux * ux + uy * uy).sqrt();
    if norm < 1e-9 {
        return None;
    }
    let (ux, uy) = (ux / norm, uy / norm);
    let mut trial = placed.to_vec();
    for &m in &group {
        let q = placed[m.0 as usize]?;
        let (dx, dy) = (q.x - p.x, q.y - p.y);
        let along = dx * ux + dy * uy;
        let (rx, ry) = (2.0 * along * ux - dx, 2.0 * along * uy - dy);
        trial[m.0 as usize] = Some(Point::new(p.x + rx, p.y + ry));
    }
    Some(trial)
}

/// The turn of one or two branches at `atom` that opens its fork in
/// `placed` with no more clashes or crossings than `base`: fewest atoms
/// moved, then the widest fork.
fn widest_turn(
    mol: &Molecule,
    atom: AtomIdx,
    placed: &[Option<Point>],
    limit: usize,
    base: (usize, usize),
    counts: &DefectCount<'_>,
) -> Option<Vec<Option<Point>>> {
    let o = placed[atom.0 as usize]?;
    let neighbours: Vec<AtomIdx> = mol.neighbors(atom).map(|(n, _)| n).collect();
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
        add_fallback_moves(pass, &neighbours, &sides, dir, &mut moves);
        for mv in std::mem::take(&mut moves) {
            if mv.iter().any(|&(k, _)| sides[k].is_none()) {
                continue;
            }
            let mut trial = placed.to_vec();
            let mut size = 0;
            for &(k, target) in &mv {
                let moved = sides[k].as_ref().unwrap();
                size += moved.len();
                let (s, c) = (target - dir(neighbours[k])).dsin_cos();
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
            if clash > base.0 || cross > base.1 {
                continue;
            }
            if best
                .as_ref()
                .is_none_or(|(bg, bn, _)| (size, -g) < (*bn, -*bg))
            {
                best = Some((g, size, trial));
            }
        }
    }
    best.map(|(_, _, trial)| trial)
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
    fn finished_layout_widening_checks_input_and_opens_a_fork() {
        let mol = chematic_smiles::parse("CC(C)C").unwrap();
        let original = Layout {
            coords: vec![
                Point::new(-40., 0.),
                Point::new(0., 0.),
                Point::new(40., 0.),
                Point::new(28.284, 28.284),
            ],
        };
        let mut widened = Layout {
            coords: original.coords.clone(),
        };
        assert!(widen_layout_narrow_forks(&mol, &mut widened));
        let placed: Vec<_> = widened.coords.iter().copied().map(Some).collect();
        assert!(min_gap(&mol, AtomIdx(1), &placed) >= NARROW);
        let mut short = Layout {
            coords: original.coords[..3].to_vec(),
        };
        let before = short.coords.clone();
        assert!(!widen_layout_narrow_forks(&mol, &mut short));
        assert_eq!(short.coords, before);
        let mut nonfinite = Layout {
            coords: original.coords.clone(),
        };
        nonfinite.coords[0].x = f64::NAN;
        assert!(!widen_layout_narrow_forks(&mol, &mut nonfinite));
        assert!(nonfinite.coords[0].x.is_nan());
        let disconnected = chematic_smiles::parse("C.C").unwrap();
        let mut disconnected_layout = Layout {
            coords: vec![Point::new(0., 0.), Point::new(1., 0.)],
        };
        assert!(!widen_layout_narrow_forks(
            &disconnected,
            &mut disconnected_layout
        ));
    }

    #[test]
    fn unrelated_carbonyl_can_widen_when_another_component_has_declared_ez() {
        let mol = chematic_smiles::parse("F/C=C/F.CC(=O)C").unwrap();
        let mut placed: Vec<Option<Point>> = [
            (-200., 40.),
            (-160., 0.),
            (-120., 0.),
            (-80., -40.),
            (-40., 0.),
            (0., 0.),
            (40., 0.),
            (28.284, 28.284),
        ]
        .into_iter()
        .map(|(x, y)| Some(Point::new(x, y)))
        .collect();
        assert!(!alkene::direction_facts(&mol).is_empty());
        assert!(min_gap(&mol, AtomIdx(5), &placed) < NARROW);
        let old_alkene = placed[..4].to_vec();
        widen_narrow_forks(
            &mol,
            &[AtomIdx(4), AtomIdx(5), AtomIdx(6), AtomIdx(7)],
            &mut placed,
        );
        assert!(min_gap(&mol, AtomIdx(5), &placed) >= NARROW);
        assert_eq!(&placed[..4], old_alkene.as_slice());
    }

    #[test]
    fn declared_alkene_endpoint_is_not_rotated() {
        let mol = chematic_smiles::parse("F/C(Cl)=C/F").unwrap();
        let mut placed: Vec<Option<Point>> = [
            (-40., 0.),
            (0., 0.),
            (28.284, 28.284),
            (40., 0.),
            (80., -30.),
        ]
        .into_iter()
        .map(|(x, y)| Some(Point::new(x, y)))
        .collect();
        assert!(!alkene::direction_facts(&mol).is_empty());
        assert!(min_gap(&mol, AtomIdx(1), &placed) < NARROW);
        let before = placed.clone();
        let atoms: Vec<_> = mol.atoms().map(|(idx, _)| idx).collect();
        widen_narrow_forks(&mol, &atoms, &mut placed);
        assert_eq!(placed, before);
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
    fn boxed_in_isopropoxy_flips_and_opens() {
        let smi = "CC(C)Oc1cccc(-n2c(CCc3c[nH]c4cc(Br)ccc34)nc3ccccc3c2=O)c1";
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

    #[test]
    fn flip_needs_a_two_connected_acyclic_parent() {
        // Parent C is three-connected: no flip.
        let mol = chematic_smiles::parse("CC(C)C(C)CCCC").unwrap();
        let placed: Vec<_> = compute_layout(&mol).coords.into_iter().map(Some).collect();
        assert!(flip_at_parent(&mol, AtomIdx(1), &placed, 5, &HashSet::default()).is_none());
        // Ether parent: mirrored group keeps the bond lengths.
        let mol = chematic_smiles::parse("CC(C)OCCCCC").unwrap();
        let placed: Vec<_> = compute_layout(&mol).coords.into_iter().map(Some).collect();
        let flipped = flip_at_parent(&mol, AtomIdx(1), &placed, 5, &HashSet::default()).unwrap();
        let d = |p: &[Option<Point>], a: usize, b: usize| {
            let (x, y) = (p[a].unwrap(), p[b].unwrap());
            ((x.x - y.x).powi(2) + (x.y - y.y).powi(2)).sqrt()
        };
        assert!((d(&flipped, 1, 3) - d(&placed, 1, 3)).abs() < 1e-9);
        assert!((d(&flipped, 0, 1) - d(&placed, 0, 1)).abs() < 1e-9);
        assert_eq!(flipped[4], placed[4]);
        let ez: HashSet<AtomIdx> = [AtomIdx(3)].into_iter().collect();
        assert!(flip_at_parent(&mol, AtomIdx(1), &placed, 5, &ez).is_none());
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
