//! Last-pass refinement of macrocycle drawings that still have defects.
//!
//! The rule-based layout draws a large ring as a regular polygon, which can
//! leave substituents on top of each other or stretch the bonds of a bridged
//! system. For a component with a ring of [`MIN_RING`] atoms or more that has
//! such defects, bond lengths and angles are relaxed by gradient descent from
//! the existing drawing. The result is used only when it has strictly fewer
//! defects, no more narrow angles, and every double bond keeps its sides.
//! Only `+ - * /` and square roots are used, so coordinates are reproducible.

use chematic_core::{AtomIdx, BondOrder, Molecule};

use super::{BOND_LEN, Point};

/// Smallest ring treated as a macrocycle.
const MIN_RING: usize = 12;
/// Larger components are left as drawn (the refinement is quadratic).
const MAX_ATOMS: usize = 250;
const ITERATIONS: usize = 200;
/// Defects are re-counted this often, to stop as soon as none are left.
const CHECK_EVERY: usize = 20;
const STEP: f64 = 0.15;
/// Unrelated atoms closer than this (in bonds) push each other apart.
const REPEL: f64 = 0.8;

/// The component with atoms numbered 0.., coordinates in bond lengths.
struct Graph {
    bonds: Vec<(usize, usize)>,
    adjacent: Vec<Vec<usize>>,
    /// Atom quadruples `(x, a, b, y)` with `a=b` double.
    torsions: Vec<[usize; 4]>,
}

/// Clashes, crossings and uneven bonds, then angles under 40 degrees.
type Score = (usize, usize);

pub(super) fn refine(
    mol: &Molecule,
    atoms: &[AtomIdx],
    bonds: &[(AtomIdx, AtomIdx)],
    rings: &[Vec<AtomIdx>],
    placed: &mut [Option<Point>],
) {
    let n = atoms.len();
    if n > MAX_ATOMS || !rings.iter().any(|ring| ring.len() >= MIN_RING) {
        return;
    }
    let Some(mut x) = atoms
        .iter()
        .map(|a| placed[a.0 as usize])
        .collect::<Option<Vec<Point>>>()
    else {
        return;
    };
    let graph = Graph::new(mol, atoms, bonds);
    let unit = graph.median_bond(&x);
    if unit <= 0.0 {
        return;
    }
    for p in &mut x {
        *p = Point::new(p.x / unit, p.y / unit);
    }
    let start = graph.score(&x);
    if start.0 == 0 {
        return;
    }
    let sides = graph.sides(&x);
    let Some(best) = graph.search(x, start, &sides) else {
        return;
    };
    for (atom, p) in atoms.iter().zip(best) {
        placed[atom.0 as usize] = Some(Point::new(p.x * BOND_LEN, p.y * BOND_LEN));
    }
}

impl Graph {
    fn new(mol: &Molecule, atoms: &[AtomIdx], bonds: &[(AtomIdx, AtomIdx)]) -> Self {
        let mut local = vec![usize::MAX; mol.atom_count()];
        for (i, a) in atoms.iter().enumerate() {
            local[a.0 as usize] = i;
        }
        let bonds: Vec<(usize, usize)> = bonds
            .iter()
            .map(|(a, b)| (local[a.0 as usize], local[b.0 as usize]))
            .collect();
        let mut adjacent = vec![Vec::new(); atoms.len()];
        for &(a, b) in &bonds {
            adjacent[a].push(b);
            adjacent[b].push(a);
        }
        let mut torsions = Vec::new();
        for (_, bond) in mol.bonds() {
            let (a, b) = (local[bond.atom1.0 as usize], local[bond.atom2.0 as usize]);
            if bond.order != BondOrder::Double || a == usize::MAX || b == usize::MAX {
                continue;
            }
            for &x in adjacent[a].iter().filter(|&&x| x != b) {
                for &y in adjacent[b].iter().filter(|&&y| y != a) {
                    torsions.push([x, a, b, y]);
                }
            }
        }
        Self {
            bonds,
            adjacent,
            torsions,
        }
    }

    fn median_bond(&self, x: &[Point]) -> f64 {
        let mut lengths: Vec<f64> = self.bonds.iter().map(|&(a, b)| x[a].dist(&x[b])).collect();
        lengths.sort_by(f64::total_cmp);
        lengths.get(lengths.len() / 2).copied().unwrap_or(0.0)
    }

    /// Whether `x` and `y` lie on the same side of each double bond.
    fn sides(&self, x: &[Point]) -> Vec<bool> {
        self.torsions
            .iter()
            .map(|&[p, a, b, q]| turn(x[a], x[b], x[p]) * turn(x[a], x[b], x[q]) > 0.0)
            .collect()
    }

    fn score(&self, x: &[Point]) -> Score {
        let mut defects = 0;
        for i in 0..x.len() {
            defects += (i + 1..x.len())
                .filter(|&j| x[i].dist(&x[j]) < 0.5 && !self.adjacent[i].contains(&j))
                .count();
        }
        for (k, &(a, b)) in self.bonds.iter().enumerate() {
            let length = x[a].dist(&x[b]);
            defects += usize::from(!(0.75..=1.25).contains(&length));
            defects += self.bonds[k + 1..]
                .iter()
                .filter(|&&(c, d)| {
                    a != c && a != d && b != c && b != d && cross(x[a], x[b], x[c], x[d])
                })
                .count();
        }
        let narrow = (0..x.len()).filter(|&v| self.is_narrow(x, v)).count();
        (defects, narrow)
    }

    fn is_narrow(&self, x: &[Point], v: usize) -> bool {
        const COS_40: f64 = 0.766_044_443_118_978;
        let around = &self.adjacent[v];
        around.iter().enumerate().any(|(i, &a)| {
            around[i + 1..].iter().any(|&b| {
                let (ux, uy) = (x[a].x - x[v].x, x[a].y - x[v].y);
                let (wx, wy) = (x[b].x - x[v].x, x[b].y - x[v].y);
                let norm = ((ux * ux + uy * uy) * (wx * wx + wy * wy)).sqrt();
                ux * wx + uy * wy > COS_40 * norm
            })
        })
    }

    /// Target distances and weights: bonds at 1, second neighbours at their
    /// present distance but not under 1.2, other pairs weightless.
    fn springs(&self, x: &[Point]) -> Vec<(f64, f64)> {
        let n = x.len();
        let mut springs = vec![(0.0, 0.0); n * n];
        for (v, around) in self.adjacent.iter().enumerate() {
            for &a in around {
                springs[v * n + a] = (1.0, 1.0);
            }
            for &a in around {
                for &b in around {
                    if a != b && !self.adjacent[a].contains(&b) {
                        springs[a * n + b] = (x[a].dist(&x[b]).max(1.2), 0.3);
                    }
                }
            }
        }
        springs
    }

    /// The first drawing along the descent with the fewest defects, if it
    /// beats `start`.
    fn search(&self, mut x: Vec<Point>, start: Score, sides: &[bool]) -> Option<Vec<Point>> {
        let springs = self.springs(&x);
        let mut best: Option<(usize, Vec<Point>)> = None;
        for iteration in 1..=ITERATIONS {
            x = descend(&x, &springs);
            if iteration % CHECK_EVERY != 0 {
                continue;
            }
            let score = self.score(&x);
            let beats = best.as_ref().map_or(start.0, |(defects, _)| *defects);
            if score.0 < beats && score.1 <= start.1 && self.sides(&x) == sides {
                best = Some((score.0, x.clone()));
                if score.0 == 0 {
                    break;
                }
            }
        }
        best.map(|(_, x)| x)
    }
}

/// One gradient step on the spring and repulsion terms.
fn descend(x: &[Point], springs: &[(f64, f64)]) -> Vec<Point> {
    let n = x.len();
    (0..n)
        .map(|i| {
            let (mut gx, mut gy) = (0.0, 0.0);
            for j in (0..n).filter(|&j| j != i) {
                let (dx, dy) = (x[i].x - x[j].x, x[i].y - x[j].y);
                let d = (dx * dx + dy * dy).sqrt();
                let (target, weight) = springs[i * n + j];
                let force = if weight > 0.0 {
                    weight * (d - target)
                } else if d < REPEL {
                    0.5 * (d - REPEL)
                } else {
                    continue;
                };
                if d > 1e-9 {
                    gx += force * dx / d;
                    gy += force * dy / d;
                }
            }
            Point::new(x[i].x - STEP * gx, x[i].y - STEP * gy)
        })
        .collect()
}

/// Which side of the line `a`-`b` the point `p` is on.
fn turn(a: Point, b: Point, p: Point) -> f64 {
    (b.x - a.x) * (p.y - a.y) - (b.y - a.y) * (p.x - a.x)
}

fn cross(a: Point, b: Point, c: Point, d: Point) -> bool {
    turn(a, b, c) * turn(a, b, d) < -1e-9 && turn(c, d, a) * turn(c, d, b) < -1e-9
}
