//! Last-resort layout for ring double bonds whose E/Z no other layout shows.
//!
//! Several ring double bonds in one medium ring can need a shape that neither
//! a regular polygon nor moving single atoms reaches. All atom positions are
//! then relaxed together from fixed pseudo-random starts, with terms for bond
//! length, non-bonded distance and the side of each double-bond substituent.

use chematic_core::{AtomIdx, BondIdx, Molecule};

use super::ez_marker::marked_substituent;

const BOND: f64 = 1.5;
/// Larger molecules keep the drawing they have.
const MAX_ATOMS: usize = 96;
const STARTS: u64 = 48;
const STEPS: usize = 600;
/// Height (Å) each substituent is pushed to from its double-bond axis.
const HEIGHT: f64 = 0.5;

/// Atoms `a` and `c` lie on the same side of the axis `p`->`q` when `same`
/// is true, on opposite sides otherwise.
struct Side {
    p: usize,
    q: usize,
    a: usize,
    c: usize,
    same: bool,
}

/// Sides that `bonds` require, including the unmarked substituent of an end,
/// which must sit across the axis from the marked one.
fn sides(mol: &Molecule, bonds: &[BondIdx]) -> Vec<Side> {
    let mut out = Vec::new();
    for &bond in bonds {
        let (p, q) = (mol.bond(bond).atom1, mol.bond(bond).atom2);
        let (Some((a, up_a)), Some((c, up_c))) =
            (marked_substituent(mol, p, q), marked_substituent(mol, q, p))
        else {
            continue;
        };
        let mut push = |x: AtomIdx, y: AtomIdx, same| {
            out.push(Side {
                p: p.0 as usize,
                q: q.0 as usize,
                a: x.0 as usize,
                c: y.0 as usize,
                same,
            });
        };
        push(a, c, up_a == up_c);
        for (end, partner, marked) in [(p, q, a), (q, p, c)] {
            for (other, _) in mol.neighbors(end) {
                if other != partner && other != marked {
                    push(marked, other, false);
                }
            }
        }
    }
    out
}

struct Problem {
    bonds: Vec<(usize, usize)>,
    /// Pairs without a bond.
    apart: Vec<(usize, usize)>,
    sides: Vec<Side>,
}

/// Signed distance of atom `x` from the axis `p`->`q`, the unit normal of the
/// axis and the position of `x` along it (0 at `p`, 1 at `q`).
fn height(xy: &[(f64, f64)], p: usize, q: usize, x: usize) -> (f64, (f64, f64), f64) {
    let axis = (xy[q].0 - xy[p].0, xy[q].1 - xy[p].1);
    let len = axis.0.hypot(axis.1) + 1e-9;
    let normal = (-axis.1 / len, axis.0 / len);
    let rel = (xy[x].0 - xy[p].0, xy[x].1 - xy[p].1);
    (
        rel.0 * normal.0 + rel.1 * normal.1,
        normal,
        (rel.0 * axis.0 + rel.1 * axis.1) / (len * len),
    )
}

impl Problem {
    fn gradient(&self, xy: &[(f64, f64)], grad: &mut [(f64, f64)]) {
        grad.fill((0.0, 0.0));
        let mut pair = |i: usize, j: usize, scale: &dyn Fn(f64) -> f64| {
            let d = (xy[i].0 - xy[j].0, xy[i].1 - xy[j].1);
            let len = d.0.hypot(d.1) + 1e-9;
            let k = scale(len) / len;
            grad[i].0 += k * d.0;
            grad[i].1 += k * d.1;
            grad[j].0 -= k * d.0;
            grad[j].1 -= k * d.1;
        };
        for &(i, j) in &self.bonds {
            pair(i, j, &|len| 2.0 * (len - BOND));
        }
        for &(i, j) in &self.apart {
            pair(i, j, &|len| -(2.1 - len).max(0.0));
        }
        for side in &self.sides {
            let (ha, _, _) = height(xy, side.p, side.q, side.a);
            let (hc, _, _) = height(xy, side.p, side.q, side.c);
            let sign = if side.same { 1.0 } else { -1.0 };
            let cost = |t: f64| {
                (HEIGHT - t * ha).max(0.0).powi(2) + (HEIGHT - t * sign * hc).max(0.0).powi(2)
            };
            // The cheaper of the two half-planes for `a`.
            let t = if cost(1.0) <= cost(-1.0) { 1.0 } else { -1.0 };
            for (atom, want) in [(side.a, t), (side.c, t * sign)] {
                let (h, normal, along) = height(xy, side.p, side.q, atom);
                let short = (HEIGHT - want * h).max(0.0);
                let g = (
                    -6.0 * short * want * normal.0,
                    -6.0 * short * want * normal.1,
                );
                grad[atom].0 += g.0;
                grad[atom].1 += g.1;
                grad[side.p].0 -= g.0 * (1.0 - along);
                grad[side.p].1 -= g.1 * (1.0 - along);
                grad[side.q].0 -= g.0 * along;
                grad[side.q].1 -= g.1 * along;
            }
        }
    }

    /// All sides hold, bonds are 1.25-1.75 Å and other atoms at least 1.5 Å
    /// apart.
    fn accepts(&self, xy: &[(f64, f64)]) -> bool {
        let dist = |&(i, j): &(usize, usize)| (xy[i].0 - xy[j].0).hypot(xy[i].1 - xy[j].1);
        self.sides.iter().all(|s| {
            let ha = height(xy, s.p, s.q, s.a).0;
            let hc = height(xy, s.p, s.q, s.c).0;
            ha.abs() > 0.1 && hc.abs() > 0.1 && ((ha > 0.0) == (hc > 0.0)) == s.same
        }) && self.bonds.iter().all(|b| (1.25..=1.75).contains(&dist(b)))
            && self.apart.iter().all(|p| dist(p) >= 1.5)
    }
}

/// SplitMix64, as a number in [-1, 1).
fn uniform(state: &mut u64) -> f64 {
    *state = state.wrapping_add(0x9e37_79b9_7f4a_7c15);
    let mut z = *state;
    z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
    z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
    z ^= z >> 31;
    (z >> 11) as f64 / (1u64 << 52) as f64 - 1.0
}

/// Coordinates (Å) showing the declared geometry of every bond in `bonds`,
/// searched from `start`. `None` when no start reaches one.
pub(super) fn layout(
    mol: &Molecule,
    start: &[(f64, f64)],
    bonds: &[BondIdx],
) -> Option<Vec<(f64, f64)>> {
    let n = mol.atom_count();
    if n > MAX_ATOMS || start.len() < n {
        return None;
    }
    let problem = Problem {
        bonds: mol
            .bonds()
            .map(|(_, b)| (b.atom1.0 as usize, b.atom2.0 as usize))
            .collect(),
        apart: (0..n)
            .flat_map(|i| (i + 1..n).map(move |j| (i, j)))
            .filter(|&(i, j)| {
                mol.bond_between(AtomIdx(i as u32), AtomIdx(j as u32))
                    .is_none()
            })
            .collect(),
        sides: sides(mol, bonds),
    };
    let mut grad = vec![(0.0, 0.0); n];
    for seed in 0..STARTS {
        let mut state = seed;
        let spread = [0.0, 0.8, 1.6, 2.4][(seed % 4) as usize];
        let mut xy: Vec<(f64, f64)> = start[..n]
            .iter()
            .map(|&(x, y)| {
                (
                    x + spread * uniform(&mut state),
                    y + spread * uniform(&mut state),
                )
            })
            .collect();
        let mut velocity = vec![(0.0, 0.0); n];
        for _ in 0..STEPS {
            problem.gradient(&xy, &mut grad);
            for ((p, v), g) in xy.iter_mut().zip(&mut velocity).zip(&grad) {
                v.0 = 0.85 * v.0 - 0.03 * g.0.clamp(-5.0, 5.0);
                v.1 = 0.85 * v.1 - 0.03 * g.1.clamp(-5.0, 5.0);
                p.0 += v.0;
                p.1 += v.1;
            }
        }
        if problem.accepts(&xy) {
            return Some(xy);
        }
    }
    None
}

#[cfg(test)]
mod tests {
    use super::*;
    use chematic_smiles::{canonical_smiles, parse};

    /// CIPVS VS293: three ring double bonds in a bridged medium ring, which
    /// no other layout shows.
    const BRIDGED: &str = "C=12/CC\\C=C3/C[C@@H](C2)CC(=C\\CC3)/CC/C1";

    #[test]
    fn ring_double_bonds_no_other_layout_shows_survive_a_mol_block() {
        let mol = parse(BRIDGED).unwrap();
        let block = crate::write_mol(&mol, &Default::default());
        let (read, _) = crate::parse_mol(&block).unwrap();
        assert_eq!(canonical_smiles(&read), canonical_smiles(&mol));
    }

    #[test]
    fn a_layout_is_refused_for_a_large_molecule_and_keeps_a_trans_bond_trans() {
        let mol = parse("F/C=C/F").unwrap();
        let bonds: Vec<BondIdx> = mol.bonds().map(|(i, _)| i).collect();
        let start = [(0.0, 0.0), (1.5, 0.0), (2.25, 1.3), (3.75, 1.3)];
        let xy = layout(&mol, &start, &bonds).unwrap();
        assert!(height(&xy, 1, 2, 0).0 * height(&xy, 1, 2, 3).0 < 0.0);
        let chain = parse(&"C".repeat(MAX_ATOMS + 1)).unwrap();
        assert!(layout(&chain, &vec![(0.0, 0.0); MAX_ATOMS + 1], &[]).is_none());
    }
}
