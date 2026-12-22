//! Two substituents of a double bond that are the same graph but carry
//! different E/Z further out (CIP Validation Suite VS191).

use std::cmp::Ordering;

use chematic_core::{AtomIdx, BondOrder, Molecule};

use crate::cip_priority::compare_branches;

/// Whether the drawn E/Z of double bonds beyond `a` and `b` tells the two
/// substituents of `end` apart. Only open-chain branches are compared; any
/// ring, unknown mark or unreadable geometry answers `false`, leaving the
/// branches equivalent.
pub(super) fn branches_differ_by_ez(
    mol: &Molecule,
    coords: &[(f64, f64)],
    end: AtomIdx,
    a: AtomIdx,
    b: AtomIdx,
) -> bool {
    matches!(
        (
            signature(mol, coords, end, a),
            signature(mol, coords, end, b)
        ),
        (Some(x), Some(y)) if x != y
    )
}

/// `(depth, is cis)` for every stereogenic double bond in the branch at `root`,
/// sorted, with "cis" measured between the higher-priority substituents.
fn signature(
    mol: &Molecule,
    coords: &[(f64, f64)],
    end: AtomIdx,
    root: AtomIdx,
) -> Option<Vec<(usize, bool)>> {
    let mut seen = vec![false; mol.atom_count()];
    seen[end.0 as usize] = true;
    seen[root.0 as usize] = true;
    let mut queue = vec![(root, end, 0usize)];
    let mut head = 0;
    let mut out = Vec::new();
    while let Some(&(atom, parent, depth)) = queue.get(head) {
        head += 1;
        for (next, bond) in mol.neighbors(atom) {
            if next == parent {
                continue;
            }
            if std::mem::replace(&mut seen[next.0 as usize], true) {
                return None;
            }
            queue.push((next, atom, depth + 1));
            if mol.bond(bond).order != BondOrder::Double {
                continue;
            }
            if mol.bond_stereo_is_unspecified(bond) {
                return None;
            }
            let (Some(near), Some(far)) = (
                reference_side(mol, coords, atom, next, atom, next)?,
                reference_side(mol, coords, next, atom, atom, next)?,
            ) else {
                continue;
            };
            out.push((depth, near == far));
        }
    }
    out.sort_unstable();
    Some(out)
}

/// Which side of the `from`-`to` axis the higher-priority substituent of
/// `atom` lies on. `Some(None)` when `atom` has nothing to tell apart.
fn reference_side(
    mol: &Molecule,
    coords: &[(f64, f64)],
    atom: AtomIdx,
    other: AtomIdx,
    from: AtomIdx,
    to: AtomIdx,
) -> Option<Option<bool>> {
    let subs: Vec<AtomIdx> = mol
        .neighbors(atom)
        .map(|(n, _)| n)
        .filter(|&n| n != other)
        .collect();
    let top = match subs[..] {
        [] => return Some(None),
        [one] => one,
        [x, y] => match compare_branches(mol, atom, x, y) {
            Ordering::Greater => x,
            Ordering::Less => y,
            Ordering::Equal => return Some(None),
        },
        _ => return None,
    };
    let point = |i: AtomIdx| coords.get(i.0 as usize).copied();
    let (p, q, s, origin) = (point(from)?, point(to)?, point(top)?, point(atom)?);
    let cross = (q.0 - p.0) * (s.1 - origin.1) - (q.1 - p.1) * (s.0 - origin.0);
    (cross.abs() >= super::AXIS_EPS).then_some(Some(cross > 0.0))
}
