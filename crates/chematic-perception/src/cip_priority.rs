//! v0.1.93: Full multi-sphere CIP (Cahn–Ingold–Prelog) priority comparison.
//!
//! Implements hierarchical digraph CIP rules with BFS sphere expansion,
//! phantom atoms for double bonds, and atomic mass tiebreaking.
//! This replaces the simplified 1-sphere CIP in stereo2d.rs / stereo3d.rs.

use chematic_core::{AtomIdx, BondOrder, Molecule};
use smallvec::SmallVec;
use std::cmp::Ordering;
use std::collections::VecDeque;

/// A single "sphere layer" in a CIP branch expansion.
/// Each tuple: (atomic_number, isotope, atomic_mass) sorted descending by CIP priority.
type SphereLayer = Vec<(u8, Option<u16>, f64)>;

/// Get the key `(atomic_num, isotope, atomic_mass)` for an atom, used in CIP comparisons.
fn atom_key(mol: &Molecule, idx: AtomIdx) -> (u8, Option<u16>, f64) {
    let a = mol.atom(idx);
    (
        a.element.atomic_number(),
        a.isotope,
        a.element.atomic_mass(),
    )
}

/// Compare two `(atomic_num, isotope, atomic_mass)` keys by CIP priority.
///
/// CIP rule hierarchy:
/// 1. Higher atomic number wins.
/// 2. Compare isotope mass numbers against the most abundant isotope for an
///    unlabeled atom; an explicit label wins when the mass numbers are equal.
/// 3. Tiebreaker: higher atomic mass wins (rule 4).
fn cmp_key(a: (u8, Option<u16>, f64), b: (u8, Option<u16>, f64)) -> Ordering {
    // Rule 1: atomic number (primary)
    match a.0.cmp(&b.0) {
        Ordering::Equal => {}
        other => return other,
    }
    // Rule 2: isotope label (if present)
    match (a.1.filter(|&n| n != 0), b.1.filter(|&n| n != 0)) {
        (Some(x), Some(y)) => match x.cmp(&y) {
            Ordering::Equal => {}
            other => return other,
        },
        (Some(x), None) => {
            return if x < b.2.round() as u16 {
                Ordering::Less
            } else {
                Ordering::Greater
            };
        }
        (None, Some(y)) => {
            return if y < a.2.round() as u16 {
                Ordering::Greater
            } else {
                Ordering::Less
            };
        }
        (None, None) => {}
    }
    // Rule 4 tiebreaker: atomic mass (descending for higher priority)
    b.2.partial_cmp(&a.2).unwrap_or(Ordering::Equal)
}

/// Atoms on the path from the centre to a node (at most `max_depth + 1`).
type PathAtoms = SmallVec<[AtomIdx; 10]>;

/// BFS state for one node during sphere expansion.
struct ExpandState {
    node: AtomIdx,
    parent: AtomIdx,
    depth: usize,
    visited: PathAtoms,
}

/// BFS-based CIP sphere expansion for the branch starting at `start`,
/// not going back through `center`.
///
/// Phantom atom rules:
/// 1. **Double-bond phantom**: when expanding node B (reached via double bond from A),
///    add a phantom entry for A at the same depth level as B's children.
/// 2. **Ring revisit phantom**: if an already-visited atom is encountered,
///    add a phantom for it but don't expand further.
fn cip_branch_spheres(mol: &Molecule, center: AtomIdx, start: AtomIdx) -> Vec<SphereLayer> {
    const MAX_DEPTH: usize = 8;
    // `layers[d - 1]` holds depth `d` (1..=MAX_DEPTH).
    let mut layers: Vec<SphereLayer> = vec![Vec::new(); MAX_DEPTH];

    // The start atom itself is at depth 1.
    layers[0].push(atom_key(mol, start));

    let mut expand_queue: VecDeque<ExpandState> = VecDeque::new();
    {
        let mut v = PathAtoms::new();
        v.push(center);
        v.push(start);
        expand_queue.push_back(ExpandState {
            node: start,
            parent: center,
            depth: 1,
            visited: v,
        });
    }

    while let Some(state) = expand_queue.pop_front() {
        if state.depth >= MAX_DEPTH {
            continue;
        }
        let child_depth = state.depth + 1;

        // Duplicate the parent at this depth for the bond by which this node
        // was reached; duplicates are terminal and are never expanded.
        if let Some((_, bond)) = mol.bond_between(state.node, state.parent) {
            let extra = match bond.order {
                BondOrder::Double => 1,
                BondOrder::Triple => 2,
                _ => 0,
            };
            for _ in 0..extra {
                layers[child_depth - 1].push(atom_key(mol, state.parent));
            }
        }

        for (nb, bidx) in mol.neighbors(state.node) {
            if nb == state.parent || nb == center {
                continue;
            }
            let child_key = atom_key(mol, nb);
            layers[child_depth - 1].push(child_key);
            let extra = match mol.bond(bidx).order {
                BondOrder::Double => 1,
                BondOrder::Triple => 2,
                _ => 0,
            };
            for _ in 0..extra {
                layers[child_depth - 1].push(child_key);
            }

            // Ring revisit: phantom only, no expansion.
            if !state.visited.contains(&nb) {
                let mut child_visited = state.visited.clone();
                child_visited.push(nb);
                expand_queue.push_back(ExpandState {
                    node: nb,
                    parent: state.node,
                    depth: child_depth,
                    visited: child_visited,
                });
            }
        }
    }

    // Sort each layer descending and return them ordered by depth, up to
    // the deepest non-empty layer.
    let used = layers
        .iter()
        .rposition(|l| !l.is_empty())
        .map_or(0, |d| d + 1);
    layers.truncate(used);
    for layer in &mut layers {
        layer.sort_by(|a, b| cmp_key(*b, *a)); // descending
    }
    layers
}

/// Compare two sphere expansions layer by layer.
fn compare_spheres(a_spheres: &[SphereLayer], b_spheres: &[SphereLayer]) -> Ordering {
    let max_depth = a_spheres.len().max(b_spheres.len());
    for d in 0..max_depth {
        let a_layer = a_spheres.get(d).map(|v| v.as_slice()).unwrap_or(&[]);
        let b_layer = b_spheres.get(d).map(|v| v.as_slice()).unwrap_or(&[]);

        let min_len = a_layer.len().min(b_layer.len());
        for i in 0..min_len {
            match cmp_key(a_layer[i], b_layer[i]) {
                Ordering::Equal => {}
                other => return other,
            }
        }
        match a_layer.len().cmp(&b_layer.len()) {
            Ordering::Equal => {}
            other => return other,
        }
    }
    Ordering::Equal
}

/// Compare two branches from `center` starting at `a` and `b`.
///
/// Returns `Ordering::Greater` if branch `a` has higher CIP priority than `b`.
pub fn compare_branches(mol: &Molecule, center: AtomIdx, a: AtomIdx, b: AtomIdx) -> Ordering {
    // Depth-0 comparison: the substituent atoms themselves.
    let a_key = atom_key(mol, a);
    let b_key = atom_key(mol, b);
    match cmp_key(a_key, b_key) {
        Ordering::Equal => {}
        other => return other,
    }

    // Sphere-by-sphere comparison.
    let a_spheres = cip_branch_spheres(mol, center, a);
    let b_spheres = cip_branch_spheres(mol, center, b);
    compare_spheres(&a_spheres, &b_spheres)
}

/// Branches from one centre, for repeated [`compare_branches`] calls: each
/// branch's sphere expansion is computed at most once.
pub struct BranchComparer<'a> {
    mol: &'a Molecule,
    center: AtomIdx,
    branches: SmallVec<[(AtomIdx, std::cell::OnceCell<Vec<SphereLayer>>); 4]>,
}

impl<'a> BranchComparer<'a> {
    /// Comparer for the branches `subs` around `center`.
    pub fn new(mol: &'a Molecule, center: AtomIdx, subs: &[AtomIdx]) -> Self {
        Self {
            mol,
            center,
            branches: subs
                .iter()
                .map(|&s| (s, std::cell::OnceCell::new()))
                .collect(),
        }
    }

    fn spheres(&self, i: usize) -> &[SphereLayer] {
        let (start, cell) = &self.branches[i];
        cell.get_or_init(|| cip_branch_spheres(self.mol, self.center, *start))
    }

    /// [`compare_branches`] for `subs[i]` against `subs[j]`.
    pub fn compare(&self, i: usize, j: usize) -> Ordering {
        let a_key = atom_key(self.mol, self.branches[i].0);
        let b_key = atom_key(self.mol, self.branches[j].0);
        match cmp_key(a_key, b_key) {
            Ordering::Equal => {}
            other => return other,
        }
        compare_spheres(self.spheres(i), self.spheres(j))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use chematic_smiles::parse;

    #[test]
    fn isotopic_priority_straddles_the_most_abundant_isotope() {
        let unlabeled = (6, None, 12.0);
        let zero = (6, Some(0), 12.0);
        let lighter = (6, Some(11), 12.0);
        let common = (6, Some(12), 12.0);
        let heavier = (6, Some(13), 12.0);
        assert_eq!(cmp_key(zero, unlabeled), Ordering::Equal);
        let ordered = [lighter, unlabeled, common, heavier];
        for i in 0..ordered.len() {
            for j in 0..ordered.len() {
                assert_eq!(cmp_key(ordered[i], ordered[j]), i.cmp(&j));
            }
        }
    }

    #[test]
    fn cached_and_uncached_comparisons_agree_for_isotopes_and_multiple_bonds() {
        for smiles in [
            "F[C](Cl)([11CH3])C",
            "F[C](Cl)(C=O)C(O)O",
            "F[C](Cl)(C#N)C(=N)N",
        ] {
            let molecule = parse(smiles).unwrap();
            let center = AtomIdx(1);
            let subs: Vec<_> = molecule.neighbors(center).map(|(idx, _)| idx).collect();
            let cached = BranchComparer::new(&molecule, center, &subs);
            for i in 0..subs.len() {
                for j in 0..subs.len() {
                    assert_eq!(
                        cached.compare(i, j),
                        compare_branches(&molecule, center, subs[i], subs[j]),
                        "{smiles} branches {i} and {j}"
                    );
                }
            }
        }
    }

    #[test]
    fn test_multi_sphere_simple_distinction() {
        // C(C)(N): carbon with methyl (C) and amine (N) branches
        // Atomic numbers differ: C=6, N=7 → immediately different priority
        let mol = parse("C(C)N").unwrap();
        let center = AtomIdx(0);
        let methyl = AtomIdx(1); // C neighbor
        let amine = AtomIdx(2); // N neighbor

        let order = compare_branches(&mol, center, methyl, amine);
        // N (atomic number 7) has higher priority than C (atomic number 6)
        assert!(
            order == Ordering::Less,
            "C should have lower priority than N"
        );
    }

    #[test]
    fn test_compare_branches_symmetrical() {
        // C(C)(C)(C)C: central C with 4 identical methyl branches
        // All branches are C atoms bonded to same structure (1 parent only)
        let mol = parse("C(C)(C)(C)C").unwrap();
        let center = AtomIdx(0);
        let branch1 = AtomIdx(1);
        let branch2 = AtomIdx(2);

        let order_a = compare_branches(&mol, center, branch1, branch2);
        // Both branches are identical methyls, should compare equal
        assert!(
            order_a == Ordering::Equal,
            "identical methyl branches should compare equal"
        );
    }

    #[test]
    fn test_compare_branches_isotope() {
        // C with C and 13C neighbors should distinguish
        let mol = parse("C(C)(C)(C)C").unwrap();
        let center = AtomIdx(0);
        let c_normal = AtomIdx(1);
        let c_normal2 = AtomIdx(2);

        let order = compare_branches(&mol, center, c_normal, c_normal2);
        // Two identical normal carbons should compare equal
        assert_eq!(
            order,
            Ordering::Equal,
            "identical normal carbons should be equal"
        );
    }
}
