//! Atom maps between two molecules, enumerated in RDKit's order and stored
//! as differences.
//!
//! A molecule with explicit hydrogens can have hundreds of thousands of
//! symmetric atom maps, and neighbouring ones mostly differ in a few
//! hydrogens. [`AtomMaps`] therefore keeps, for each map, only the images from
//! the first atom that changed; [`AtomMaps::for_each`] replays them.

use super::super::mol::Mol;
use super::super::substruct::substruct_matches;

const UNMAPPED: usize = usize::MAX;

/// Atom maps of a query's atoms `0..n`, in enumeration order.
pub(super) struct AtomMaps {
    n: usize,
    /// Per map: the first atom whose image is stored, and the end of its
    /// images in `images`.
    maps: Vec<(u32, usize)>,
    images: Vec<u32>,
}

impl AtomMaps {
    pub(super) fn is_empty(&self) -> bool {
        self.maps.is_empty()
    }

    /// Append `map`, equal to the previous one before atom `first`.
    fn push(&mut self, first: usize, map: &[usize]) {
        self.images.extend(map[first..].iter().map(|&t| t as u32));
        self.maps.push((first as u32, self.images.len()));
    }

    /// Call `visit(first, map)` for every map in order: `map[i]` is the image
    /// of atom `i`, unchanged since the previous call for `i < first`.
    pub(super) fn for_each<E>(
        &self,
        mut visit: impl FnMut(usize, &[usize]) -> Result<(), E>,
    ) -> Result<(), E> {
        let mut map = vec![0; self.n];
        let mut start = 0;
        for &(first, end) in &self.maps {
            let first = first as usize;
            for (image, &stored) in map[first..].iter_mut().zip(&self.images[start..end]) {
                *image = stored as usize;
            }
            start = end;
            visit(first, &map)?;
        }
        Ok(())
    }

    /// Every match of `query` in `mol` that [`substruct_matches`] returns,
    /// in its order, at most `max_matches` of them (0: all).
    pub(super) fn find(
        mol: &Mol,
        query: &Mol,
        vc: &impl Fn(usize, usize) -> bool,
        ec: &impl Fn(usize, usize) -> bool,
        max_matches: usize,
    ) -> Self {
        let n = query.atoms.len();
        let mut found = AtomMaps {
            n,
            maps: Vec::new(),
            images: Vec::new(),
        };
        if n == mol.atoms.len() && query.bonds.len() == mol.bonds.len() {
            found.find_isomorphisms(mol, query, vc, ec, max_matches);
        } else {
            for m in substruct_matches(mol, query, vc, ec, max_matches) {
                let map: Vec<usize> = m.into_iter().map(|(_, t)| t).collect();
                found.push(0, &map);
            }
        }
        found
    }

    /// With as many atoms and bonds in both graphs, a match pairs all of
    /// them, so matched atoms have equal degrees and no bond of `mol` between
    /// matched atoms is left over. Testing that ends dead branches early; it
    /// removes no match, and the candidates are tried in VF2's order.
    fn find_isomorphisms(
        &mut self,
        mol: &Mol,
        query: &Mol,
        vc: &impl Fn(usize, usize) -> bool,
        ec: &impl Fn(usize, usize) -> bool,
        max_matches: usize,
    ) {
        let steps = search_order(query);
        if steps.is_empty() {
            return;
        }
        let mut map = vec![UNMAPPED; self.n];
        let mut used = vec![false; self.n];
        // The next candidate to try at each depth.
        let mut cursors = vec![0usize; steps.len()];
        // The lowest atom remapped since the last match.
        let mut first = 0;
        let mut depth = 0;
        loop {
            let step = &steps[depth];
            let previous = map[step.atom];
            if previous != UNMAPPED {
                map[step.atom] = UNMAPPED;
                used[previous] = false;
            }
            let anchor = step.anchor.map(|a| map[a]);
            let found = loop {
                let position = cursors[depth];
                let candidate = match anchor {
                    Some(a) => match mol.atom_bonds[a].get(position) {
                        Some(&b) => mol.bonds[b].other(a),
                        None => break None,
                    },
                    None if position < self.n => position,
                    None => break None,
                };
                cursors[depth] += 1;
                if !used[candidate]
                    && mol.degree(candidate) == query.degree(step.atom)
                    && vc(step.atom, candidate)
                    && step.bonds_match(mol, candidate, &map, &used, ec)
                {
                    break Some(candidate);
                }
            };
            let Some(candidate) = found else {
                if depth == 0 {
                    return;
                }
                depth -= 1;
                continue;
            };
            map[step.atom] = candidate;
            used[candidate] = true;
            first = first.min(step.atom);
            if depth + 1 < steps.len() {
                depth += 1;
                cursors[depth] = 0;
                continue;
            }
            self.push(first, &map);
            first = self.n;
            if max_matches != 0 && self.maps.len() >= max_matches {
                return;
            }
        }
    }
}

/// One query atom of the search, with what is already mapped around it.
struct Step {
    atom: usize,
    /// The first mapped neighbour, whose image's neighbours are the
    /// candidates. `None` starts a new component: every atom is one.
    anchor: Option<usize>,
    /// Bonds to mapped neighbours: `(bond, neighbour)`.
    bonds: Vec<(usize, usize)>,
}

impl Step {
    fn bonds_match(
        &self,
        mol: &Mol,
        candidate: usize,
        map: &[usize],
        used: &[bool],
        ec: &impl Fn(usize, usize) -> bool,
    ) -> bool {
        mol.nbrs(candidate).filter(|&t| used[t]).count() == self.bonds.len()
            && self.bonds.iter().all(|&(bond, neighbour)| {
                mol.bond_between(candidate, map[neighbour])
                    .is_some_and(|b| ec(bond, b))
            })
    }
}

/// VF2's query atom at each depth: the lowest unmapped atom next to a mapped
/// one, or the lowest unmapped atom when there is none. It depends only on
/// the atoms mapped so far, so it is the same on every branch.
fn search_order(query: &Mol) -> Vec<Step> {
    let n = query.atoms.len();
    let mut mapped = vec![false; n];
    let mut frontier = std::collections::BTreeSet::new();
    let mut lowest = 0;
    let mut steps = Vec::with_capacity(n);
    while steps.len() < n {
        let atom = frontier.pop_first().unwrap_or_else(|| {
            while mapped[lowest] {
                lowest += 1;
            }
            lowest
        });
        let bonds: Vec<(usize, usize)> = query.atom_bonds[atom]
            .iter()
            .map(|&b| (b, query.bonds[b].other(atom)))
            .filter(|&(_, neighbour)| mapped[neighbour])
            .collect();
        mapped[atom] = true;
        frontier.extend(query.nbrs(atom).filter(|&neighbour| !mapped[neighbour]));
        steps.push(Step {
            atom,
            anchor: bonds.first().map(|&(_, neighbour)| neighbour),
            bonds,
        });
    }
    steps
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::parse;

    fn mol(smiles: &str) -> Mol {
        super::super::super::rdkit_mol_sanitized(&parse(smiles).unwrap()).unwrap()
    }

    fn collect(maps: &AtomMaps) -> Vec<Vec<usize>> {
        let mut out: Vec<Vec<usize>> = Vec::new();
        maps.for_each(|first, map| {
            // Atoms before `first` really are unchanged.
            if let Some(previous) = out.last() {
                assert_eq!(previous[..first], map[..first]);
            }
            out.push(map.to_vec());
            Ok::<(), ()>(())
        })
        .unwrap();
        out
    }

    #[test]
    fn maps_equal_substruct_matches_in_order() {
        let pairs = [
            ("c1ccccc1", "c1ccccc1"),
            ("CC(C)(C)C", "CC(C)(C)C"),
            (
                "[H]C([H])([H])C([H])([H])[H]",
                "[H]C([H])([H])C([H])([H])[H]",
            ),
            ("C.C.O", "C.C.O"),
            ("CC.[Na+].[Cl-]", "[Cl-].CC.[Na+]"),
            ("C1CC2CCC1CC2", "C1CC2CCC1CC2"),
            ("CCCC", "CCC"),
            ("CC(=O)O.C", "CC"),
            ("CCO", "OCC"),
            ("C1CCCCC1", "CCCCCC"),
        ];
        for (target, query) in pairs {
            let (target, query) = (mol(target), mol(query));
            let loose = |_: usize, _: usize| true;
            let element = |q: usize, t: usize| query.atoms[q].anum == target.atoms[t].anum;
            let order = |q: usize, t: usize| query.bonds[q].bt == target.bonds[t].bt;
            for max in [0, 1, 7] {
                for vc in [
                    &loose as &dyn Fn(usize, usize) -> bool,
                    &element as &dyn Fn(usize, usize) -> bool,
                ] {
                    let vc = |q: usize, t: usize| vc(q, t);
                    let expected: Vec<Vec<usize>> =
                        substruct_matches(&target, &query, &vc, &order, max)
                            .into_iter()
                            .map(|m| m.into_iter().map(|(_, t)| t).collect())
                            .collect();
                    let found = AtomMaps::find(&target, &query, &vc, &order, max);
                    assert_eq!(found.is_empty(), expected.is_empty());
                    assert_eq!(collect(&found), expected, "max {max}");
                }
            }
        }
    }
}
