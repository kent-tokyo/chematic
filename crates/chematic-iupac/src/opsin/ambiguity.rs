//! Atom environments (the colouring half of OPSIN's `StereoAnalyser`) and the
//! checks built on them (`AmbiguityChecker`).

use std::collections::{BTreeSet, HashMap};

use super::chem::{AtomId, BondId, Molecule};

const HYDROGEN: u8 = 1;

/// A graph whose multiple bonds are spelled out with duplicate atoms.
struct Graph {
    /// Atomic number and isotope of each node.
    nodes: Vec<(u8, Option<u32>)>,
    adjacent: Vec<Vec<usize>>,
}

impl Graph {
    fn add(&mut self, element: u8, isotope: Option<u32>) -> usize {
        self.nodes.push((element, isotope));
        self.adjacent.push(Vec::new());
        self.nodes.len() - 1
    }

    fn join(&mut self, a: usize, b: usize) {
        self.adjacent[a].push(b);
        self.adjacent[b].push(a);
    }

    /// Refine colours until no atom changes. A colour is the number of nodes
    /// ranked at or below its class.
    fn colours(&self) -> Vec<usize> {
        let mut order: Vec<usize> = (0..self.nodes.len()).collect();
        order.sort_by_key(|&n| self.nodes[n]);
        let mut colour = vec![0; order.len()];
        let mut groups: Vec<Vec<usize>> = order
            .chunk_by(|&a, &b| self.nodes[a] == self.nodes[b])
            .map(<[usize]>::to_vec)
            .collect();
        let mut seen = 0;
        for group in &groups {
            seen += group.len();
            for &n in group {
                colour[n] = seen;
            }
        }
        loop {
            // Neighbour colours from the highest down.
            let signature: Vec<Vec<usize>> = self
                .adjacent
                .iter()
                .map(|adj| {
                    let mut s: Vec<usize> = adj.iter().map(|&n| colour[n]).collect();
                    s.sort_unstable_by(|a, b| b.cmp(a));
                    s
                })
                .collect();
            let mut changed = false;
            let mut split = Vec::with_capacity(groups.len());
            let mut seen = 0;
            for mut group in groups {
                group.sort_by(|&a, &b| signature[a].cmp(&signature[b]));
                for class in group.chunk_by(|&a, &b| signature[a] == signature[b]) {
                    seen += class.len();
                    for &n in class {
                        changed |= colour[n] != seen;
                        colour[n] = seen;
                    }
                    split.push(class.to_vec());
                }
            }
            groups = split;
            if !changed {
                return colour;
            }
        }
    }
}

impl Molecule {
    /// An environment class for every atom connected to `start`, with implicit
    /// hydrogen counted.
    fn environments(&self, start: &[AtomId]) -> HashMap<AtomId, (usize, i32)> {
        let mut graph = Graph {
            nodes: Vec::new(),
            adjacent: Vec::new(),
        };
        let mut index = HashMap::new();
        let mut atoms = Vec::new();
        let mut bonds: BTreeSet<BondId> = BTreeSet::new();
        let mut stack = start.to_vec();
        while let Some(a) = stack.pop() {
            if index.contains_key(&a) {
                continue;
            }
            let atom = self.atom(a);
            index.insert(a, graph.add(atom.element, atom.isotope));
            atoms.push(a);
            for &b in &atom.bonds {
                bonds.insert(b);
                stack.push(self.bond(b).other(a));
            }
        }
        for &b in &bonds {
            let bond = self.bond(b);
            let (from, to) = (index[&bond.from], index[&bond.to]);
            graph.join(from, to);
            for _ in 1..bond.order {
                let ghost = graph.add(self.atom(bond.from).element, None);
                graph.join(ghost, to);
                let ghost = graph.add(self.atom(bond.to).element, None);
                graph.join(ghost, from);
            }
        }
        for &a in &atoms {
            for _ in 0..self.substitutable_hydrogens(a) {
                let ghost = graph.add(HYDROGEN, None);
                graph.join(ghost, index[&a]);
            }
        }
        let colours = graph.colours();
        atoms
            .into_iter()
            .map(|a| (a, (colours[index[&a]], self.atom(a).out_valency)))
            .collect()
    }

    pub(crate) fn all_atoms_equivalent(&self, atoms: &[AtomId]) -> bool {
        let environments = self.environments(atoms);
        atoms
            .windows(2)
            .all(|w| environments[&w[0]] == environments[&w[1]])
    }

    pub(crate) fn all_bonds_equivalent(&self, bonds: &[BondId]) -> bool {
        let ends: Vec<AtomId> = bonds
            .iter()
            .flat_map(|&b| [self.bond(b).from, self.bond(b).to])
            .collect();
        let environments = self.environments(&ends);
        let key = |b: BondId| {
            let bond = self.bond(b);
            let (x, y) = (environments[&bond.from], environments[&bond.to]);
            (x.min(y), x.max(y))
        };
        bonds.windows(2).all(|w| key(w[0]) == key(w[1]))
    }

    /// Whether choosing `count` of `atoms` to substitute could give different
    /// compounds.
    pub(crate) fn is_substitution_ambiguous(&self, atoms: &[AtomId], count: usize) -> bool {
        if atoms.len() <= count {
            return false;
        }
        // All on the fragment's default attachment atom.
        if let Some(default) = self.frag(self.atom(atoms[0]).frag).default_in_atom
            && atoms[..count].iter().all(|&a| a == default)
        {
            return false;
        }
        let mut unique = atoms.to_vec();
        unique.sort_unstable_by_key(|a| a.0);
        unique.dedup();
        if unique.len() == 1 {
            return false;
        }
        !(self.all_atoms_equivalent(&unique) && (count == 1 || count == atoms.len() - 1))
    }

    /// The `count` atoms most plausibly meant when a name leaves it open.
    pub(crate) fn plausible_substitution(
        &self,
        atoms: &[AtomId],
        count: usize,
    ) -> Option<Vec<AtomId>> {
        if atoms.len() == count {
            return Some(atoms.to_vec());
        }
        self.substitution_by_symmetry(atoms, count)
            .or_else(|| self.substitution_by_local_environment(atoms, count))
    }

    fn substitution_by_symmetry(&self, atoms: &[AtomId], count: usize) -> Option<Vec<AtomId>> {
        let environments = self.environments(atoms);
        let classes = classes_of(atoms, |a| environments[&a]);
        let mut exact = classes.iter().filter(|c| c.len() == count);
        if let Some(first) = exact.next() {
            return exact.next().is_none().then(|| first.clone());
        }
        // Each atom listed twice, having two hydrogens.
        let mut found = None;
        for class in classes.iter().filter(|c| c.len() == count * 2) {
            let mut unique: Vec<AtomId> = Vec::new();
            for &a in class {
                if !unique.contains(&a) {
                    unique.push(a);
                }
            }
            if unique.len() == count {
                if found.is_some() {
                    return None;
                }
                found = Some(unique);
            }
        }
        found
    }

    fn substitution_by_local_environment(
        &self,
        atoms: &[AtomId],
        count: usize,
    ) -> Option<Vec<AtomId>> {
        let classes = classes_of(atoms, |id| {
            let a = self.atom(id);
            let valency = self.valency(id, true);
            // Distinguishes sp2 from sp3.
            let bonds = valency - self.incoming_valency(id) - a.out_valency + a.bonds.len() as i32;
            (a.element, valency, bonds, a.spare_valency)
        });
        let mut exact = classes.into_iter().filter(|c| c.len() == count);
        let first = exact.next()?;
        exact.next().is_none().then_some(first)
    }
}

/// Atoms grouped by key, keeping their order within a group.
fn classes_of<K: PartialEq>(atoms: &[AtomId], key: impl Fn(AtomId) -> K) -> Vec<Vec<AtomId>> {
    let mut classes: Vec<(K, Vec<AtomId>)> = Vec::new();
    for &a in atoms {
        let k = key(a);
        match classes.iter_mut().find(|(other, _)| *other == k) {
            Some((_, class)) => class.push(a),
            None => classes.push((k, vec![a])),
        }
    }
    classes.into_iter().map(|(_, class)| class).collect()
}
