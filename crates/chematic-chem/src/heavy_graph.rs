//! Shared heavy-atom graph traversal for molecular descriptors.

use chematic_core::{AtomIdx, Molecule};

/// Indices of all heavy (non-hydrogen) atoms.
pub(crate) fn heavy_indices(mol: &Molecule) -> Vec<usize> {
    mol.atoms()
        .filter(|(_, a)| a.element.atomic_number() != 1)
        .map(|(idx, _)| idx.0 as usize)
        .collect()
}

/// Breadth-first searches of the heavy-atom subgraph.
///
/// Atoms are named by their position in the `heavy` list. The adjacency and
/// the search buffers are shared by all searches of one molecule.
pub(crate) struct HeavyDistances {
    /// Neighbours of position `p` are `neighbors[offsets[p]..offsets[p + 1]]`.
    offsets: Vec<u32>,
    neighbors: Vec<u32>,
    row: Vec<u32>,
    queue: Vec<u32>,
}

impl HeavyDistances {
    pub(crate) fn new(mol: &Molecule, heavy: &[usize]) -> Self {
        let mut positions = vec![u32::MAX; mol.atom_count()];
        for (p, &atom) in heavy.iter().enumerate() {
            positions[atom] = p as u32;
        }
        let mut offsets = Vec::with_capacity(heavy.len() + 1);
        let mut neighbors = Vec::with_capacity(2 * mol.bond_count());
        offsets.push(0);
        for &atom in heavy {
            neighbors.extend(
                mol.neighbors(AtomIdx(atom as u32))
                    .map(|(neighbor, _)| positions[neighbor.0 as usize])
                    .filter(|&p| p != u32::MAX),
            );
            offsets.push(neighbors.len() as u32);
        }
        Self {
            offsets,
            neighbors,
            row: vec![u32::MAX; heavy.len()],
            queue: Vec::with_capacity(heavy.len()),
        }
    }

    /// Shortest-path distance from `start` to every heavy atom, `u32::MAX`
    /// where there is no path.
    pub(crate) fn from(&mut self, start: usize) -> &[u32] {
        self.row.fill(u32::MAX);
        self.queue.clear();
        self.row[start] = 0;
        self.queue.push(start as u32);
        let mut head = 0;
        while let Some(&current) = self.queue.get(head) {
            head += 1;
            let current = current as usize;
            let next = self.row[current] + 1;
            let range = self.offsets[current] as usize..self.offsets[current + 1] as usize;
            for &neighbor in &self.neighbors[range] {
                let distance = &mut self.row[neighbor as usize];
                if *distance == u32::MAX {
                    *distance = next;
                    self.queue.push(neighbor);
                }
            }
        }
        &self.row
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::collections::HashSet;

    #[test]
    fn distances_match_independent_all_pairs_reference() {
        for smiles in [
            "C",
            "CC",
            "CCO",
            "CC(C)C",
            "C1CCCCC1",
            "C=C",
            "CC.CC",
            "[H]C([H])O",
            "c1ccncc1",
            "C#N",
        ] {
            let mol = chematic_smiles::parse(smiles).unwrap();
            let heavy = heavy_indices(&mol);
            let heavy_set: HashSet<_> = heavy.iter().copied().collect();
            let n = mol.atom_count();
            let mut reference = vec![vec![usize::MAX; n]; n];
            for &i in &heavy {
                reference[i][i] = 0;
            }
            for (_, bond) in mol.bonds() {
                let i = bond.atom1.0 as usize;
                let j = bond.atom2.0 as usize;
                if heavy_set.contains(&i) && heavy_set.contains(&j) {
                    reference[i][j] = 1;
                    reference[j][i] = 1;
                }
            }
            for &k in &heavy {
                for &i in &heavy {
                    for &j in &heavy {
                        reference[i][j] =
                            reference[i][j].min(reference[i][k].saturating_add(reference[k][j]));
                    }
                }
            }
            let mut distances = HeavyDistances::new(&mol, &heavy);
            for (p, &i) in heavy.iter().enumerate() {
                let row = distances.from(p);
                for (&j, &d) in heavy.iter().zip(row) {
                    let expected = reference[i][j];
                    let expected = u32::try_from(expected).unwrap_or(u32::MAX);
                    assert_eq!(d, expected, "{smiles}, {i} to {j}");
                }
            }
        }
    }
}
