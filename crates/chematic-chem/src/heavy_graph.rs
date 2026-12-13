//! Shared heavy-atom graph traversal for molecular descriptors.

use std::collections::{HashSet, VecDeque};
use std::hash::BuildHasher;

use chematic_core::{AtomIdx, Molecule};

/// Indices of all heavy (non-hydrogen) atoms.
pub(crate) fn heavy_indices(mol: &Molecule) -> Vec<usize> {
    mol.atoms()
        .filter(|(_, a)| a.element.atomic_number() != 1)
        .map(|(idx, _)| idx.0 as usize)
        .collect()
}

/// BFS shortest-path distances from `start` in the heavy-atom subgraph.
/// Returns `usize::MAX` for unreachable atoms.
pub(crate) fn bfs_from<S: BuildHasher>(
    mol: &Molecule,
    start: usize,
    heavy_set: &HashSet<usize, S>,
) -> Vec<usize> {
    let n = mol.atom_count();
    let mut dist = vec![usize::MAX; n];
    dist[start] = 0;
    let mut queue = VecDeque::new();
    queue.push_back(start);
    while let Some(cur) = queue.pop_front() {
        let d = dist[cur];
        for (nb, _) in mol.neighbors(AtomIdx(cur as u32)) {
            let ni = nb.0 as usize;
            if heavy_set.contains(&ni) && dist[ni] == usize::MAX {
                dist[ni] = d + 1;
                queue.push_back(ni);
            }
        }
    }
    dist
}

#[cfg(test)]
mod tests {
    use super::*;
    use rustc_hash::FxHashSet;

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
            let std_set: HashSet<_> = heavy.iter().copied().collect();
            let fx_set: FxHashSet<_> = heavy.iter().copied().collect();
            let n = mol.atom_count();
            let mut reference = vec![vec![usize::MAX; n]; n];
            for &i in &heavy {
                reference[i][i] = 0;
            }
            for (_, bond) in mol.bonds() {
                let i = bond.atom1.0 as usize;
                let j = bond.atom2.0 as usize;
                if std_set.contains(&i) && std_set.contains(&j) {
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
            for &i in &heavy {
                assert_eq!(
                    bfs_from(&mol, i, &std_set),
                    reference[i],
                    "{smiles}, start {i}"
                );
                assert_eq!(
                    bfs_from(&mol, i, &fx_set),
                    reference[i],
                    "{smiles}, start {i}"
                );
            }
        }
    }
}
