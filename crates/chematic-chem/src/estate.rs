//! EState indices (Hall & Kier, 1991).
//!
//! Computes per-atom electrotopological state values that encode both
//! electronic and topological environment.  Only heavy atoms receive
//! meaningful values; hydrogen positions receive 0.0.

use chematic_core::{AtomIdx, Molecule, implicit_hcount};

// ─── Atom-level helpers ──────────────────────────────────────────────────────

fn principal_quantum_number(z: u8) -> f64 {
    if z <= 2 {
        1.0
    } else if z <= 10 {
        2.0
    } else if z <= 18 {
        3.0
    } else if z <= 36 {
        4.0
    } else if z <= 54 {
        5.0
    } else {
        6.0
    }
}

fn valence_electrons(z: u8) -> u8 {
    match z {
        1 => 1,
        2 => 2,
        3..=10 => z - 2,
        11..=18 => z - 10,
        19 | 20 => 1 + (z - 18), // K, Ca
        // period 4 d-block: use group valence for common elements
        35 => 7, // Br
        36 => 8, // Kr
        53 => 7, // I
        54 => 8, // Xe
        // fall-back: number of electrons beyond last noble gas shell (period 4+)
        _ => {
            let rem = z % 18;
            if rem == 0 { 8 } else { rem.min(8) }
        }
    }
}

// ─── Public API ──────────────────────────────────────────────────────────────

// A tree path uses the deepest common ancestor. A component with one
// additional edge also has two possible paths through that edge.
fn tree_distance(
    u: usize,
    v: usize,
    depth: &[u8; 64],
    ancestors: &[u64; 64],
    depth_by_label: &[u8; 64],
) -> usize {
    let common = ancestors[u] & ancestors[v];
    let ancestor = 63 - common.leading_zeros() as usize;
    depth[u] as usize + depth[v] as usize - 2 * depth_by_label[ancestor] as usize
}

fn simple_graph_estate(
    heavy: &[usize],
    adjacency: &[smallvec::SmallVec<[usize; 4]>],
    intrinsic: &[f64],
    estate: &mut [f64],
) -> bool {
    let mut seen = [false; 64];
    let mut parent = [usize::MAX; 64];
    let mut component = [0u8; 64];
    let mut depth = [0u8; 64];
    let mut ancestors = [0u64; 64];
    let mut depth_by_label = [0u8; 64];
    let mut chord = [None; 64];
    let mut label = 0usize;
    let mut stack = smallvec::SmallVec::<[usize; 64]>::new();
    for &root in heavy {
        if seen[root] {
            continue;
        }
        seen[root] = true;
        component[root] = root as u8;
        ancestors[root] = 1u64 << label;
        depth_by_label[label] = 0;
        label += 1;
        stack.push(root);
        while let Some(u) = stack.pop() {
            for &v in &adjacency[u] {
                if !seen[v] {
                    seen[v] = true;
                    parent[v] = u;
                    component[v] = root as u8;
                    depth[v] = depth[u] + 1;
                    ancestors[v] = ancestors[u] | (1u64 << label);
                    depth_by_label[label] = depth[v];
                    label += 1;
                    stack.push(v);
                } else if v != parent[u] && parent[v] != u && u <= v {
                    if chord[root].is_some() {
                        return false;
                    }
                    chord[root] = Some((u, v));
                }
            }
        }
    }
    let mut to_u = [0usize; 64];
    let mut to_v = [0usize; 64];
    for &i in heavy {
        if let Some((u, v)) = chord[component[i] as usize] {
            to_u[i] = tree_distance(i, u, &depth, &ancestors, &depth_by_label);
            to_v[i] = tree_distance(i, v, &depth, &ancestors, &depth_by_label);
        }
    }
    for (p, &i) in heavy.iter().enumerate() {
        for &j in &heavy[p + 1..] {
            if component[i] != component[j] {
                continue;
            }
            let mut r = tree_distance(i, j, &depth, &ancestors, &depth_by_label);
            if chord[component[i] as usize].is_some() {
                r = r.min(to_u[i] + 1 + to_v[j]).min(to_v[i] + 1 + to_u[j]);
            }
            let rij = (r + 1) as f64;
            let contribution = (intrinsic[i] - intrinsic[j]) / (rij * rij);
            estate[i] += contribution;
            estate[j] -= contribution;
        }
    }
    true
}

/// Per-atom EState values indexed by atom position in `mol.atoms()`.
///
/// Hydrogen atoms and atoms with no heavy-atom neighbours (δ = 0) that
/// are isolated receive `0.0`.
pub fn estate_indices(mol: &Molecule) -> Vec<f64> {
    let n = mol.atom_count();
    if n == 0 {
        return vec![];
    }

    let heavy: smallvec::SmallVec<[usize; 64]> = mol
        .atoms()
        .filter(|(_, a)| a.element.atomic_number() != 1)
        .map(|(idx, _)| idx.0 as usize)
        .collect();
    let mut is_heavy = smallvec::SmallVec::<[bool; 64]>::new();
    is_heavy.resize(n, false);
    for &i in &heavy {
        is_heavy[i] = true;
    }
    let mut adjacency = smallvec::SmallVec::<[smallvec::SmallVec<[usize; 4]>; 64]>::new();
    adjacency.resize_with(n, smallvec::SmallVec::new);
    for &i in &heavy {
        adjacency[i] = mol
            .neighbors(AtomIdx(i as u32))
            .map(|(nb, _)| nb.0 as usize)
            .filter(|&j| is_heavy[j])
            .collect();
    }

    // ── Intrinsic state I_i ──────────────────────────────────────────────────
    // I_i = ((2/N)² · δᵥ + 1) / δ   when δ > 0
    //      = (2/N)² · δᵥ + 1         when δ = 0  (isolated heavy atom)
    let mut intrinsic = vec![0.0f64; n];
    for &i in &heavy {
        let idx = AtomIdx(i as u32);
        let atom = mol.atom(idx);
        let z = atom.element.atomic_number();
        let pqn = principal_quantum_number(z);
        let zv = valence_electrons(z) as f64;
        let h_total = implicit_hcount(mol, idx) as f64 + atom.hydrogen_count.unwrap_or(0) as f64;
        let delta_v = (zv - h_total).max(0.0);
        let delta = adjacency[i].len() as f64;

        let base = (2.0 / pqn).powi(2) * delta_v + 1.0;
        intrinsic[i] = if delta > 0.0 { base / delta } else { base };
    }

    // ── EState perturbation ──────────────────────────────────────────────────
    // S_i = I_i + Σ_{j≠i} (I_i − I_j) / r_ij²
    // r_ij = topological distance + 1 (Kier & Hall, 1991) — the "+1" is not
    // an off-by-one, it's part of the definition (adjacent atoms get r_ij=2).
    let mut estate = intrinsic.clone();
    if n <= 64 && simple_graph_estate(&heavy, &adjacency, &intrinsic, &mut estate) {
        return estate;
    }
    if n <= 20 {
        let mut masks = [0u64; 20];
        for &i in &heavy {
            for &j in &adjacency[i] {
                masks[i] |= 1u64 << j;
            }
        }
        let heavy_mask = heavy.iter().fold(0u64, |mask, &j| mask | (1u64 << j));
        for (position, &i) in heavy.iter().enumerate() {
            if position + 1 == heavy.len() {
                break;
            }
            let mut dists = [0u8; 20];
            let mut seen = 1u64 << i;
            let targets = heavy_mask & (u64::MAX << (i + 1));
            let mut frontier = seen;
            let mut distance = 0u8;
            loop {
                let mut next = 0u64;
                while frontier != 0 {
                    let v = frontier.trailing_zeros() as usize;
                    frontier &= frontier - 1;
                    next |= masks[v];
                }
                frontier = next & !seen;
                if frontier == 0 {
                    break;
                }
                seen |= frontier;
                distance += 1;
                let mut layer = frontier;
                while layer != 0 {
                    let v = layer.trailing_zeros() as usize;
                    layer &= layer - 1;
                    dists[v] = distance;
                }
                if seen & targets == targets {
                    break;
                }
            }
            let remaining = &heavy[position + 1..];
            let (pairs, remainder) = remaining.as_chunks::<2>();
            for pair in pairs {
                let (j, k) = (pair[0], pair[1]);
                let (rj, rk) = (dists[j], dists[k]);
                if rj != 0 && rk != 0 {
                    let (dj, dk) = ((rj as usize + 1) as f64, (rk as usize + 1) as f64);
                    let numerator = wide::f64x2::splat(intrinsic[i])
                        - wide::f64x2::new([intrinsic[j], intrinsic[k]]);
                    let values = (numerator / wide::f64x2::new([dj * dj, dk * dk])).to_array();
                    estate[i] += values[0];
                    estate[j] -= values[0];
                    estate[i] += values[1];
                    estate[k] -= values[1];
                } else {
                    for &v in pair {
                        let r = dists[v];
                        if r != 0 {
                            let rij = (r as usize + 1) as f64;
                            let contribution = (intrinsic[i] - intrinsic[v]) / (rij * rij);
                            estate[i] += contribution;
                            estate[v] -= contribution;
                        }
                    }
                }
            }
            if let [j] = remainder {
                let r = dists[*j];
                if r != 0 {
                    let rij = (r as usize + 1) as f64;
                    let contribution = (intrinsic[i] - intrinsic[*j]) / (rij * rij);
                    estate[i] += contribution;
                    estate[*j] -= contribution;
                }
            }
        }
    } else if n <= 64 {
        // Track up to 64 search origins at every vertex at once.
        // Zero denotes both an unreached vertex and the origin.
        let mut distances = smallvec::SmallVec::<[u8; 1024]>::new();
        distances.resize(n * n, 0);
        let mut seen = [0u64; 64];
        let mut frontier = [0u64; 64];
        let mut pending = [0u64; 64];
        for &i in &heavy {
            seen[i] = 1u64 << i;
            frontier[i] = seen[i];
        }
        let mut depth = 0u8;
        loop {
            pending.fill(0);
            for &u in &heavy {
                let origins = frontier[u];
                if origins != 0 {
                    for &v in &adjacency[u] {
                        pending[v] |= origins;
                    }
                }
            }
            depth += 1;
            let mut any = false;
            for &v in &heavy {
                let reached = pending[v] & !seen[v];
                frontier[v] = reached;
                seen[v] |= reached;
                any |= reached != 0;
                // Only upper-triangle distances are needed for accumulation.
                let mut remaining = reached & ((1u64 << v) - 1);
                while remaining != 0 {
                    let source = remaining.trailing_zeros() as usize;
                    remaining &= remaining - 1;
                    distances[source * n + v] = depth;
                }
            }
            if !any {
                break;
            }
        }
        // Visiting pairs in this order adds each atom's terms in the same
        // ascending-index order as the original per-atom loop. Intrinsic
        // values are finite and positive, and reversing a pair negates its
        // contribution.
        for (position, &i) in heavy.iter().enumerate() {
            for &j in &heavy[position + 1..] {
                let r = distances[i * n + j];
                if r == 0 {
                    continue;
                }
                let rij = (r as usize + 1) as f64;
                let contribution = (intrinsic[i] - intrinsic[j]) / (rij * rij);
                estate[i] += contribution;
                estate[j] -= contribution;
            }
        }
    } else {
        let mut dists = vec![usize::MAX; n];
        let mut queue = Vec::with_capacity(heavy.len());
        for &i in &heavy {
            dists.fill(usize::MAX);
            dists[i] = 0;
            queue.clear();
            queue.push(i);
            let mut head = 0;
            while head < queue.len() {
                let cur = queue[head];
                head += 1;
                for &next in &adjacency[cur] {
                    if dists[next] == usize::MAX {
                        dists[next] = dists[cur] + 1;
                        queue.push(next);
                    }
                }
            }
            for &j in &heavy {
                let r = dists[j];
                if i != j && r != usize::MAX {
                    let rij = (r + 1) as f64;
                    estate[i] += (intrinsic[i] - intrinsic[j]) / (rij * rij);
                }
            }
        }
    }

    estate
}

/// Maximum EState index over all heavy atoms.
pub fn max_estate(mol: &Molecule) -> f64 {
    estate_indices(mol)
        .into_iter()
        .filter(|v| *v != 0.0)
        .fold(f64::NEG_INFINITY, f64::max)
}

/// Minimum EState index over all heavy atoms.
pub fn min_estate(mol: &Molecule) -> f64 {
    estate_indices(mol)
        .into_iter()
        .filter(|v| *v != 0.0)
        .fold(f64::INFINITY, f64::min)
}

/// Sum of EState indices over all heavy atoms.
pub fn sum_estate(mol: &Molecule) -> f64 {
    estate_indices(mol).into_iter().sum()
}

/// Compute sum, max, and min EState in a single `estate_indices` pass.
///
/// Use when all three values are needed to avoid three redundant computations.
/// Returns `(sum, max, min)`.  `max` and `min` ignore zero-valued atoms.
pub fn estate_all(mol: &Molecule) -> (f64, f64, f64) {
    let indices = estate_indices(mol);
    let sum = indices.iter().copied().sum();
    let max = indices
        .iter()
        .copied()
        .filter(|v| *v != 0.0)
        .fold(f64::NEG_INFINITY, f64::max);
    let min = indices
        .iter()
        .copied()
        .filter(|v| *v != 0.0)
        .fold(f64::INFINITY, f64::min);
    (sum, max, min)
}

// ─── Tests ───────────────────────────────────────────────────────────────────

#[cfg(test)]
mod tests {
    use super::*;
    use chematic_smiles::parse;

    #[test]
    fn ethane_symmetric_estate() {
        let mol = parse("CC").unwrap();
        let es = estate_indices(&mol);
        // Both carbons in ethane are symmetric — EState values must be equal.
        assert!(
            (es[0] - es[1]).abs() < 1e-9,
            "ethane carbons should have equal EState: {} vs {}",
            es[0],
            es[1]
        );
    }

    #[test]
    fn acetic_acid_oxygen_higher_than_carbon() {
        // Oxygen is more electronegative → higher intrinsic state.
        let mol = parse("CC(=O)O").unwrap(); // acetic acid: C, C(=O), O(=C), O-H
        let es = estate_indices(&mol);
        // At least one O should have higher EState than both Cs.
        let max_o = mol
            .atoms()
            .filter(|(_, a)| a.element == chematic_core::Element::O)
            .map(|(idx, _)| es[idx.0 as usize])
            .fold(f64::NEG_INFINITY, f64::max);
        let max_c = mol
            .atoms()
            .filter(|(_, a)| a.element == chematic_core::Element::C)
            .map(|(idx, _)| es[idx.0 as usize])
            .fold(f64::NEG_INFINITY, f64::max);
        assert!(
            max_o > max_c,
            "O EState ({max_o:.3}) should exceed C EState ({max_c:.3})"
        );
    }

    #[test]
    fn pyridine_nitrogen_highest_estate() {
        let mol = parse("c1ccncc1").unwrap();
        let es = estate_indices(&mol);
        let n_idx = mol
            .atoms()
            .find(|(_, a)| a.element == chematic_core::Element::N)
            .map(|(idx, _)| idx.0 as usize)
            .unwrap();
        let max_c = mol
            .atoms()
            .filter(|(_, a)| a.element == chematic_core::Element::C)
            .map(|(idx, _)| es[idx.0 as usize])
            .fold(f64::NEG_INFINITY, f64::max);
        assert!(
            es[n_idx] > max_c,
            "pyridine N ({:.3}) should have higher EState than max C ({:.3})",
            es[n_idx],
            max_c
        );
    }

    #[test]
    fn sum_estate_positive() {
        let mol = parse("CC(=O)Oc1ccccc1C(=O)O").unwrap(); // aspirin
        assert!(
            sum_estate(&mol) > 0.0,
            "aspirin sum_estate should be positive"
        );
    }

    #[test]
    fn max_min_estate_ordering() {
        let mol = parse("CC(=O)O").unwrap();
        assert!(
            max_estate(&mol) >= min_estate(&mol),
            "max_estate should be >= min_estate"
        );
    }

    #[test]
    fn estate_indices_length_matches_atom_count() {
        let mol = parse("c1ccccc1").unwrap();
        assert_eq!(estate_indices(&mol).len(), mol.atom_count());
    }

    #[test]
    fn estate_indices_match_rdkit_ethanol() {
        // RDKit EState.EStateIndices("CCO") verified: [1.6806, 0.25, 7.5694].
        // r_ij must be (topological distance + 1), not the raw distance —
        // that's the specific bug this test guards against.
        let mol = parse("CCO").unwrap();
        let es = estate_indices(&mol);
        let expected = [1.6806, 0.25, 7.5694];
        for (got, want) in es.iter().zip(expected.iter()) {
            assert!((got - want).abs() < 0.001, "{es:?} vs {expected:?}");
        }
    }

    #[test]
    fn estate_all_matches_individual() {
        for smi in ["CC", "CC(=O)O", "c1ccccc1", "CN1C=NC2=C1C(=O)N(C)C(=O)N2C"] {
            let mol = parse(smi).unwrap();
            let (s, mx, mn) = estate_all(&mol);
            assert!((s - sum_estate(&mol)).abs() < 1e-10, "{smi}: sum mismatch");
            assert!((mx - max_estate(&mol)).abs() < 1e-10, "{smi}: max mismatch");
            assert!((mn - min_estate(&mol)).abs() < 1e-10, "{smi}: min mismatch");
        }
    }
}

#[cfg(test)]
mod comparison_with_original {
    use super::*;
    use std::collections::{HashSet, VecDeque};
    fn bfs_heavy(mol: &Molecule, start: usize, heavy_set: &HashSet<usize>) -> Vec<usize> {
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

    fn reference_estate_indices(mol: &Molecule) -> Vec<f64> {
        let n = mol.atom_count();
        if n == 0 {
            return vec![];
        }

        let heavy: Vec<usize> = mol
            .atoms()
            .filter(|(_, a)| a.element.atomic_number() != 1)
            .map(|(idx, _)| idx.0 as usize)
            .collect();
        let heavy_set: HashSet<usize> = heavy.iter().copied().collect();

        // ── Intrinsic state I_i ──────────────────────────────────────────────────
        // I_i = ((2/N)² · δᵥ + 1) / δ   when δ > 0
        //      = (2/N)² · δᵥ + 1         when δ = 0  (isolated heavy atom)
        let mut intrinsic = vec![0.0f64; n];
        for &i in &heavy {
            let idx = AtomIdx(i as u32);
            let atom = mol.atom(idx);
            let z = atom.element.atomic_number();
            let pqn = principal_quantum_number(z);
            let zv = valence_electrons(z) as f64;
            let h_total =
                implicit_hcount(mol, idx) as f64 + atom.hydrogen_count.unwrap_or(0) as f64;
            let delta_v = (zv - h_total).max(0.0);
            let delta = mol
                .neighbors(idx)
                .filter(|(nb, _)| heavy_set.contains(&(nb.0 as usize)))
                .count() as f64;

            let base = (2.0 / pqn).powi(2) * delta_v + 1.0;
            intrinsic[i] = if delta > 0.0 { base / delta } else { base };
        }

        // ── EState perturbation ──────────────────────────────────────────────────
        // S_i = I_i + Σ_{j≠i} (I_i − I_j) / r_ij²
        // r_ij = topological distance + 1 (Kier & Hall, 1991) — the "+1" is not
        // an off-by-one, it's part of the definition (adjacent atoms get r_ij=2).
        let mut estate = intrinsic.clone();
        for &i in &heavy {
            let dists = bfs_heavy(mol, i, &heavy_set);
            for &j in &heavy {
                if i == j {
                    continue;
                }
                let r = dists[j];
                if r == usize::MAX {
                    continue;
                }
                let rij = (r + 1) as f64;
                estate[i] += (intrinsic[i] - intrinsic[j]) / (rij * rij);
            }
        }

        estate
    }

    #[test]
    fn preserves_corpus_values() {
        let root = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("../../scripts/fixtures");
        for file in [
            "chembl_accuracy_corpus_4999.smi",
            "nci_first_5k_smiles_only.smi",
        ] {
            let data = std::fs::read_to_string(root.join(file)).unwrap();
            for (line, smiles) in data.lines().enumerate() {
                if let Ok(mol) = chematic_smiles::parse(smiles) {
                    let old: Vec<_> = reference_estate_indices(&mol)
                        .iter()
                        .map(|x| x.to_bits())
                        .collect();
                    let new: Vec<_> = estate_indices(&mol).iter().map(|x| x.to_bits()).collect();
                    assert_eq!(old, new, "{file} line {}", line + 1);
                }
            }
        }
    }

    #[test]
    fn preserves_values_across_bitset_boundary() {
        for n in [63, 64, 65, 96] {
            let mol = chematic_smiles::parse(&"C".repeat(n)).unwrap();
            assert_eq!(reference_estate_indices(&mol), estate_indices(&mol), "{n}");
        }
    }

    #[test]
    fn preserves_original_values_and_hydrogen_positions() {
        for input in [
            "C",
            "CCO",
            "c1ccccc1",
            "CC.CN",
            "[H]OC",
            "C1CCC2CCCCC2C1",
            "C1CCCCC1.C1CC1",
            "CC1CCCCC1C",
            "C1CCCCC1C1CCCCC1",
        ] {
            let mol = chematic_smiles::parse(input).unwrap();
            let old = reference_estate_indices(&mol);
            let new = estate_indices(&mol);
            assert_eq!(old, new, "{input}");
        }
    }
}
