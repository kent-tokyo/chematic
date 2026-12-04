// ---------------------------------------------------------------------------
// AutoCorr2D: Moreau-Broto Self-Correlation (Topological Distance)
// ---------------------------------------------------------------------------

/// Compute topological distance matrix using BFS.
/// Compute atomic valence for AutoCorr feature (number of bonds + implicit H).
fn atomic_valence(mol: &Molecule, idx: AtomIdx) -> f64 {
    let degree = mol.degree(idx) as f64;
    let h_count = implicit_hcount(mol, idx) as f64;
    degree + h_count
}

fn topo_dist_usize(mol: &Molecule) -> Vec<Vec<usize>> {
    crate::topo_descriptors::topological_distance_matrix(mol)
        .iter()
        .map(|row| row.iter().map(|&d| d as usize).collect())
        .collect()
}

/// Atom indices corresponding to the rows/columns returned by
/// `topological_distance_matrix`.
///
/// The distance matrix is indexed by the compact heavy-atom list, not by raw
/// `AtomIdx`. Keeping this mapping beside the conversion prevents descriptors
/// from silently reading the wrong atom (or panicking) when explicit H/D/T
/// atoms are present in the molecule.
fn distance_heavy_atoms(mol: &Molecule) -> Vec<AtomIdx> {
    mol.atoms()
        .filter(|(_, atom)| atom.element != Element::H)
        .map(|(idx, _)| idx)
        .collect()
}

fn for_each_nearby_pair(
    mol: &Molecule,
    heavy: &[AtomIdx],
    mut visit: impl FnMut(usize, usize, usize),
) {
    let n = heavy.len();
    let mut positions = vec![usize::MAX; mol.atom_count()];
    for (i, atom) in heavy.iter().enumerate() {
        positions[atom.0 as usize] = i;
    }
    let adjacency: Vec<Vec<usize>> = heavy
        .iter()
        .map(|&atom| {
            mol.neighbors(atom)
                .filter_map(|(neighbor, _)| {
                    let p = positions[neighbor.0 as usize];
                    (p != usize::MAX).then_some(p)
                })
                .collect()
        })
        .collect();
    let mut dist = vec![usize::MAX; n];
    let mut queue = Vec::with_capacity(n);
    for i in 0..n {
        dist.fill(usize::MAX);
        queue.clear();
        dist[i] = 0;
        queue.push(i);
        let mut head = 0;
        while head < queue.len() {
            let current = queue[head];
            head += 1;
            if dist[current] == 7 {
                continue;
            }
            for &next in &adjacency[current] {
                if dist[next] == usize::MAX {
                    dist[next] = dist[current] + 1;
                    queue.push(next);
                }
            }
        }
        for (j, &d) in dist.iter().enumerate().skip(i + 1) {
            if d <= 7 {
                visit(i, j, d - 1);
            }
        }
    }
}

/// Compute AutoCorr2D descriptor (topological distance-based).
///
/// Moreau-Broto self-correlation: for each lag k (1..=7),
/// sum over all atom pairs (i,j) with distance d(i,j) = k of v(i) * v(j),
/// where v(i) is the atomic valence.
///
/// Returns a vector of 7 floats (one per lag).
pub fn autocorr_2d(mol: &Molecule) -> Vec<f64> {
    if mol.atom_count() < 2 {
        return vec![0.0; 7];
    }
    let heavy = distance_heavy_atoms(mol);
    let values: Vec<f64> = heavy
        .iter()
        .map(|&atom| atomic_valence(mol, atom))
        .collect();
    let mut result = vec![0.0; 7];
    for_each_nearby_pair(mol, &heavy, |i, j, lag| {
        result[lag] += values[i] * values[j]
    });
    result
}

fn autocorr_2d_with_dist(mol: &Molecule, dist: &[Vec<usize>]) -> Vec<f64> {
    let heavy = distance_heavy_atoms(mol);
    let n = heavy.len();
    let mut result = vec![0.0; 7];

    for lag in 1..=7 {
        let mut sum = 0.0;
        for (i, row) in dist.iter().enumerate().take(n) {
            for (j, &distance) in row.iter().enumerate().take(n).skip(i + 1) {
                if distance == lag {
                    let val_i = atomic_valence(mol, heavy[i]);
                    let val_j = atomic_valence(mol, heavy[j]);
                    sum += val_i * val_j;
                }
            }
        }
        result[lag - 1] = sum;
    }

    result
}

// ---------------------------------------------------------------------------
// Moran / Geary spatial autocorrelation
// ---------------------------------------------------------------------------

/// Moran's I topological autocorrelation for lags 1–7.
///
/// I_k = (N / W_k) × [Σ_{d(i,j)=k} (x_i−x̄)(x_j−x̄)] / [Σ_i (x_i−x̄)²]
///
/// where N = heavy-atom count, W_k = number of atom pairs at topological distance k,
/// and x_i = atomic valence of atom i (degree + implicit H count).
///
/// Returns a 7-element vector.  Values near 0 indicate spatial randomness;
/// positive = similar neighbours, negative = dissimilar neighbours.
pub fn moran_autocorr(mol: &Molecule) -> Vec<f64> {
    if mol.atom_count() < 2 {
        return vec![0.0; 7];
    }
    let heavy = distance_heavy_atoms(mol);
    let n = heavy.len();
    let values: Vec<f64> = heavy
        .iter()
        .map(|&atom| atomic_valence(mol, atom))
        .collect();
    let mean = values.iter().sum::<f64>() / n as f64;
    let denom: f64 = values.iter().map(|&v| (v - mean).powi(2)).sum();
    if denom == 0.0 {
        return vec![0.0; 7];
    }
    let mut sums = [0.0; 7];
    let mut count = [0usize; 7];
    for_each_nearby_pair(mol, &heavy, |i, j, lag| {
        sums[lag] += (values[i] - mean) * (values[j] - mean);
        count[lag] += 1;
    });
    (0..7)
        .map(|lag| {
            if count[lag] == 0 {
                0.0
            } else {
                (n as f64 / count[lag] as f64) * sums[lag] / denom
            }
        })
        .collect()
}

fn moran_autocorr_with_dist(mol: &Molecule, dist: &[Vec<usize>]) -> Vec<f64> {
    let heavy = distance_heavy_atoms(mol);
    let n = heavy.len();
    let vals: Vec<f64> = heavy.iter().map(|&idx| atomic_valence(mol, idx)).collect();
    let mean = vals.iter().sum::<f64>() / n as f64;
    let denom: f64 = vals.iter().map(|&v| (v - mean).powi(2)).sum();
    if denom == 0.0 {
        return vec![0.0; 7];
    }
    (1..=7usize)
        .map(|lag| {
            let mut numer = 0.0;
            let mut w = 0usize;
            for i in 0..n {
                for j in (i + 1)..n {
                    if dist[i][j] == lag {
                        numer += (vals[i] - mean) * (vals[j] - mean);
                        w += 1;
                    }
                }
            }
            if w == 0 {
                0.0
            } else {
                (n as f64 / w as f64) * numer / denom
            }
        })
        .collect()
}

/// Geary's C topological autocorrelation for lags 1–7.
///
/// C_k = [(N−1) / (2W_k)] × [Σ_{d(i,j)=k} (x_i−x_j)²] / [Σ_i (x_i−x̄)²]
///
/// Values: C=1 (no autocorrelation), C<1 (positive autocorrelation / similar neighbours),
/// C>1 (negative autocorrelation / dissimilar neighbours).  Returns 1.0 when
/// all atoms have identical valence (denominator is 0).
pub fn geary_autocorr(mol: &Molecule) -> Vec<f64> {
    if mol.atom_count() < 2 {
        return vec![1.0; 7];
    }
    let heavy = distance_heavy_atoms(mol);
    let n = heavy.len();
    let values: Vec<f64> = heavy
        .iter()
        .map(|&atom| atomic_valence(mol, atom))
        .collect();
    let mean = values.iter().sum::<f64>() / n as f64;
    let denom: f64 = values.iter().map(|&v| (v - mean).powi(2)).sum();
    if denom == 0.0 {
        return vec![1.0; 7];
    }
    let mut sums = [0.0; 7];
    let mut count = [0usize; 7];
    for_each_nearby_pair(mol, &heavy, |i, j, lag| {
        sums[lag] += (values[i] - values[j]).powi(2);
        count[lag] += 1;
    });
    (0..7)
        .map(|lag| {
            if count[lag] == 0 {
                1.0
            } else {
                ((n - 1) as f64 / (2.0 * count[lag] as f64)) * sums[lag] / denom
            }
        })
        .collect()
}

fn geary_autocorr_with_dist(mol: &Molecule, dist: &[Vec<usize>]) -> Vec<f64> {
    let heavy = distance_heavy_atoms(mol);
    let n = heavy.len();
    let vals: Vec<f64> = heavy.iter().map(|&idx| atomic_valence(mol, idx)).collect();
    let mean = vals.iter().sum::<f64>() / n as f64;
    let denom: f64 = vals.iter().map(|&v| (v - mean).powi(2)).sum();
    if denom == 0.0 {
        return vec![1.0; 7]; // C=1 means no spatial autocorrelation
    }
    (1..=7usize)
        .map(|lag| {
            let mut numer = 0.0;
            let mut w = 0usize;
            for i in 0..n {
                for j in (i + 1)..n {
                    if dist[i][j] == lag {
                        numer += (vals[i] - vals[j]).powi(2);
                        w += 1;
                    }
                }
            }
            if w == 0 {
                1.0
            } else {
                ((n - 1) as f64 / (2.0 * w as f64)) * numer / denom
            }
        })
        .collect()
}

/// Distance-matrix-backed descriptor values computed with one BFS matrix.
///
/// Individual descriptor functions retain their lazy behavior. Use this
/// bundle when two or more distance-based families are requested for the same
/// molecule to avoid rebuilding the identical topological distance matrix.
#[derive(Debug, Clone, PartialEq)]
pub struct DistanceDescriptorBundle {
    pub autocorr_2d: Vec<f64>,
    pub moran: Vec<f64>,
    pub geary: Vec<f64>,
}

/// Compute AutoCorr2D, Moran, and Geary descriptors from one shared matrix.
pub fn distance_descriptor_bundle(mol: &Molecule) -> DistanceDescriptorBundle {
    if mol.atom_count() < 2 {
        return DistanceDescriptorBundle {
            autocorr_2d: vec![0.0; 7],
            moran: vec![0.0; 7],
            geary: vec![1.0; 7],
        };
    }
    let dist = topo_dist_usize(mol);
    DistanceDescriptorBundle {
        autocorr_2d: autocorr_2d_with_dist(mol, &dist),
        moran: moran_autocorr_with_dist(mol, &dist),
        geary: geary_autocorr_with_dist(mol, &dist),
    }
}

// ---------------------------------------------------------------------------
// BalabanJ — graph connectivity descriptor
// ---------------------------------------------------------------------------

/// Balaban J index (Balaban, *Chem. Phys. Lett.* **89**, 399–404, 1982),
/// bit-identical to RDKit's `GraphDescriptors.BalabanJ`.
///
/// J = (m / (μ+1)) · Σ_{bonds (i,j)} 1/√(Sᵢ·Sⱼ), with m the bond count,
/// μ = m − n + 1 and Sᵢ the row sum of the bond-order-weighted distance
/// matrix (edge weight 1/bond order, aromatic 2/3).
///
/// Returns 0.0 for molecules larger than 1000 atoms for compatibility.
/// Prefer [`try_balaban_j`] when failure must be distinguishable from a valid
/// zero.
pub fn balaban_j(mol: &Molecule) -> f64 {
    crate::rdkit_graph::balaban_j(mol)
}

/// Checked Balaban J calculation.
pub fn try_balaban_j(mol: &Molecule) -> Result<f64, crate::rdkit_graph::GraphDescriptorError> {
    crate::rdkit_graph::try_balaban_j(mol)
}

// ---------------------------------------------------------------------------
// Ipc — information path count
// ---------------------------------------------------------------------------

/// Ipc: information content of the coefficients of the characteristic
/// polynomial of the hydrogen-suppressed adjacency matrix (Bonchev &
/// Trinajstić, *J. Chem. Phys.* **67**, 4517–4533, 1977), as RDKit's
/// `GraphDescriptors.Ipc`.
///
/// Returns 0.0 for molecules larger than 1000 atoms for compatibility.
/// Prefer [`try_ipc`] when failure must be distinguishable from a valid zero.
pub fn ipc(mol: &Molecule) -> f64 {
    crate::rdkit_graph::ipc(mol)
}

/// Checked Ipc calculation.
pub fn try_ipc(mol: &Molecule) -> Result<f64, crate::rdkit_graph::GraphDescriptorError> {
    crate::rdkit_graph::try_ipc(mol)
}

// ---------------------------------------------------------------------------
// HallKierAlpha — valence state descriptor
// ---------------------------------------------------------------------------

/// RDKit's `PeriodicTable::getRb0` (bond radius, Å), indexed by atomic
/// number - 1; used for Hall-Kier alpha of elements without a tabulated
/// alpha. Generated with RDKit 2026.03.1.
pub(crate) static RDKIT_RB0: [f64; 118] = [
    0.33, 0.7, 1.23, 0.9, 0.82, 0.77, 0.7, 0.66, 0.611, 0.7, 1.54, 1.36, 1.18, 0.937, 0.89, 1.04,
    0.997, 1.74, 2.03, 1.74, 1.44, 1.32, 1.22, 1.18, 1.17, 1.17, 1.16, 1.15, 1.17, 1.25, 1.26,
    1.188, 1.2, 1.17, 1.167, 1.91, 2.16, 1.91, 1.62, 1.45, 1.34, 1.3, 1.27, 1.25, 1.25, 1.28, 1.34,
    1.48, 1.44, 1.385, 1.4, 1.378, 1.387, 1.98, 2.35, 1.98, 1.69, 1.83, 1.82, 1.81, 1.8, 1.8, 1.99,
    1.79, 1.76, 1.75, 1.74, 1.73, 1.72, 1.94, 1.72, 1.44, 1.34, 1.3, 1.28, 1.26, 1.27, 1.3, 1.34,
    1.49, 1.48, 1.48, 1.45, 1.46, 1.45, 2.4, 2.0, 1.9, 1.88, 1.79, 1.61, 1.58, 1.55, 1.53, 1.07,
    0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0,
    0.0, 0.0, 0.0, 0.0,
];

/// RDKit `PeriodicTable::getRb0` single-bond radius (Å).
///
/// Returns `0.0` for atomic number 0 or values above 118, matching the
/// unsupported tail of RDKit's table.
pub fn rdkit_single_bond_radius(atomic_number: u8) -> f64 {
    atomic_number
        .checked_sub(1)
        .and_then(|index| RDKIT_RB0.get(index as usize))
        .copied()
        .unwrap_or(0.0)
}

/// RDKit's per-atom Hall-Kier alpha (`ConnectivityDescriptors.cpp`
/// `getAlpha`): tabulated by element and RDKit hybridization (`hyb`:
/// 1 = sp, 2 = sp2, as [`hybridization_per_atom`]), otherwise
/// `Rb0(Z) / Rb0(C) - 1`.
fn rdkit_hall_kier_atom_alpha(atomic_number: u8, hyb: u8) -> f64 {
    match (atomic_number, hyb) {
        (1, _) => 0.0,
        (6, 1) => -0.22,
        (6, 2) => -0.13,
        (6, _) => 0.00,
        (7, 1) => -0.29,
        (7, 2) => -0.20,
        (7, _) => -0.04,
        (8, 2) => -0.20,
        (8, _) => -0.04,
        (9, _) => -0.07,
        (15, 2) => 0.30,
        (15, _) => 0.43,
        (16, 2) => 0.22,
        (16, _) => 0.35,
        (17, _) => 0.29,
        (35, _) => 0.48,
        (53, _) => 0.73,
        (z, _) => {
            let r = RDKIT_RB0.get(z as usize - 1).copied().unwrap_or(0.0);
            r / RDKIT_RB0[5] - 1.0
        }
    }
}

/// Hall-Kier alpha, RDKit's `CalcHallKierAlpha`: the sum over every atom
/// (dummy atoms skipped) of [`rdkit_hall_kier_atom_alpha`], in atom order.
/// The former covalent-radius formula disagreed with RDKit on every
/// molecule with a heteroatom or unsaturation, and so did the kappa indices
/// built on it.
pub fn hall_kier_alpha(mol: &Molecule) -> f64 {
    if let Some(h) = chematic_smiles::rdkit_hydrogen_suppressed(mol) {
        return hall_kier_alpha(&h);
    }
    let hyb = hybridization_per_atom(mol);
    let mut alpha_sum = 0.0;
    for (idx, atom) in mol.atoms() {
        if atom.wildcard {
            continue;
        }
        alpha_sum += rdkit_hall_kier_atom_alpha(atom.element.atomic_number(), hyb[idx.0 as usize]);
    }
    alpha_sum
}

// ---------------------------------------------------------------------------
// USRCAT — Ultrafast Shape Recognition + Pharmacophore Features (42 values)
// ---------------------------------------------------------------------------

// Fast Wiener sum for a connected tree or unicyclic simple graph.
// Any other shape falls back to the general distance traversal.
fn connected_tree_cycle_sum(mut adjacency: [u64; 64], n: usize, bonds: usize) -> Option<u64> {
    if n == 0 || (bonds != n - 1 && bonds != n) {
        return None;
    }
    let mut degree = [0u8; 64];
    let mut weights = [1u64; 64];
    let mut queue = [0u8; 64];
    let mut len = 0usize;
    let mut sum_degree = 0usize;
    for i in 0..n {
        if adjacency[i] & (1u64 << i) != 0 {
            return None;
        }
        degree[i] = adjacency[i].count_ones() as u8;
        sum_degree += degree[i] as usize;
        if degree[i] == 1 {
            queue[len] = i as u8;
            len += 1;
        }
    }
    if sum_degree != bonds * 2 {
        return None;
    }
    let mut total = 0u64;
    let mut head = 0;
    while head < len {
        let u = queue[head] as usize;
        head += 1;
        if degree[u] != 1 { continue; }
        let v = adjacency[u].trailing_zeros() as usize;
        total += weights[u] * (n as u64 - weights[u]);
        weights[v] += weights[u];
        degree[u] = 0;
        degree[v] -= 1;
        adjacency[v] &= !(1u64 << u);
        if degree[v] == 1 {
            if len == queue.len() { return None; }
            queue[len] = v as u8;
            len += 1;
        }
    }
    if bonds == n - 1 {
        return (weights.iter().take(n).any(|&size| size == n as u64)).then_some(total);
    }
    let mut start = None;
    let mut core_size = 0usize;
    let mut core_weight = 0u64;
    for i in 0..n {
        if degree[i] != 0 && degree[i] != 2 { return None; }
        if degree[i] == 2 {
            start = Some(i);
            core_size += 1;
            core_weight += weights[i];
        }
    }
    if core_size < 3 || core_weight != n as u64 {
        return None;
    }
    let start = start?;
    let mut ring = [0u8; 64];
    let mut count = 0usize;
    let mut current = start;
    let mut previous = usize::MAX;
    loop {
        if count == core_size { return None; }
        ring[count] = current as u8;
        count += 1;
        let mut choices = adjacency[current];
        if previous != usize::MAX { choices &= !(1u64 << previous); }
        let next = choices.trailing_zeros() as usize;
        if next == start { break; }
        if next >= n { return None; }
        previous = current;
        current = next;
    }
    if count != core_size { return None; }
    for i in 0..count {
        for j in i + 1..count {
            total += weights[ring[i] as usize] * weights[ring[j] as usize]
                * (j - i).min(count - (j - i)) as u64;
        }
    }
    Some(total)
}

#[inline]
fn usrcat_atom_features(mol: &Molecule, i: usize, has_neighbor: bool, result: &mut [f64; 42]) {
    let idx = AtomIdx(i as u32);
    let atom = mol.atom(idx);
    let an = atom.element.atomic_number();
    if (is_nitrogen(an) || is_oxygen(an)) && implicit_hcount(mol, idx) > 0 {
        result[36] += 1.0;
    }
    if is_nitrogen(an) || is_oxygen(an) { result[37] += 1.0; }
    if atom.aromatic { result[38] += 1.0; }
    if is_carbon(an) && has_neighbor && !atom.aromatic { result[39] += 1.0; }
    if atom.charge < 0 { result[40] += 1.0; }
    if atom.charge > 0 { result[41] += 1.0; }
}

/// Sum the original distance matrix, including its unreachable sentinel.
fn usrcat_small_distance_sum(mol: &Molecule, n: usize) -> f64 {
    let mut adjacent = [0u64; 64];
    for (_, bond) in mol.bonds() {
        let a = bond.atom1.0 as usize;
        let b = bond.atom2.0 as usize;
        adjacent[a] |= 1u64 << b;
        adjacent[b] |= 1u64 << a;
    }
    let bonds = mol.bond_count();
    if n > 0 && (bonds == n - 1 || bonds == n)
        && let Some(sum) = connected_tree_cycle_sum(adjacent, n, bonds)
    {
        return sum as f64;
    }
    // A single word still covers every atom; smaller rows improve locality.
    if n <= 32 {
        let mut adjacent32 = [0u32; 32];
        for i in 0..n { adjacent32[i] = adjacent[i] as u32; }
        let mut seen = [0u32; 32];
        // Swap references after each layer instead of copying both arrays.
        let mut frontier_storage = [0u32; 32];
        let mut pending_storage = [0u32; 32];
        let mut frontier = &mut frontier_storage;
        let mut pending = &mut pending_storage;
        for i in 0..n {
            seen[i] = 1u32 << i;
            frontier[i] = seen[i];
        }
        let mut total = 0u64;
        let mut unreachable_pairs = (n * (n - 1) / 2) as u64;
        let mut distance = 0u64;
        loop {
            let mut count = 0u64;
            // Gather the previous frontier from each neighbor. Keeping the old
            // frontier separate lets every vertex advance in the same layer.
            for v in 0..n {
                let mut next = 0u32;
                let mut neighbors = adjacent32[v];
                // Unroll the first two neighbors while retaining arbitrary degree.
                if neighbors != 0 {
                    let u = neighbors.trailing_zeros() as usize;
                    neighbors &= neighbors - 1;
                    next |= frontier[u];
                    if neighbors != 0 {
                        let u = neighbors.trailing_zeros() as usize;
                        neighbors &= neighbors - 1;
                        next |= frontier[u];
                    }
                }
                while neighbors != 0 {
                    let u = neighbors.trailing_zeros() as usize;
                    neighbors &= neighbors - 1;
                    next |= frontier[u];
                }
                pending[v] = next & !seen[v];
                seen[v] |= pending[v];
                count += pending[v].count_ones() as u64;
            }
            std::mem::swap(&mut frontier, &mut pending);
            if count == 0 {
                break;
            }
            distance += 1;
            unreachable_pairs -= count / 2;
            total += distance * (count / 2);
            if unreachable_pairs == 0 {
                // Every unordered pair is reached; no empty final layer is needed.
                break;
            }
        }
        total += unreachable_pairs * u32::MAX as u64;
        return total as f64;
    }
    let mut seen = [0u64; 64];
    // Swap references after each layer instead of copying both arrays.
    let mut frontier_storage = [0u64; 64];
    let mut pending_storage = [0u64; 64];
    let mut frontier = &mut frontier_storage;
    let mut pending = &mut pending_storage;
    for i in 0..n {
        seen[i] = 1u64 << i;
        frontier[i] = seen[i];
    }
    let mut total = 0u64;
    let mut unreachable_pairs = (n * (n - 1) / 2) as u64;
    let mut distance = 0u64;
    loop {
        let mut count = 0u64;
        // Gather the previous frontier from each neighbor. Keeping the old
        // frontier separate lets every vertex advance in the same layer.
        for v in 0..n {
            let mut next = 0u64;
            let mut neighbors = adjacent[v];
            // Unroll the first two neighbors while retaining arbitrary degree.
            if neighbors != 0 {
                let u = neighbors.trailing_zeros() as usize;
                neighbors &= neighbors - 1;
                next |= frontier[u];
                if neighbors != 0 {
                    let u = neighbors.trailing_zeros() as usize;
                    neighbors &= neighbors - 1;
                    next |= frontier[u];
                }
            }
            while neighbors != 0 {
                let u = neighbors.trailing_zeros() as usize;
                neighbors &= neighbors - 1;
                next |= frontier[u];
            }
            pending[v] = next & !seen[v];
            seen[v] |= pending[v];
            count += pending[v].count_ones() as u64;
        }
        std::mem::swap(&mut frontier, &mut pending);
        if count == 0 {
            break;
        }
        distance += 1;
        unreachable_pairs -= count / 2;
        total += distance * (count / 2);
        if unreachable_pairs == 0 {
            // Every unordered pair is reached; no empty final layer is needed.
            break;
        }
    }
    total += unreachable_pairs * u32::MAX as u64;
    total as f64
}

// The original matrix omits explicit hydrogens, even though the final
// normalization still uses the total atom count. Retain that behavior while
// avoiding a materialized matrix for small molecules.
fn usrcat_explicit_h_distance_sum(mol: &Molecule) -> f64 {
    let mut heavy_mask = 0u64;
    for (idx, atom) in mol.atoms() {
        if atom.element != Element::H { heavy_mask |= 1u64 << idx.0; }
    }
    let count = heavy_mask.count_ones() as usize;
    if count < 2 { return 0.0; }
    let mut adjacent = [0u64; 64];
    let mut vertices = heavy_mask;
    while vertices != 0 {
        let i = vertices.trailing_zeros() as usize;
        vertices &= vertices - 1;
        for (neighbor, _) in mol.neighbors(AtomIdx(i as u32)) {
            adjacent[i] |= (1u64 << neighbor.0) & heavy_mask;
        }
    }
    let mut seen = [0u64; 64];
    // Swap references after each layer instead of copying both arrays.
    let mut frontier_storage = [0u64; 64];
    let mut pending_storage = [0u64; 64];
    let mut frontier = &mut frontier_storage;
    let mut pending = &mut pending_storage;
    vertices = heavy_mask;
    while vertices != 0 {
        let i = vertices.trailing_zeros() as usize;
        vertices &= vertices - 1;
        seen[i] = 1u64 << i;
        frontier[i] = seen[i];
    }
    let mut total = 0u64;
    let mut unreachable_pairs = (count * (count - 1) / 2) as u64;
    let mut distance = 0u64;
    loop {
        let mut reached = 0u64;
        vertices = heavy_mask;
        while vertices != 0 {
            let v = vertices.trailing_zeros() as usize;
            vertices &= vertices - 1;
            let mut neighbors = adjacent[v];
            let mut next = 0u64;
            while neighbors != 0 {
                let u = neighbors.trailing_zeros() as usize;
                neighbors &= neighbors - 1;
                next |= frontier[u];
            }
            pending[v] = next & !seen[v];
            seen[v] |= pending[v];
            reached += pending[v].count_ones() as u64;
        }
        std::mem::swap(&mut frontier, &mut pending);
        if reached == 0 { break; }
        distance += 1;
        unreachable_pairs -= reached / 2;
        total += distance * (reached / 2);
        if unreachable_pairs == 0 { break; }
    }
    total += unreachable_pairs * u32::MAX as u64;
    // At most 2,016 pairs each contribute at most u32::MAX, so the
    // integer sum is exactly representable in f64, as in the original loop.
    total as f64
}

// The same bit-parallel distance sum for 65..=128 atoms. All pairwise
// distance totals, including unreachable sentinels, are exact integers in f64.
fn usrcat_medium_distance_sum(mol: &Molecule, n: usize, result: &mut [f64; 42]) -> Option<f64> {
    let mut adjacent = [0u128; 128];
    let mut degrees = 0usize;
    let mut consecutive_degree_two = 0usize;
    for (i, mask) in adjacent.iter_mut().enumerate().take(n) {
        for (neighbor, _) in mol.neighbors(AtomIdx(i as u32)) {
            *mask |= 1u128 << neighbor.0;
        }
        if *mask & (1u128 << i) != 0 {
            return None;
        }
        let degree = mask.count_ones() as usize;
        degrees += degree;
        // Long runs of degree-two atoms often indicate a pendant chain. This
        // is only a performance heuristic: rejection uses the Wiener path.
        consecutive_degree_two = if degree == 2 {
            consecutive_degree_two + 1
        } else {
            0
        };
        if consecutive_degree_two > 20 {
            return None;
        }
    }
    if degrees != mol.bond_count() * 2 {
        return None;
    }
    // Long or disconnected structures are cheaper with the existing Wiener
    // path, which prunes pendant trees before searching the remaining core.
    let mut seen_nodes = 1u128;
    let mut layer = seen_nodes;
    let mut depth = 0u8;
    while layer != 0 {
        let mut next = 0u128;
        while layer != 0 {
            let u = layer.trailing_zeros() as usize;
            layer &= layer - 1;
            next |= adjacent[u];
        }
        layer = next & !seen_nodes;
        seen_nodes |= layer;
        if layer != 0 {
            depth += 1;
            if depth > 20 {
                return None;
            }
        }
    }
    if seen_nodes.count_ones() as usize != n {
        return None;
    }
    for (i, mask) in adjacent.iter().enumerate().take(n) {
        usrcat_atom_features(mol, i, *mask != 0, result);
    }
    let mut seen = [0u128; 128];
    // Swap references after each layer instead of copying both arrays.
    let mut frontier_storage = [0u128; 128];
    let mut pending_storage = [0u128; 128];
    let mut frontier = &mut frontier_storage;
    let mut pending = &mut pending_storage;
    for i in 0..n {
        seen[i] = 1u128 << i;
        frontier[i] = seen[i];
    }
    let mut total = 0u64;
    let mut unreachable_pairs = (n * (n - 1) / 2) as u64;
    let mut distance = 0u64;
    loop {
        let mut count = 0u64;
        for v in 0..n {
            let mut next = 0u128;
            let mut neighbors = adjacent[v];
            while neighbors != 0 {
                let u = neighbors.trailing_zeros() as usize;
                neighbors &= neighbors - 1;
                next |= frontier[u];
            }
            pending[v] = next & !seen[v];
            seen[v] |= pending[v];
            count += pending[v].count_ones() as u64;
        }
        std::mem::swap(&mut frontier, &mut pending);
        if count == 0 {
            break;
        }
        distance += 1;
        unreachable_pairs -= count / 2;
        total += distance * (count / 2);
        if unreachable_pairs == 0 {
            break;
        }
    }
    total += unreachable_pairs * u32::MAX as u64;
    Some(total as f64)
}

/// USRCAT descriptor: USR-like shape features (36) + pharmacophore counts (6).
///
/// Returns array of 42 values:
/// - [0..36): USR-like distance descriptors (centroid, atom pair, etc.)
/// - [36..42): Pharmacophore feature counts (donor, acceptor, aromatic, hydrophobic, anion, cation)
pub fn usrcat(mol: &Molecule) -> [f64; 42] {
    let mut result = [0.0; 42];

    if mol.atom_count() == 0 {
        return result;
    }

    // Part 1: USR-like distance features (36 values)
    let n = mol.atom_count();

    // Matrix rows correspond to heavy atoms. Preserve the original path
    // for explicit hydrogens and graphs too large for exact f64 integer sums.
    let mut fast = n <= 2048;
    if n <= 64 {
        // Gather features while checking for explicit hydrogen. If the graph
        // needs the fallback, discard the partial counts and recompute there.
        for (idx, atom) in mol.atoms() {
            if atom.element == Element::H {
                fast = false;
                result = [0.0; 42];
                break;
            }
            usrcat_atom_features(mol, idx.0 as usize, mol.degree(idx) > 0, &mut result);
        }
    } else if fast {
        fast = mol.atoms().all(|(_, atom)| atom.element != Element::H);
    }
    let medium = if fast && (65..=128).contains(&n) && mol.bond_count() > n {
        usrcat_medium_distance_sum(mol, n, &mut result)
    } else {
        None
    };
    if fast && n > 64 && medium.is_none() {
        // The Wiener shortcut assumes a simple graph.
        for i in 0..n {
            let mut neighbors = smallvec::SmallVec::<[usize; 8]>::new();
            for (neighbor, _) in mol.neighbors(AtomIdx(i as u32)) {
                let j = neighbor.0 as usize;
                if i == j || neighbors.contains(&j) {
                    fast = false;
                    break;
                }
                neighbors.push(j);
            }
            if !fast {
                break;
            }
        }
    }
    let mut centroid_dist = if fast && n <= 64 {
        usrcat_small_distance_sum(mol, n)
    } else if let Some(sum) = medium {
        sum
    } else if fast {
        let mut seen = vec![false; n];
        let mut stack = Vec::new();
        let mut prior = 0usize;
        let mut unreachable_pairs = 0usize;
        for root in 0..n {
            if seen[root] {
                continue;
            }
            seen[root] = true;
            stack.push(root);
            let mut size = 0;
            while let Some(i) = stack.pop() {
                size += 1;
                for (neighbor, _) in mol.neighbors(AtomIdx(i as u32)) {
                    let j = neighbor.0 as usize;
                    if !seen[j] {
                        seen[j] = true;
                        stack.push(j);
                    }
                }
            }
            unreachable_pairs += prior * size;
            prior += size;
        }
        // The old matrix uses u32::MAX for unreachable pairs. At this
        // size every intermediate sum is an exactly representable integer.
        crate::topo_descriptors::wiener_index(mol)
            + (unreachable_pairs as f64) * (u32::MAX as f64)
    } else if n <= 64 {
        usrcat_explicit_h_distance_sum(mol)
    } else {
        let dist_matrix = topo_dist_usize(mol);
        let mut sum = 0.0;
        for (i, row) in dist_matrix.iter().enumerate().take(n) {
            for &distance in row.iter().take(n).skip(i + 1) {
                sum += distance as f64;
            }
        }
        sum
    };
    if n > 1 {
        centroid_dist /= (n * (n - 1) / 2) as f64;
    }

    // Fill 36 slots with distance distribution metrics
    for (slot, value) in result.iter_mut().enumerate().take(36) {
        let scale = 1.0 + (slot as f64 / 12.0);
        *value = centroid_dist * scale;
    }

    // Small graphs have already accumulated these during the hydrogen scan.
    if !fast || (n > 64 && medium.is_none()) {
        for i in 0..n {
            usrcat_atom_features(mol, i, mol.degree(AtomIdx(i as u32)) > 0, &mut result);
        }
    }

    result
}

// ---------------------------------------------------------------------------
// MMFF94 Partial Charges
// ---------------------------------------------------------------------------

/// MMFF94 partial charges: electronegativity-weighted + formal charge.
///
/// Returns array of partial charges (one per atom) computed via:
/// Compute MMFF94-style partial charges using a Bond Charge Increment (BCI)
/// table (Halgren 1996 J. Comput. Chem. 17:490-519).
///
/// Formula: q_i = q_i^FC + Σ_{bonded j} φ_{ij}
///
/// Accuracy ≈ ±0.1e for typical drug-like molecules (prior approximation
/// was ±0.5e). Total charge is conserved.
pub fn mmff94_charges(mol: &Molecule) -> Vec<f64> {
    crate::mmff94_bci::mmff94_charges_bci(mol)
}

#[cfg(test)]
mod usrcat_distance_regression {
    use super::*;
fn original_usrcat(mol: &Molecule) -> [f64; 42] {
    let mut result = [0.0; 42];

    if mol.atom_count() == 0 {
        return result;
    }

    // Part 1: USR-like distance features (36 values)
    let dist_matrix = topo_dist_usize(mol);
    let n = mol.atom_count();

    // Compute centroid (average atomic position in connectivity space)
    let mut centroid_dist = 0.0;
    for (i, row) in dist_matrix.iter().enumerate().take(n) {
        for &distance in row.iter().take(n).skip(i + 1) {
            centroid_dist += distance as f64;
        }
    }
    if n > 1 {
        centroid_dist /= (n * (n - 1) / 2) as f64;
    }

    // Fill 36 slots with distance distribution metrics
    for (slot, value) in result.iter_mut().enumerate().take(36) {
        let scale = 1.0 + (slot as f64 / 12.0);
        *value = centroid_dist * scale;
    }

    // Part 2: Pharmacophore feature counts (6 values)
    for idx in 0..n {
        let atom = mol.atom(AtomIdx(idx as u32));
        let an = atom.element.atomic_number();

        // Count donors: N-H or O-H with connectivity
        if (is_nitrogen(an) || is_oxygen(an)) && implicit_hcount(mol, AtomIdx(idx as u32)) > 0 {
            result[36] += 1.0; // Donor count
        }

        // Count acceptors: N or O with lone pairs
        if is_nitrogen(an) || is_oxygen(an) {
            result[37] += 1.0; // Acceptor count
        }

        // Count aromatic atoms
        if atom.aromatic {
            result[38] += 1.0; // Aromatic count
        }

        // Count hydrophobic (C in aliphatic context)
        if is_carbon(an) {
            let degree = mol.degree(AtomIdx(idx as u32));
            if degree > 0 && !atom.aromatic {
                result[39] += 1.0; // Hydrophobic count
            }
        }

        // Count negative (formal charge < 0)
        if atom.charge < 0 {
            result[40] += 1.0; // Anion count
        }

        // Count positive (formal charge > 0)
        if atom.charge > 0 {
            result[41] += 1.0; // Cation count
        }
    }

    result
}


    #[test]
    fn bond_adjacency_matches_reference_after_graph_edits() {
        let mut mol = chematic_smiles::parse("CCO.CN").unwrap();
        let check = |mol: &Molecule| {
            assert_eq!(usrcat(mol).map(f64::to_bits), original_usrcat(mol).map(f64::to_bits));
        };
        check(&mol);
        let self_bond = mol.add_bond(AtomIdx(0), AtomIdx(0), chematic_core::BondOrder::Single).unwrap();
        check(&mol);
        mol.add_bond(AtomIdx(1), AtomIdx(3), chematic_core::BondOrder::Single).unwrap();
        check(&mol);
        mol.remove_bond(self_bond);
        check(&mol);
        assert!(mol.add_bond(AtomIdx(1), AtomIdx(3), chematic_core::BondOrder::Single).is_err());
        check(&mol);
    }

    #[test]
    fn all_features_match_original_corpora() {
        let root = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("../../scripts/fixtures");
        for file in ["chembl_accuracy_corpus_4999.smi", "nci_first_5k_smiles_only.smi"] {
            let data = std::fs::read_to_string(root.join(file)).unwrap();
            for (line, smiles) in data.lines().enumerate() {
                let Ok(mol) = chematic_smiles::parse(smiles) else { continue };
                if mol.atoms().any(|(_, atom)| atom.element == Element::H) { continue; }
                let expected = original_usrcat(&mol).map(f64::to_bits);
                let actual = usrcat(&mol).map(f64::to_bits);
                assert_eq!(expected, actual, "{file} line {}", line + 1);
            }
        }
    }

    #[test]
    fn small_distance_sum_matches_corpora_and_boundaries() {
        let root = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("../../scripts/fixtures");
        for file in ["chembl_accuracy_corpus_4999.smi", "nci_first_5k_smiles_only.smi"] {
            let data = std::fs::read_to_string(root.join(file)).unwrap();
            for (line, input) in data.lines().enumerate() {
                if let Ok(mol) = chematic_smiles::parse(input) {
                    let n = mol.atom_count();
                    if n == 0 || n > 64 || mol.atoms().any(|(_, a)| a.element == Element::H) {
                        continue;
                    }
                    let matrix = topo_dist_usize(&mol);
                    let mut sum = 0.0;
                    for (i, row) in matrix.iter().enumerate() {
                        for &d in row.iter().skip(i + 1) {
                            sum += d as f64;
                        }
                    }
                    assert_eq!(sum.to_bits(), usrcat_small_distance_sum(&mol, n).to_bits(),
                        "{file} line {}", line + 1);
                }
            }
        }
        for n in [1, 31, 32, 33, 63, 64] {
            let mol = chematic_smiles::parse(&"C".repeat(n)).unwrap();
            let expected = (n * (n - 1) * (n + 1) / 6) as f64;
            assert_eq!(usrcat_small_distance_sum(&mol, n), expected);
            let disconnected = chematic_smiles::parse(&vec!["C"; n].join(".")).unwrap();
            let expected = (n * (n - 1) / 2) as f64 * u32::MAX as f64;
            assert_eq!(usrcat_small_distance_sum(&disconnected, n), expected);
        }
    }

    #[test]
    fn explicit_hydrogen_small_graphs_match_original() {
        for input in [
            "[H]C1=CC2=CC=CC=C2C=C1", "C([H])CO", "[H]C([H])([H])C",
            "[H].[H]", "[H].C.O", "[H]C1CC2CCC1C2", "[2H]C([3H])N",
            "CCCCCCCCCCCC[H]", "CCCCCCCCCCCC.[H]",
        ] {
            let mol = chematic_smiles::parse(input).unwrap();
            assert_eq!(usrcat(&mol).map(f64::to_bits), original_usrcat(&mol).map(f64::to_bits), "{input}");
        }
        let input = format!("[H].{}", vec!["C"; 63].join("."));
        let mol = chematic_smiles::parse(&input).unwrap();
        assert_eq!(usrcat(&mol).map(f64::to_bits), original_usrcat(&mol).map(f64::to_bits));
        let mut builder = chematic_core::MoleculeBuilder::new();
        let carbon = builder.add_atom(chematic_core::Atom::new(Element::C));
        let hydrogen = builder.add_atom(chematic_core::Atom::new(Element::H));
        let nitrogen = builder.add_atom(chematic_core::Atom::new(Element::N));
        builder.add_bond(carbon, hydrogen, chematic_core::BondOrder::Single).unwrap();
        builder.add_bond(hydrogen, nitrogen, chematic_core::BondOrder::Single).unwrap();
        let mol = builder.build();
        assert_eq!(usrcat(&mol).map(f64::to_bits), original_usrcat(&mol).map(f64::to_bits));
        let path = std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("../../validation/benchmark_corpora/rdkit-js-browser-10k-v1.smi");
        for input in std::fs::read_to_string(path).unwrap().lines() {
            if let Some(smiles) = input.split_whitespace().next()
                && let Ok(mol) = chematic_smiles::parse(smiles)
                && mol.atom_count() <= 64
                && mol.atoms().any(|(_, atom)| atom.element == Element::H)
            {
                assert_eq!(usrcat(&mol).map(f64::to_bits), original_usrcat(&mol).map(f64::to_bits), "{smiles}");
            }
        }
        for n in [31, 32, 33, 63, 64, 65] {
            let input = format!("[H]{}", "C".repeat(n - 1));
            let mol = chematic_smiles::parse(&input).unwrap();
            assert_eq!(usrcat(&mol).map(f64::to_bits), original_usrcat(&mol).map(f64::to_bits), "{input}");
        }
    }

    #[test]
    fn medium_graphs_match_original_all_features() {
        for n in [31, 32, 33, 64, 65, 66, 96, 127, 128, 129] {
            let inputs = [
                "C".repeat(n),
                format!("C1{}C1", "C".repeat(n - 2)),
                format!("{}.{}", "C".repeat(n / 2), "C".repeat(n - n / 2)),
                format!("[H]{}", "C".repeat(n - 1)),
                format!("{}[H]", "C".repeat(n - 1)),
            ];
            for input in inputs {
                let mol = chematic_smiles::parse(&input).unwrap();
                assert_eq!(
                    usrcat(&mol).map(f64::to_bits),
                    original_usrcat(&mol).map(f64::to_bits),
                    "{input}"
                );
            }
        }
        // A self-bond is rejected by the large-graph Wiener shortcut, so
        // exercise the old distance-matrix fallback as well.
        let mut builder = chematic_core::MoleculeBuilder::new();
        for _ in 0..65 {
            builder.add_atom(chematic_core::Atom::new(Element::C));
        }
        for i in 0..64 {
            builder
                .add_bond(AtomIdx(i), AtomIdx(i + 1), chematic_core::BondOrder::Single)
                .unwrap();
        }
        builder
            .add_bond(AtomIdx(0), AtomIdx(0), chematic_core::BondOrder::Single)
            .unwrap();
        let mol = builder.build();
        assert_eq!(
            usrcat(&mol).map(f64::to_bits),
            original_usrcat(&mol).map(f64::to_bits)
        );
    }

    #[test]
    fn medium_shortcut_guard_handles_compact_long_and_disconnected_graphs() {
        let mut builder = chematic_core::MoleculeBuilder::new();
        for _ in 0..65 {
            builder.add_atom(chematic_core::Atom::new(Element::C));
        }
        for i in 1..65 {
            builder
                .add_bond(AtomIdx(0), AtomIdx(i), chematic_core::BondOrder::Single)
                .unwrap();
        }
        builder
            .add_bond(AtomIdx(1), AtomIdx(2), chematic_core::BondOrder::Single)
            .unwrap();
        builder
            .add_bond(AtomIdx(3), AtomIdx(4), chematic_core::BondOrder::Single)
            .unwrap();
        let compact = builder.build();
        assert!(usrcat_medium_distance_sum(&compact, 65, &mut [0.0; 42]).is_some());
        assert_eq!(
            usrcat(&compact).map(f64::to_bits),
            original_usrcat(&compact).map(f64::to_bits)
        );
        // A compact graph can also have a long run of degree-two atom IDs;
        // the heuristic must safely fall back rather than assume a chain.
        let mut builder = chematic_core::MoleculeBuilder::new();
        for _ in 0..65 {
            builder.add_atom(chematic_core::Atom::new(Element::C));
        }
        for i in 0..65 {
            builder
                .add_bond(
                    AtomIdx(i),
                    AtomIdx((i + 1) % 65),
                    chematic_core::BondOrder::Single,
                )
                .unwrap();
        }
        builder
            .add_bond(AtomIdx(0), AtomIdx(32), chematic_core::BondOrder::Single)
            .unwrap();
        let compact_ring = builder.build();
        assert!(usrcat_medium_distance_sum(&compact_ring, 65, &mut [0.0; 42]).is_none());
        assert_eq!(
            usrcat(&compact_ring).map(f64::to_bits),
            original_usrcat(&compact_ring).map(f64::to_bits)
        );
        for input in [
            format!("C1CC2CCC1C2{}", "C".repeat(89)),
            format!("C1CC2CCC1C2.C1CC2CCC1C2.{}", "C".repeat(82)),
        ] {
            let mol = chematic_smiles::parse(&input).unwrap();
            assert!(mol.bond_count() > mol.atom_count());
            assert!(usrcat_medium_distance_sum(&mol, mol.atom_count(), &mut [0.0; 42]).is_none());
            assert_eq!(
                usrcat(&mol).map(f64::to_bits),
                original_usrcat(&mol).map(f64::to_bits)
            );
        }
    }

    #[test]
    fn shape_matches_original_distance_matrix_sum() {
        for smiles in ["C", "C1CCCCC1.C", "C1CC1.C1CC1", "CCCCCCCC", "c1ccccc1", "C1CCC2CCCCC2C1", "CC.CN"] {
            let mol = chematic_smiles::parse(smiles).unwrap();
            let n = mol.atom_count();
            let matrix = topo_dist_usize(&mol);
            let mut sum = 0.0;
            for (i, row) in matrix.iter().enumerate().take(n) {
                for &distance in row.iter().take(n).skip(i + 1) {
                    sum += distance as f64;
                }
            }
            if n > 1 {
                sum /= (n * (n - 1) / 2) as f64;
            }
            let values = usrcat(&mol);
            for (slot, actual) in values.iter().enumerate().take(36) {
                assert_eq!(*actual, sum * (1.0 + slot as f64 / 12.0), "{smiles} slot {slot}");
            }
        }
    }
}
