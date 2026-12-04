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

// For elements 3..=10 the quantum factor is exactly one. Precompute the
// original division for small hydrogen counts and heavy-atom degrees; all
// other inputs retain the general calculation below.
const fn common_intrinsic_table() -> [[[f64; 9]; 9]; 8] {
    let mut table = [[[0.0; 9]; 9]; 8];
    let mut z = 0usize;
    while z < 8 {
        let mut h = 0usize;
        while h < 9 {
            let base = if h < z + 1 {
                (z + 1 - h) as f64 + 1.0
            } else {
                1.0
            };
            let mut degree = 0usize;
            while degree < 9 {
                table[z][h][degree] = if degree == 0 {
                    base
                } else {
                    base / degree as f64
                };
                degree += 1;
            }
            h += 1;
        }
        z += 1;
    }
    table
}
const COMMON_INTRINSIC: [[[f64; 9]; 9]; 8] = common_intrinsic_table();

#[cfg(test)]
#[test]
fn common_intrinsic_table_preserves_original_rounding() {
    for z in 3..=10 {
        for (h, row) in COMMON_INTRINSIC[(z - 3) as usize].iter().enumerate() {
            for (degree, &actual) in row.iter().enumerate() {
                let pqn = principal_quantum_number(z);
                let delta_v = (valence_electrons(z) as f64 - h as f64).max(0.0);
                let base = (2.0 / pqn).powi(2) * delta_v + 1.0;
                let expected = if degree == 0 {
                    base
                } else {
                    base / degree as f64
                };
                assert_eq!(actual.to_bits(), expected.to_bits());
            }
        }
    }
}

fn intrinsic_value(atom: &chematic_core::Atom, degree: usize, hcount: u8) -> f64 {
    let z = atom.element.atomic_number();
    let h_sum = hcount as usize + atom.hydrogen_count.unwrap_or(0) as usize;
    if (3..=10).contains(&z) && h_sum < 9 && degree < 9 {
        return COMMON_INTRINSIC[(z - 3) as usize][h_sum][degree];
    }
    let pqn = principal_quantum_number(z);
    let zv = valence_electrons(z) as f64;
    let h_total = hcount as f64 + atom.hydrogen_count.unwrap_or(0) as f64;
    let delta_v = (zv - h_total).max(0.0);
    let delta = degree as f64;
    let base = (2.0 / pqn).powi(2) * delta_v + 1.0;
    if delta > 0.0 { base / delta } else { base }
}

// Expand eight adjacency bits into distance bytes in one copy. The matrix
// diagonal is reset after expansion, including for a self-bond.
const fn adjacency_rows() -> [[u8; 8]; 256] {
    let mut table = [[127; 8]; 256];
    let mut bits = 0;
    while bits < 256 {
        let mut i = 0;
        while i < 8 {
            if bits & (1 << i) != 0 {
                table[bits][i] = 1;
            }
            i += 1;
        }
        bits += 1;
    }
    table
}
const ADJACENCY_ROWS: [[u8; 8]; 256] = adjacency_rows();

#[cfg(test)]
#[test]
fn adjacency_rows_match_individual_bits() {
    for (bits, row) in ADJACENCY_ROWS.iter().enumerate() {
        for (i, &value) in row.iter().enumerate() {
            assert_eq!(value, if bits & (1 << i) != 0 { 1 } else { 127 });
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
    adjacency: &[u64; 64],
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
            let mut neighbors = adjacency[u];
            while neighbors != 0 {
                let v = neighbors.trailing_zeros() as usize;
                neighbors &= neighbors - 1;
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
    let heavy_mask = if n <= 64 {
        heavy.iter().fold(0u64, |mask, &i| mask | (1u64 << i))
    } else {
        0
    };
    let mut is_heavy = smallvec::SmallVec::<[bool; 64]>::new();
    if n > 64 {
        is_heavy.resize(n, false);
        for &i in &heavy {
            is_heavy[i] = true;
        }
    }
    let mut masks = [0u64; 64];
    let mut intrinsic = vec![0.0f64; n];
    let mut adjacency = Vec::<smallvec::SmallVec<[usize; 4]>>::new();
    if n <= 64 {
        for &i in &heavy {
            let idx = AtomIdx(i as u32);
            let atom = mol.atom(idx);
            let mut degree = 0usize;
            let mut aromatic_count = 0usize;
            let mut non_aromatic_sum = 0i32;
            for (neighbor, bond_idx) in mol.neighbors(idx) {
                let j = neighbor.0 as usize;
                if heavy_mask & (1u64 << j) != 0 {
                    masks[i] |= 1u64 << j;
                    degree += 1;
                }
                let bond = mol.bond(bond_idx);
                if bond.order == chematic_core::BondOrder::Aromatic {
                    aromatic_count += 1;
                } else if bond.order != chematic_core::BondOrder::Dative || bond.atom1 != idx {
                    non_aromatic_sum += bond.order.order_int() as i32;
                }
            }
            let hcount = chematic_core::valence::implicit_hcount_from_sums(
                atom,
                aromatic_count,
                non_aromatic_sum,
            );
            intrinsic[i] = intrinsic_value(atom, degree, hcount);
        }
    } else {
        adjacency.resize_with(n, smallvec::SmallVec::new);
        for &i in &heavy {
            adjacency[i] = mol
                .neighbors(AtomIdx(i as u32))
                .map(|(nb, _)| nb.0 as usize)
                .filter(|&j| is_heavy[j])
                .collect();
        }
    }

    // ── Intrinsic state I_i ──────────────────────────────────────────────────
    // I_i = ((2/N)² · δᵥ + 1) / δ   when δ > 0
    //      = (2/N)² · δᵥ + 1         when δ = 0  (isolated heavy atom)
    if n > 64 {
        for &i in &heavy {
            let idx = AtomIdx(i as u32);
            let atom = mol.atom(idx);
            intrinsic[i] = intrinsic_value(atom, adjacency[i].len(), implicit_hcount(mol, idx));
        }
    }

    // ── EState perturbation ──────────────────────────────────────────────────
    // S_i = I_i + Σ_{j≠i} (I_i − I_j) / r_ij²
    // r_ij = topological distance + 1 (Kier & Hall, 1991) — the "+1" is not
    // an off-by-one, it's part of the definition (adjacent atoms get r_ij=2).
    // All intrinsic values are finite and strictly positive. When they are
    // equal, every pair contributes exactly zero, including across components.
    if let Some((&first, rest)) = heavy.split_first()
        && rest.iter().all(|&i| intrinsic[i] == intrinsic[first])
    {
        return intrinsic;
    }
    let mut estate = intrinsic.clone();
    // Prefer the matrix for small graphs and for single-ring graphs up to
    // 24 atoms; retain the tree/single-ring shortcut for larger inputs.
    if n > 16
        && n <= 64
        && (mol.bond_count() < n || n > 24)
        && mol.bond_count() <= n
        && simple_graph_estate(&heavy, &masks, &intrinsic, &mut estate)
    {
        return estate;
    }
    if n <= 16 {
        // Floyd-Warshall over 16 distances per SIMD vector. A real path has
        // at most 15 edges; 127 denotes unreachable and additions stay <256.
        let mut distances = [[127u8; 16]; 16];
        for &i in &heavy {
            for (offset, chunk) in distances[i].as_chunks_mut::<8>().0.iter_mut().enumerate() {
                let bits = ((masks[i] >> (offset * 8)) & 255) as usize;
                chunk.copy_from_slice(&ADJACENCY_ROWS[bits]);
            }
            distances[i][i] = 0;
        }
        // An unreachable offset is 127; adding any row entry remains in
        // 127..=254, so min leaves the old row unchanged without a branch.
        for &k in &heavy {
            let row = distances[k];
            let lower = wide::u8x16::new(row[..16].try_into().unwrap());
            for &i in &heavy {
                let d = distances[i][k];
                let offset = wide::u8x16::splat(d);
                let a = wide::u8x16::new(distances[i][..16].try_into().unwrap());
                distances[i][..16].copy_from_slice(&(a.min(lower + offset)).to_array());
            }
        }
        for (position, &i) in heavy.iter().enumerate() {
            // Every target is later than i, so keep i in a register without
            // changing the order of additions to either endpoint.
            let mut current = estate[i];
            let mut dists = distances[i];
            for d in &mut dists {
                if *d == 127 {
                    *d = 0;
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
                    current += values[0];
                    estate[j] -= values[0];
                    current += values[1];
                    estate[k] -= values[1];
                } else {
                    for &v in pair {
                        let r = dists[v];
                        if r != 0 {
                            let rij = (r as usize + 1) as f64;
                            let contribution = (intrinsic[i] - intrinsic[v]) / (rij * rij);
                            current += contribution;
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
                    current += contribution;
                    estate[*j] -= contribution;
                }
            }
            estate[i] = current;
        }
        return estate;
    }
    if n <= 32 {
        // Floyd-Warshall over 16 distances per SIMD vector. A real path has
        // at most 31 edges; 127 denotes unreachable and additions stay <256.
        let mut distances = [[127u8; 32]; 32];
        for &i in &heavy {
            for (offset, chunk) in distances[i].as_chunks_mut::<8>().0.iter_mut().enumerate() {
                let bits = ((masks[i] >> (offset * 8)) & 255) as usize;
                chunk.copy_from_slice(&ADJACENCY_ROWS[bits]);
            }
            distances[i][i] = 0;
        }
        // An unreachable offset is 127; adding any row entry remains in
        // 127..=254, so min leaves the old row unchanged without a branch.
        for &k in &heavy {
            let row = distances[k];
            let lower = wide::u8x16::new(row[..16].try_into().unwrap());
            let upper = wide::u8x16::new(row[16..].try_into().unwrap());
            for &i in &heavy {
                let d = distances[i][k];
                let offset = wide::u8x16::splat(d);
                let a = wide::u8x16::new(distances[i][..16].try_into().unwrap());
                let b = wide::u8x16::new(distances[i][16..].try_into().unwrap());
                distances[i][..16].copy_from_slice(&(a.min(lower + offset)).to_array());
                distances[i][16..].copy_from_slice(&(b.min(upper + offset)).to_array());
            }
        }
        for (position, &i) in heavy.iter().enumerate() {
            // Every target is later than i, so keep i in a register without
            // changing the order of additions to either endpoint.
            let mut current = estate[i];
            let mut dists = distances[i];
            for d in &mut dists {
                if *d == 127 {
                    *d = 0;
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
                    current += values[0];
                    estate[j] -= values[0];
                    current += values[1];
                    estate[k] -= values[1];
                } else {
                    for &v in pair {
                        let r = dists[v];
                        if r != 0 {
                            let rij = (r as usize + 1) as f64;
                            let contribution = (intrinsic[i] - intrinsic[v]) / (rij * rij);
                            current += contribution;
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
                    current += contribution;
                    estate[*j] -= contribution;
                }
            }
            estate[i] = current;
        }
        return estate;
    }
    if n <= 48 {
        // Floyd-Warshall over 16 distances per SIMD vector. A real path has
        // at most 47 edges; 127 denotes unreachable and additions stay <256.
        let mut distances = [[127u8; 48]; 48];
        for &i in &heavy {
            for (offset, chunk) in distances[i].as_chunks_mut::<8>().0.iter_mut().enumerate() {
                let bits = ((masks[i] >> (offset * 8)) & 255) as usize;
                chunk.copy_from_slice(&ADJACENCY_ROWS[bits]);
            }
            distances[i][i] = 0;
        }
        // An unreachable offset is 127; adding any row entry remains in
        // 127..=254, so min leaves the old row unchanged without a branch.
        for &k in &heavy {
            let row = distances[k];
            let lower = wide::u8x16::new(row[..16].try_into().unwrap());
            let upper = wide::u8x16::new(row[16..32].try_into().unwrap());
            let high = wide::u8x16::new(row[32..].try_into().unwrap());
            for &i in &heavy {
                let d = distances[i][k];
                let offset = wide::u8x16::splat(d);
                let a = wide::u8x16::new(distances[i][..16].try_into().unwrap());
                let b = wide::u8x16::new(distances[i][16..32].try_into().unwrap());
                let c = wide::u8x16::new(distances[i][32..].try_into().unwrap());
                distances[i][..16].copy_from_slice(&(a.min(lower + offset)).to_array());
                distances[i][16..32].copy_from_slice(&(b.min(upper + offset)).to_array());
                distances[i][32..].copy_from_slice(&(c.min(high + offset)).to_array());
            }
        }
        for (position, &i) in heavy.iter().enumerate() {
            let mut current = estate[i];
            let mut dists = distances[i];
            for d in &mut dists {
                if *d == 127 {
                    *d = 0;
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
                    current += values[0];
                    estate[j] -= values[0];
                    current += values[1];
                    estate[k] -= values[1];
                } else {
                    for &v in pair {
                        let r = dists[v];
                        if r != 0 {
                            let rij = (r as usize + 1) as f64;
                            let contribution = (intrinsic[i] - intrinsic[v]) / (rij * rij);
                            current += contribution;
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
                    current += contribution;
                    estate[*j] -= contribution;
                }
            }
            estate[i] = current;
        }
        return estate;
    }
    if n <= 64 {
        // Floyd-Warshall over 16 distances per SIMD vector. A real path has
        // at most 63 edges; 127 denotes unreachable and additions stay <256.
        let mut distances = [[127u8; 64]; 64];
        for &i in &heavy {
            for (offset, chunk) in distances[i].as_chunks_mut::<8>().0.iter_mut().enumerate() {
                let bits = ((masks[i] >> (offset * 8)) & 255) as usize;
                chunk.copy_from_slice(&ADJACENCY_ROWS[bits]);
            }
            distances[i][i] = 0;
        }
        // An unreachable offset is 127; adding any row entry remains in
        // 127..=254, so min leaves the old row unchanged without a branch.
        for &k in &heavy {
            let row = distances[k];
            let lower = wide::u8x16::new(row[..16].try_into().unwrap());
            let upper = wide::u8x16::new(row[16..32].try_into().unwrap());
            let high = wide::u8x16::new(row[32..48].try_into().unwrap());
            let top = wide::u8x16::new(row[48..].try_into().unwrap());
            for &i in &heavy {
                let d = distances[i][k];
                let offset = wide::u8x16::splat(d);
                let a = wide::u8x16::new(distances[i][..16].try_into().unwrap());
                let b = wide::u8x16::new(distances[i][16..32].try_into().unwrap());
                let c = wide::u8x16::new(distances[i][32..48].try_into().unwrap());
                let d = wide::u8x16::new(distances[i][48..].try_into().unwrap());
                distances[i][..16].copy_from_slice(&(a.min(lower + offset)).to_array());
                distances[i][16..32].copy_from_slice(&(b.min(upper + offset)).to_array());
                distances[i][32..48].copy_from_slice(&(c.min(high + offset)).to_array());
                distances[i][48..].copy_from_slice(&(d.min(top + offset)).to_array());
            }
        }
        for (position, &i) in heavy.iter().enumerate() {
            let mut current = estate[i];
            let mut dists = distances[i];
            for d in &mut dists {
                if *d == 127 {
                    *d = 0;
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
                    current += values[0];
                    estate[j] -= values[0];
                    current += values[1];
                    estate[k] -= values[1];
                } else {
                    for &v in pair {
                        let r = dists[v];
                        if r != 0 {
                            let rij = (r as usize + 1) as f64;
                            let contribution = (intrinsic[i] - intrinsic[v]) / (rij * rij);
                            current += contribution;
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
                    current += contribution;
                    estate[*j] -= contribution;
                }
            }
            estate[i] = current;
        }
        return estate;
    }
    if n <= 128 {
        let mut masks = [0u128; 128];
        for &i in &heavy {
            for &j in &adjacency[i] {
                masks[i] |= 1u128 << j;
            }
        }
        let all = heavy.iter().fold(0u128, |mask, &j| mask | (1u128 << j));
        for (position, &i) in heavy.iter().enumerate() {
            if position + 1 == heavy.len() {
                break;
            }
            let mut dists = [0u8; 128];
            let mut seen = 1u128 << i;
            let targets = all & (u128::MAX << (i + 1));
            let mut frontier = seen;
            let mut distance = 0u8;
            loop {
                let mut next = 0u128;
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
                let mut layer = frontier & targets;
                while layer != 0 {
                    let v = layer.trailing_zeros() as usize;
                    layer &= layer - 1;
                    dists[v] = distance;
                }
                if seen & targets == targets {
                    break;
                }
            }
            for &j in &heavy[position + 1..] {
                let r = dists[j];
                if r != 0 {
                    let d = (r as usize + 1) as f64;
                    let value = (intrinsic[i] - intrinsic[j]) / (d * d);
                    estate[i] += value;
                    estate[j] -= value;
                }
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
    fn fused_hydrogen_count_matches_existing_calculation() {
        fn check(mol: &Molecule) {
            for (idx, atom) in mol.atoms() {
                let mut aromatic_count = 0;
                let mut non_aromatic_sum = 0;
                for (_, bond_idx) in mol.neighbors(idx) {
                    let bond = mol.bond(bond_idx);
                    if bond.order == chematic_core::BondOrder::Aromatic {
                        aromatic_count += 1;
                    } else if bond.order != chematic_core::BondOrder::Dative || bond.atom1 != idx {
                        non_aromatic_sum += bond.order.order_int() as i32;
                    }
                }
                assert_eq!(
                    chematic_core::valence::implicit_hcount_from_sums(
                        atom,
                        aromatic_count,
                        non_aromatic_sum
                    ),
                    implicit_hcount(mol, idx),
                );
            }
        }
        for input in [
            "[H]C",
            "C[H]",
            "*C",
            "[NH4+]",
            "N->[Pt]",
            "c1cc[nH]c1",
            "C1=CC=CC=C1",
            "[B-](F)(F)(F)F",
            "[N+2]C",
        ] {
            check(&parse(input).unwrap());
        }
        let root = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("../../scripts/fixtures");
        for file in [
            "chembl_accuracy_corpus_4999.smi",
            "nci_first_5k_smiles_only.smi",
        ] {
            for line in std::fs::read_to_string(root.join(file)).unwrap().lines() {
                if let Ok(mol) = parse(line) {
                    check(&mol);
                }
            }
        }
    }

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
    fn preserves_large_ring_and_disconnected_values() {
        for input in [
            format!("C1{}C1", "C".repeat(94)),
            format!("{}.{}", "C".repeat(65), "C".repeat(20)),
            format!("C1{}C1", "C".repeat(126)),
        ] {
            let mol = chematic_smiles::parse(&input).unwrap();
            let expected: Vec<_> = reference_estate_indices(&mol)
                .iter()
                .map(|v| v.to_bits())
                .collect();
            let actual: Vec<_> = estate_indices(&mol).iter().map(|v| v.to_bits()).collect();
            assert_eq!(expected, actual, "{input}");
        }
    }

    #[test]
    fn preserves_values_across_bitset_boundary() {
        for n in [
            15, 16, 17, 31, 32, 33, 47, 48, 49, 63, 64, 65, 96, 127, 128, 129,
        ] {
            for input in [
                "C".repeat(n),
                format!("[H]{}", "C".repeat(n - 1)),
                format!("{}[H]", "C".repeat(n - 1)),
            ] {
                let mol = chematic_smiles::parse(&input).unwrap();
                let old: Vec<_> = reference_estate_indices(&mol)
                    .iter()
                    .map(|v| v.to_bits())
                    .collect();
                let new: Vec<_> = estate_indices(&mol).iter().map(|v| v.to_bits()).collect();
                assert_eq!(old, new, "{input}");
            }
        }
    }

    #[test]
    fn preserves_fused_graphs_and_disconnected_components_near_boundaries() {
        for n in [15, 16, 17, 30, 31, 32, 33, 47, 48, 49, 63, 64, 65] {
            for tail in ["", ".O", ".[H]"] {
                let input = format!("N1CC2CCC1C2{}{}", "C".repeat(n - 7), tail);
                let mol = chematic_smiles::parse(&input).unwrap();
                let expected: Vec<_> = reference_estate_indices(&mol)
                    .iter()
                    .map(|v| v.to_bits())
                    .collect();
                let actual: Vec<_> = estate_indices(&mol).iter().map(|v| v.to_bits()).collect();
                assert_eq!(expected, actual, "{input}");
            }
        }
    }

    #[test]
    fn preserves_polycyclic_graph_with_self_bond() {
        let mut builder = chematic_core::MoleculeBuilder::new();
        for element in [
            chematic_core::Element::C,
            chematic_core::Element::N,
            chematic_core::Element::C,
            chematic_core::Element::O,
        ] {
            builder.add_atom(chematic_core::Atom::new(element));
        }
        for (a, b) in [(0, 0), (0, 1), (1, 2), (2, 0), (1, 3)] {
            builder
                .add_bond(AtomIdx(a), AtomIdx(b), chematic_core::BondOrder::Single)
                .unwrap();
        }
        let mol = builder.build();
        let expected: Vec<_> = reference_estate_indices(&mol)
            .iter()
            .map(|v| v.to_bits())
            .collect();
        let actual: Vec<_> = estate_indices(&mol).iter().map(|v| v.to_bits()).collect();
        assert_eq!(expected, actual);
    }

    #[test]
    fn preserves_uniform_disconnected_values() {
        for n in [1, 2, 64, 65, 128, 129] {
            for input in [
                vec!["C"; n].join("."),
                format!("[H].{}", vec!["C"; n].join(".")),
            ] {
                let mol = chematic_smiles::parse(&input).unwrap();
                assert_eq!(
                    reference_estate_indices(&mol)
                        .iter()
                        .map(|v| v.to_bits())
                        .collect::<Vec<_>>(),
                    estate_indices(&mol)
                        .iter()
                        .map(|v| v.to_bits())
                        .collect::<Vec<_>>()
                );
            }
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
