//! RDKit's EState indices and EState/VSA binning (`EState.cpp`) and the
//! `Chi0n`..`Chi4n` connectivity indices (`ConnectivityDescriptors.cpp`).

use chematic_core::{AtomIdx, Molecule, implicit_hcount};

use crate::topo_descriptors::{RDKIT_N_OUTER_ELECS, rdkit_paths_of_length};

const ESTATE_BINS: [f64; 10] = [
    -0.390, 0.290, 0.717, 1.165, 1.540, 1.807, 2.05, 4.69, 9.17, 15.0,
];
const VSA_ESTATE_BINS: [f64; 9] = [4.78, 5.00, 5.410, 5.740, 6.00, 6.07, 6.45, 7.00, 11.0];

/// RDKit's atomic number: 0 for a dummy atom.
pub(super) fn rdkit_atomic_number(mol: &Molecule, idx: AtomIdx) -> u32 {
    let atom = mol.atom(idx);
    if atom.wildcard {
        0
    } else {
        u32::from(atom.element.atomic_number())
    }
}

/// `PeriodicTable::getNouterElecs` (0 for a dummy atom).
pub(super) fn n_outer_elecs(anum: u32) -> i32 {
    match anum {
        1..=118 => i32::from(RDKIT_N_OUTER_ELECS[anum as usize - 1]),
        _ => 0,
    }
}

/// `Atom::getTotalNumHs()`.
pub(super) fn total_hs(mol: &Molecule, idx: AtomIdx) -> i32 {
    let atom = mol.atom(idx);
    if atom.wildcard {
        i32::from(atom.hydrogen_count.unwrap_or(0))
    } else {
        i32::from(implicit_hcount(mol, idx))
    }
}

fn principal_quantum_number(anum: u32) -> f64 {
    match anum {
        0..=2 => 1.0,
        3..=10 => 2.0,
        11..=18 => 3.0,
        19..=36 => 4.0,
        37..=54 => 5.0,
        55..=86 => 6.0,
        _ => 7.0,
    }
}

/// Unweighted all-pairs topological distances (`u32::MAX`: disconnected).
fn distances(mol: &Molecule) -> Vec<Vec<u32>> {
    let n = mol.atom_count();
    let mut out = vec![vec![u32::MAX; n]; n];
    let mut queue = std::collections::VecDeque::new();
    for (s, row) in out.iter_mut().enumerate() {
        row[s] = 0;
        queue.push_back(s);
        while let Some(a) = queue.pop_front() {
            for (nb, _) in mol.neighbors(AtomIdx(a as u32)) {
                let b = nb.0 as usize;
                if row[b] == u32::MAX {
                    row[b] = row[a] + 1;
                    queue.push_back(b);
                }
            }
        }
    }
    out
}

/// `calcEStateIndices`.
pub(super) fn estate_indices(mol: &Molecule) -> Vec<f64> {
    let n = mol.atom_count();
    let mut is = vec![0.0f64; n];
    for (idx, _) in mol.atoms() {
        let d = mol.degree(idx);
        if d > 0 {
            let anum = rdkit_atomic_number(mol, idx);
            let dv = f64::from(n_outer_elecs(anum) - total_hs(mol, idx));
            let pqn = principal_quantum_number(anum);
            is[idx.0 as usize] = (4.0 / (pqn * pqn) * dv + 1.0) / d as f64;
        }
    }
    let dist = distances(mol);
    let mut accum = vec![0.0f64; n];
    for i in 0..n {
        for j in (i + 1)..n {
            if dist[i][j] == u32::MAX {
                continue;
            }
            let p = f64::from(dist[i][j]) + 1.0;
            let tmp = (is[i] - is[j]) / (p * p);
            accum[i] += tmp;
            accum[j] -= tmp;
        }
    }
    for i in 0..n {
        accum[i] += is[i];
    }
    accum
}

/// `[MaxAbsEStateIndex, MaxEStateIndex, MinAbsEStateIndex, MinEStateIndex]`.
pub(super) fn estate_extremes(estates: &[f64]) -> [f64; 4] {
    let Some(&first) = estates.first() else {
        return [0.0; 4];
    };
    let (mut max, mut min, mut max_abs, mut min_abs) = (first, first, first.abs(), first.abs());
    for &v in estates {
        max = max.max(v);
        min = min.min(v);
        max_abs = max_abs.max(v.abs());
        min_abs = min_abs.min(v.abs());
    }
    [max_abs, max, min_abs, min]
}

fn upper_bound(bins: &[f64], v: f64) -> usize {
    bins.partition_point(|&b| b <= v)
}

/// `(EState_VSA1..11, VSA_EState1..10)` from EState indices and Labute
/// contributions.
pub(super) fn estate_vsa(estates: &[f64], labute: &[f64]) -> (Vec<f64>, Vec<f64>) {
    let mut estate_vsa = vec![0.0; ESTATE_BINS.len() + 1];
    let mut vsa_estate = vec![0.0; VSA_ESTATE_BINS.len() + 1];
    for (&e, &v) in estates.iter().zip(labute) {
        estate_vsa[upper_bound(&ESTATE_BINS, e)] += v;
        vsa_estate[upper_bound(&VSA_ESTATE_BINS, v)] += e;
    }
    (estate_vsa, vsa_estate)
}

/// `calcChi0n`..`calcChi4n`.
pub(super) fn chi_n(mol: &Molecule) -> [f64; 5] {
    let nv: Vec<f64> = mol
        .atoms()
        .map(|(idx, _)| {
            // RDKit's connectivity delta uses unsigned subtraction. Keep its
            // wraparound for e.g. [BH4-] and [*H], rather than taking the
            // square root of a negative signed value.
            let outer = n_outer_elecs(rdkit_atomic_number(mol, idx)) as u32;
            let v = f64::from(outer.wrapping_sub(total_hs(mol, idx) as u32));
            if v != 0.0 { 1.0 / v.sqrt() } else { v }
        })
        .collect();
    let chi0 = nv.iter().fold(0.0, |acc, x| acc + x);
    let mut chi1 = 0.0;
    for b in mol.rdkit_bond_order() {
        let bond = mol.bond(b);
        chi1 += nv[bond.atom1.0 as usize] * nv[bond.atom2.0 as usize];
    }
    let chi = |n: usize| {
        let mut res = 0.0;
        for p in rdkit_paths_of_length(mol, n + 1, false) {
            let mut accum = 1.0;
            for &a in &p[..n] {
                accum *= nv[a as usize];
            }
            if p[n] != p[0] {
                accum *= nv[p[n] as usize];
            }
            res += accum;
        }
        res
    };
    [chi0, chi1, chi(2), chi(3), chi(4)]
}
