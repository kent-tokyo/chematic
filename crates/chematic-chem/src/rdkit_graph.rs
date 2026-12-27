//! RDKit-exact graph descriptors from `rdkit.Chem.GraphDescriptors`:
//! [`balaban_j`], [`bertz_ct`] and [`ipc`].
//!
//! RDKit implements these in Python on top of numpy and a few C++ helpers
//! (`Chem.GetDistanceMatrix`, `rdInfoTheory.InfoEntropy`). Each function here
//! reproduces the reference floating-point operation order so the results are
//! bit-identical to RDKit 2026.03 (CPython 3.13, numpy 2.x):
//!
//! * `GetDistanceMatrix` is RDKit's Floyd–Warshall
//!   (`Matrices.cpp`), whose path-length sums depend on the composition order.
//! * Python's builtin `sum` over numpy values is a naive left-to-right sum;
//!   `numpy.trace` uses numpy's pairwise summation.
//! * `InfoEntropy` is the C++ template in `InfoGainFuncs.h`.

use chematic_core::{BondOrder, Molecule};
use std::cell::RefCell;
use std::rc::Rc;

use rustc_hash::FxHashMap;

/// A graph descriptor cannot be computed within its documented resource
/// bound.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct GraphDescriptorError {
    pub descriptor: &'static str,
    pub atom_count: usize,
    pub max_atoms: usize,
}

impl std::fmt::Display for GraphDescriptorError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(
            f,
            "{} is unavailable for {} atoms (maximum {})",
            self.descriptor, self.atom_count, self.max_atoms
        )
    }
}

impl std::error::Error for GraphDescriptorError {}

/// RDKit's `LOCAL_INF` distance for unconnected atom pairs.
const LOCAL_INF: f64 = 1e8;

/// Whether a bond is aromatic in RDKit's perception (descriptor view).
fn is_aromatic(order: BondOrder) -> bool {
    order == BondOrder::Aromatic
}

/// RDKit `Bond::getBondTypeAsDouble` for a non-aromatic bond.
fn bond_type_as_double(order: BondOrder) -> f64 {
    match order {
        BondOrder::Double => 2.0,
        BondOrder::Triple => 3.0,
        BondOrder::Quadruple => 4.0,
        BondOrder::Zero => 0.0,
        BondOrder::Aromatic => 1.5,
        _ => 1.0,
    }
}

/// `Chem.GetDistanceMatrix(mol, useBO, useAtomWts=0)`, row-major `n × n`.
///
/// Port of `MolOps::getDistanceMat` + `FloydWarshall` (`Matrices.cpp`),
/// including its `v1 <= v2` tie rule, so every summed path length is composed
/// exactly as RDKit composes it. RDKit writes each round to a second matrix;
/// round `k` leaves row and column `k` as they are (the diagonal is 0), so
/// updating one matrix in place reads the same values.
fn rdkit_distance_matrix(view: &Molecule, use_bo: bool) -> Vec<f64> {
    let n = view.atom_count();
    let mut last = vec![LOCAL_INF; n * n];
    for i in 0..n {
        last[i * n + i] = 0.0;
    }
    for (_, bond) in view.bonds() {
        let i = bond.atom1.0 as usize;
        let j = bond.atom2.0 as usize;
        let contrib = if use_bo {
            if !is_aromatic(bond.order) {
                1.0 / bond_type_as_double(bond.order)
            } else {
                2.0 / 3.0
            }
        } else {
            1.0
        };
        last[i * n + j] = contrib;
        last[j * n + i] = contrib;
    }
    // Without infinite weights no entry exceeds LOCAL_INF, so a row that does
    // not reach `k` yet cannot get shorter through it. Neither can any row
    // when `k` has one neighbour.
    let finite = last.iter().all(|d| d.is_finite());
    let mut through = vec![0.0; n];
    for k in 0..n {
        if finite && view.degree(chematic_core::AtomIdx(k as u32)) < 2 {
            continue;
        }
        through.copy_from_slice(&last[k * n..(k + 1) * n]);
        for row in last.chunks_exact_mut(n) {
            let dik = row[k];
            if finite && dik >= LOCAL_INF {
                continue;
            }
            for (v1, &dkj) in row.iter_mut().zip(&through) {
                let v2 = dik + dkj;
                *v1 = if *v1 <= v2 { *v1 } else { v2 };
            }
        }
    }
    last
}

/// `rdInfoTheory.InfoEntropy` on a float64 array (`InfoGainFuncs.h`).
fn info_entropy(values: &[f64]) -> f64 {
    let mut n_instances = 0.0f64;
    for &v in values {
        n_instances += v;
    }
    let mut accum = 0.0f64;
    if n_instances != 0.0 {
        for &v in values {
            let d = v / n_instances;
            if d != 0.0 {
                accum += -d * d.ln();
            }
        }
    }
    accum / std::f64::consts::LN_2
}

/// RDKit `GraphDescriptors.BalabanJ` (Balaban, *Chem. Phys. Lett.* **89**,
/// 399–404, 1982), bit-identical to RDKit.
///
/// J = q / (μ + 1) · Σ_{bonded i ≤ j} 1/√(sᵢ·sⱼ), with sᵢ the column sums of
/// the bond-order-weighted distance matrix (edge weight 1/order, aromatic
/// 2/3; unconnected pairs count RDKit's `1e8`), q the bond count and
/// μ = q − n + 1.
///
/// Returns 0.0 for molecules larger than 1000 atoms (the O(n³) all-pairs
/// path computation is impractical at that scale).
pub fn try_balaban_j(mol: &Molecule) -> Result<f64, GraphDescriptorError> {
    // RDKit's molecule: explicit `[H]` atoms folded into their heavy atom.
    chematic_smiles::with_rdkit_model_molecule(mol, try_balaban_j_impl)
}

fn try_balaban_j_impl(mol: &Molecule) -> Result<f64, GraphDescriptorError> {
    let n = mol.atom_count();
    if n > 1000 {
        return Err(GraphDescriptorError {
            descriptor: "BalabanJ",
            atom_count: n,
            max_atoms: 1000,
        });
    }
    let view = crate::descriptors::descriptor_aromaticity(mol);
    let view: &Molecule = &view;
    let d = rdkit_distance_matrix(view, true);
    // `sum(mat)`: rows added elementwise, left to right.
    let mut s = vec![0.0f64; n];
    for i in 0..n {
        for (j, sj) in s.iter_mut().enumerate() {
            *sj += d[i * n + j];
        }
    }
    let q = view.bond_count() as i64;
    let mu = q - n as i64 + 1;
    let mut adjacent = vec![false; n * n];
    for (_, bond) in view.bonds() {
        let (i, j) = (bond.atom1.0 as usize, bond.atom2.0 as usize);
        adjacent[i * n + j] = true;
        adjacent[j * n + i] = true;
    }
    let mut sum = 0.0f64;
    for i in 0..n {
        let si = s[i];
        for j in i..n {
            if adjacent[i * n + j] {
                sum += 1.0 / (si * s[j]).sqrt();
            }
        }
    }
    Ok(if mu + 1 != 0 {
        q as f64 / (mu + 1) as f64 * sum
    } else {
        0.0
    })
}

/// Legacy Balaban J API.
///
/// This preserves the historical `0.0` sentinel above 1000 atoms. New code
/// should use [`try_balaban_j`] so an unavailable result cannot be confused
/// with a valid descriptor value.
pub fn balaban_j(mol: &Molecule) -> f64 {
    try_balaban_j(mol).unwrap_or(0.0)
}

/// Connection-dictionary key of [`bertz_ct`]: a bond (pair of symmetry
/// classes) or a two-bond path (outer classes plus hinge class).
#[derive(Clone, Copy, PartialEq, Eq, Hash)]
enum ConnectionKey {
    Pair(usize, usize),
    Triple(usize, usize, usize),
}

/// RDKit `GraphDescriptors.BertzCT` (Bertz, *J. Am. Chem. Soc.* **103**,
/// 3599–3601, 1981) with the default `cutoff=100`, bit-identical to RDKit.
///
/// Atoms are grouped into symmetry classes by their sorted bond-order
/// weighted distances (formatted `%.4f`, first `cutoff` entries); bond and
/// two-bond-path "connections" between classes are counted with aromatic
/// bonds as order 1.5; the result is the sum of the class-weighted
/// information contents of connections and of atom types.
///
/// Returns 0.0 for fewer than two atoms (RDKit returns the integer 0), and
/// for molecules larger than 1000 atoms.
pub fn bertz_ct(mol: &Molecule) -> f64 {
    const CUTOFF: usize = 100;
    let n = mol.atom_count();
    if !(2..=1000).contains(&n) {
        return 0.0;
    }
    let view = crate::descriptors::descriptor_aromaticity(mol);
    let view: &Molecule = &view;

    // _CreateBondDictEtc
    let mut bond_order: FxHashMap<(usize, usize), f64> = FxHashMap::default();
    let mut neighbors: Vec<Vec<usize>> = vec![Vec::new(); n];
    for (_, bond) in view.bonds() {
        let (mut a1, mut a2) = (bond.atom1.0 as usize, bond.atom2.0 as usize);
        if a1 > a2 {
            std::mem::swap(&mut a1, &mut a2);
        }
        let order = if is_aromatic(bond.order) {
            1.5
        } else {
            // RDKit 2026.09 `calcBertzCT` (the 2026.03 Python code used the
            // `BondType` enum value: a dative bond weighed 17).
            bond_type_as_double(bond.order)
        };
        bond_order.insert((a1, a2), order);
        if !neighbors[a1].contains(&a2) {
            neighbors[a1].push(a2);
        }
        if !neighbors[a2].contains(&a1) {
            neighbors[a2].push(a1);
        }
    }
    for nl in &mut neighbors {
        nl.sort_unstable();
    }
    let lookup = |a: usize, b: usize| bond_order[&(a.min(b), a.max(b))];

    // _AssignSymmetryClasses on the "Balaban" (bond-order) distance matrix.
    let d = rdkit_distance_matrix(view, true);
    let mut formatted_values: FxHashMap<u64, usize> = FxHashMap::default();
    let mut formatted_ids: FxHashMap<Rc<str>, usize> = FxHashMap::default();
    let mut keys_seen: FxHashMap<Vec<usize>, usize> = FxHashMap::default();
    let mut sym = vec![0usize; n];
    for i in 0..n {
        let mut row: Vec<f64> = d[i * n..(i + 1) * n].to_vec();
        row.sort_by(|a, b| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal));
        let key: Vec<usize> = row
            .iter()
            .take(CUTOFF)
            .map(|x| {
                *formatted_values.entry(x.to_bits()).or_insert_with(|| {
                    let formatted = python_percent_4f(*x);
                    let next = formatted_ids.len();
                    *formatted_ids.entry(formatted).or_insert(next)
                })
            })
            .collect();
        let next = keys_seen.len();
        sym[i] = *keys_seen.entry(key).or_insert(next) + 1;
    }

    // Insertion-ordered dictionaries, as Python's dict.
    let mut atom_types: Vec<(u8, f64)> = Vec::new();
    let mut conn_index: FxHashMap<ConnectionKey, usize> = FxHashMap::default();
    let mut connections: Vec<f64> = Vec::new();
    let mut add_conn = |key: ConnectionKey, v: f64| match conn_index.get(&key) {
        Some(&k) => connections[k] += v,
        None => {
            conn_index.insert(key, connections.len());
            connections.push(v);
        }
    };
    for (atom_idx, (_, atom)) in view.atoms().enumerate() {
        let z = if atom.wildcard {
            0
        } else {
            atom.element.atomic_number()
        };
        match atom_types.iter_mut().find(|(k, _)| *k == z) {
            Some((_, c)) => *c += 1.0,
            None => atom_types.push((z, 1.0)),
        }
        let hinge = sym[atom_idx];
        let nbrs = &neighbors[atom_idx];
        for (i, &ni) in nbrs.iter().enumerate() {
            let ni_class = sym[ni];
            let bi = lookup(atom_idx, ni);
            if bi > 1.0 && ni > atom_idx {
                let num = bi * (bi - 1.0) / 2.0;
                add_conn(
                    ConnectionKey::Pair(hinge.min(ni_class), hinge.max(ni_class)),
                    num,
                );
            }
            for &nj in &nbrs[i + 1..] {
                let nj_class = sym[nj];
                let bj = lookup(atom_idx, nj);
                add_conn(
                    ConnectionKey::Triple(ni_class.min(nj_class), hinge, ni_class.max(nj_class)),
                    bi * bj,
                );
            }
        }
    }
    if connections.is_empty() {
        connections.push(1.0);
    }

    // _CalculateEntropies. The connection counts are multiples of 1/4, so
    // CPython's compensated float `sum` equals the plain sum here.
    let mut tot = 0.0f64;
    for &c in &connections {
        tot += c;
    }
    let connection_ie = tot * (info_entropy(&connections) + tot.ln() / std::f64::consts::LN_2);
    let type_counts: Vec<f64> = atom_types.iter().map(|&(_, c)| c).collect();
    let atom_type_ie = n as f64 * info_entropy(&type_counts);
    atom_type_ie + connection_ie
}

/// Python's `'%.4f' % x`.
fn python_percent_4f(x: f64) -> Rc<str> {
    /// Path lengths are sums of a few bond weights, so molecules share them.
    const KEPT: usize = 4096;
    thread_local! {
        static FORMATTED: RefCell<FxHashMap<u64, Rc<str>>> = RefCell::default();
    }
    FORMATTED.with_borrow_mut(|formatted| {
        if formatted.len() >= KEPT {
            formatted.clear();
        }
        let entry = formatted.entry(x.to_bits());
        Rc::clone(entry.or_insert_with(|| format_percent_4f(x).into()))
    })
}

fn format_percent_4f(x: f64) -> String {
    if x.is_infinite() {
        return if x > 0.0 { "inf".into() } else { "-inf".into() };
    }
    if x.is_nan() {
        return "nan".into();
    }
    format!("{x:.4}")
}

/// RDKit `GraphDescriptors.Ipc` (Bonchev & Trinajstić, *J. Chem. Phys.*
/// **67**, 4517–4533, 1977) as RDKit 2026.09 `calcIpc` computes it.
///
/// The characteristic polynomial of the adjacency matrix is expanded from
/// its eigenvalues in order of increasing magnitude; Ipc = Σ|cᵢ| · H(|c|).
/// RDKit 2026.03's Le Verrier–Faddeev–Frame recursion lost all precision
/// beyond about 80 atoms. RDKit uses Eigen's solver and chematic a
/// Householder/QL solver, so results agree to rounding, not bit for bit.
///
/// Returns an error for molecules larger than 1000 atoms.
pub fn try_ipc(mol: &Molecule) -> Result<f64, GraphDescriptorError> {
    let n = mol.atom_count();
    if n > 1000 {
        return Err(GraphDescriptorError {
            descriptor: "Ipc",
            atom_count: n,
            max_atoms: 1000,
        });
    }
    // RDKit's molecule: explicit `[H]` atoms folded into their heavy atom.
    Ok(chematic_smiles::with_rdkit_model_molecule(mol, |m| {
        crate::rdkit_descriptor_list::ipc_and_avg(m).0
    }))
}

/// Exact integer coefficients of the characteristic polynomial
/// `det(λI − A)` of RDKit's hydrogen-suppressed adjacency matrix, leading
/// coefficient first (`[1, 0, −m, …]`), by the Faddeev–LeVerrier recursion
/// in checked 128-bit integers. `None` above 1000 atoms or when a
/// coefficient or intermediate value would overflow `i128`.
pub fn ipc_exact_coefficients(mol: &Molecule) -> Option<Vec<i128>> {
    if mol.atom_count() > 1000 {
        return None;
    }
    chematic_smiles::with_rdkit_model_molecule(mol, exact_char_poly)
}

fn exact_char_poly(mol: &Molecule) -> Option<Vec<i128>> {
    let n = mol.atom_count();
    let mut nbrs: Vec<Vec<usize>> = vec![Vec::new(); n];
    for (_, bond) in mol.bonds() {
        let (i, j) = (bond.atom1.0 as usize, bond.atom2.0 as usize);
        if i != j && !nbrs[i].contains(&j) {
            nbrs[i].push(j);
            nbrs[j].push(i);
        }
    }
    // coeffs[k] multiplies λ^(n-k).
    let mut coeffs: Vec<i128> = Vec::with_capacity(n + 1);
    coeffs.push(1);
    let mut m = vec![0i128; n * n];
    let mut am = vec![0i128; n * n];
    for k in 1..=n {
        // M_k = A·M_{k-1} + c_{k-1}·I ; c_k = −tr(A·M_k)/k
        let c_prev = coeffs[k - 1];
        for i in 0..n {
            for j in 0..n {
                let mut v = 0i128;
                for &nb in &nbrs[i] {
                    v = v.checked_add(m[nb * n + j])?;
                }
                am[i * n + j] = v;
            }
        }
        for i in 0..n {
            am[i * n + i] = am[i * n + i].checked_add(c_prev)?;
        }
        std::mem::swap(&mut m, &mut am);
        let mut trace = 0i128;
        for i in 0..n {
            for &nb in &nbrs[i] {
                trace = trace.checked_add(m[nb * n + i])?;
            }
        }
        coeffs.push(-(trace / k as i128));
    }
    Some(coeffs)
}

/// Ipc and AvgIpc from the exact integer characteristic polynomial
/// ([`ipc_exact_coefficients`]): `(Σ|cᵢ| · H, H)` with `H` the base-2
/// entropy of the `|cᵢ|`. Free of the eigenvalue rounding in [`try_ipc`];
/// equal to RDKit's value up to that rounding. `None` where
/// [`ipc_exact_coefficients`] is.
pub fn ipc_exact(mol: &Molecule) -> Option<(f64, f64)> {
    let coeffs = ipc_exact_coefficients(mol)?;
    let total: i128 = coeffs
        .iter()
        .try_fold(0i128, |acc, c| acc.checked_add(c.abs()))?;
    let total_f = total as f64;
    let mut entropy = 0.0f64;
    if total != 0 {
        for c in &coeffs {
            if *c != 0 {
                let d = c.unsigned_abs() as f64 / total_f;
                entropy += -d * d.ln();
            }
        }
    }
    entropy /= std::f64::consts::LN_2;
    Some((total_f * entropy, entropy))
}

/// Legacy Ipc API.
///
/// This preserves the historical `0.0` sentinel above 1000 atoms. New code
/// should use [`try_ipc`] so an unavailable result cannot be confused with a
/// valid descriptor value.
pub fn ipc(mol: &Molecule) -> f64 {
    try_ipc(mol).unwrap_or(0.0)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn mol(smi: &str) -> Molecule {
        chematic_smiles::parse(smi).unwrap()
    }

    // Reference values: RDKit 2026.03.1 `GraphDescriptors`.
    #[test]
    fn balaban_j_matches_rdkit() {
        assert_eq!(balaban_j(&mol("c1ccccc1")), 3.000000000000001);
        assert_eq!(balaban_j(&mol("C1CCCCC1")), 2.0);
        assert_eq!(balaban_j(&mol("CCC")), 1.6329931618554523);
        assert_eq!(balaban_j(&mol("C")), 0.0);
        assert_eq!(balaban_j(&mol("CC(=O)Oc1ccccc1C(=O)O")), 3.0435273546341013);
    }

    #[test]
    fn ipc_exact_coefficients_are_integer_char_poly() {
        // Benzene: λ⁶ − 6λ⁴ + 9λ² − 4.
        assert_eq!(
            ipc_exact_coefficients(&mol("c1ccccc1")).unwrap(),
            vec![1, 0, -6, 0, 9, 0, -4]
        );
        let (exact, _) = ipc_exact(&mol("c1ccccc1")).unwrap();
        assert!((exact - 34.39946188043973).abs() < 1e-9);
        assert_eq!(ipc_exact(&mol("C")).unwrap().0, 0.0);
    }

    #[test]
    fn ipc_matches_rdkit() {
        // RDKit 2026.09.3 (eigenvalue expansion): equal to rounding.
        let close = |a: f64, b: f64| (a - b).abs() <= 1e-12 * b.abs().max(1.0);
        assert!(close(ipc(&mol("c1ccccc1")), 34.39946188043973));
        assert!(close(ipc(&mol("CC")), 1.9999999999999996));
        assert_eq!(ipc(&mol("C")), 0.0);
        assert!(close(ipc(&mol("CC(=O)Oc1ccccc1C(=O)O")), 729.6807528797531));
    }

    #[test]
    fn checked_graph_descriptors_reject_oversized_molecules() {
        let large = mol(&"C".repeat(1001));
        let balaban = try_balaban_j(&large).unwrap_err();
        let ipc_error = try_ipc(&large).unwrap_err();
        assert_eq!(balaban.descriptor, "BalabanJ");
        assert_eq!(ipc_error.descriptor, "Ipc");
        assert_eq!(balaban.atom_count, 1001);
        assert_eq!(balaban_j(&large), 0.0);
        assert_eq!(ipc(&large), 0.0);
    }

    #[test]
    fn bertz_ct_charged_amidine_matches_rdkit() {
        assert_eq!(bertz_ct(&mol("C[NH+]=C(N)c1ccccc1")), 226.27272407307768);
    }

    /// `FloydWarshall` as RDKit writes it, with a second matrix.
    fn double_buffered(mut last: Vec<f64>, n: usize) -> Vec<f64> {
        for k in 0..n {
            let mut curr = vec![0.0; n * n];
            for i in 0..n {
                for j in 0..n {
                    let v1 = last[i * n + j];
                    let v2 = last[i * n + k] + last[k * n + j];
                    curr[i * n + j] = if v1 <= v2 { v1 } else { v2 };
                }
            }
            last = curr;
        }
        last
    }

    #[test]
    fn distance_matrix_equals_the_double_buffered_rounds() {
        let mut molecules: Vec<Molecule> = [
            "C",
            "CC(C)(C)C",
            "C#CC=C1CC2CCC1C2",
            "c1ccc2c(c1)[nH]c1ccccc12",
            "CC(=O)O.[Na+].c1ccccc1",
            "C1CC2(C1)CCOC2=O",
        ]
        .into_iter()
        .map(mol)
        .collect();
        // Zero-order bonds have infinite weights.
        let mut zero_order = mol("CCCC.CO");
        zero_order.set_bond_order(chematic_core::BondIdx(1), BondOrder::Zero);
        molecules.push(zero_order);
        for m in &molecules {
            let n = m.atom_count();
            let mut start = vec![LOCAL_INF; n * n];
            for i in 0..n {
                start[i * n + i] = 0.0;
            }
            for (_, bond) in m.bonds() {
                let (i, j) = (bond.atom1.0 as usize, bond.atom2.0 as usize);
                let weight = if is_aromatic(bond.order) {
                    2.0 / 3.0
                } else {
                    1.0 / bond_type_as_double(bond.order)
                };
                start[i * n + j] = weight;
                start[j * n + i] = weight;
            }
            assert_eq!(rdkit_distance_matrix(m, true), double_buffered(start, n));
        }
    }
}
