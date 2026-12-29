//! RDKit-compatible torsion fingerprint deviation (TFD).
//!
//! Port of RDKit 2026.09.3 `rdkit/Chem/TorsionFingerprints.py`
//! (Schulz-Gasch et al., J. Chem. Inf. Model. 52, 1499, 2012):
//! `CalculateTorsionLists`, `CalculateTorsionWeights`,
//! `CalculateTorsionAngles`, `CalculateTFD`, and the conformer wrappers
//! `GetTFDBetweenConformers` / `GetTFDMatrix`.
//!
//! Symmetric torsion neighbours are found with RDKit's Morgan identifiers
//! (`includeRedundantEnvironments=True`) on the molecule's own graph, rings
//! are the symmetrized SSSR, and the central bond is picked from the standard
//! deviation of each atom's topological distances computed the way NumPy
//! does. Both conformers must use the molecule's atom order (RDKit's
//! `GetTFDBetweenMolecules` re-orders the second molecule first; do that
//! before calling).

use std::collections::HashMap;

use chematic_core::{AtomIdx, BondOrder, Molecule};

/// RDKit's `maxDev` argument.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum RdkitTfdMaxDev {
    /// Every non-ring torsion normalised by 180° (RDKit `'equal'`, default).
    #[default]
    Equal,
    /// Each torsion normalised by its symmetry-specific maximum (`'spec'`).
    Spec,
}

/// Options for [`rdkit_tfd`] (RDKit defaults via `Default`).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct RdkitTfdOptions {
    /// Weight torsions by distance from the central bond (`useWeights`).
    pub use_weights: bool,
    /// Normalisation (`maxDev`).
    pub max_dev: RdkitTfdMaxDev,
    /// Morgan radius for atom symmetry (`symmRadius`, default 2).
    pub symm_radius: u32,
    /// Skip single bonds next to triple bonds / cumulenes (default true).
    pub ignore_colinear_bonds: bool,
}

impl Default for RdkitTfdOptions {
    fn default() -> Self {
        Self {
            use_weights: true,
            max_dev: RdkitTfdMaxDev::Equal,
            symm_radius: 2,
            ignore_colinear_bonds: true,
        }
    }
}

/// One torsion: its atom quartets (several when neighbours are symmetric)
/// and the maximal deviation used to normalise it.
#[derive(Debug, Clone, PartialEq)]
pub struct RdkitTorsion {
    pub quartets: Vec<[usize; 4]>,
    pub max_dev: f64,
}

/// RDKit `CalculateTorsionLists`: non-ring and ring torsions.
#[derive(Debug, Clone, PartialEq)]
pub struct RdkitTorsionLists {
    pub non_ring: Vec<RdkitTorsion>,
    pub ring: Vec<RdkitTorsion>,
}

/// Why a TFD could not be computed.
#[derive(Debug, Clone, PartialEq, Eq)]
#[non_exhaustive]
pub enum RdkitTfdError {
    /// A coordinate set does not have one row per atom.
    LengthMismatch { atoms: usize, rows: usize },
    /// A coordinate is NaN or infinite.
    NonFiniteCoordinate { atom_index: usize },
    /// RDKit's Morgan port cannot read this molecule.
    Morgan(String),
    /// No atom has two heavy neighbours bonded to another such atom (RDKit
    /// raises `IndexError` / `ZeroDivisionError` when weighting these).
    NoCentralBond,
}

impl std::fmt::Display for RdkitTfdError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::LengthMismatch { atoms, rows } => {
                write!(f, "expected {atoms} coordinate rows, got {rows}")
            }
            Self::NonFiniteCoordinate { atom_index } => {
                write!(f, "coordinate of atom {atom_index} is not finite")
            }
            Self::Morgan(e) => write!(f, "atom symmetry classes unavailable: {e}"),
            Self::NoCentralBond => write!(
                f,
                "no central bond between atoms with two or more heavy neighbours; torsion weights are undefined"
            ),
        }
    }
}

impl std::error::Error for RdkitTfdError {}

struct Graph {
    n: usize,
    heavy: Vec<bool>,
    /// Neighbour atom indices in bond order.
    nbrs: Vec<Vec<usize>>,
    /// (atom1, atom2) per bond.
    bonds: Vec<(usize, usize)>,
    ring_bond: Vec<bool>,
    /// Bonds RDKit's ring finder may use (not zero-order or dative).
    ring_eligible: Vec<bool>,
    bond_of: HashMap<(usize, usize), usize>,
}

impl Graph {
    fn new(mol: &Molecule) -> Self {
        let n = mol.atom_count();
        let heavy = (0..n)
            .map(|i| {
                let a = mol.atom(AtomIdx(i as u32));
                a.wildcard || a.element.atomic_number() != 1
            })
            .collect();
        let ring_flags = chematic_perception::ring_bond_flags_shared(mol);
        let mut nbrs = vec![Vec::new(); n];
        let mut bonds = Vec::with_capacity(mol.bond_count());
        let mut ring_bond = Vec::with_capacity(mol.bond_count());
        let mut ring_eligible = Vec::with_capacity(mol.bond_count());
        let mut bond_of = HashMap::new();
        // RDKit bond indices (and so neighbour order) follow its SMILES
        // parser, which creates ring-closure bonds last.
        for bidx in mol.rdkit_bond_order() {
            let b = mol.bond(bidx);
            let (a1, a2) = (b.atom1.0 as usize, b.atom2.0 as usize);
            nbrs[a1].push(a2);
            nbrs[a2].push(a1);
            bond_of.insert((a1.min(a2), a1.max(a2)), bonds.len());
            bonds.push((a1, a2));
            ring_bond.push(ring_flags[bidx.0 as usize]);
            ring_eligible.push(!matches!(b.order, BondOrder::Zero | BondOrder::Dative));
        }
        Self {
            n,
            heavy,
            nbrs,
            bonds,
            ring_bond,
            ring_eligible,
            bond_of,
        }
    }

    fn heavy_nbrs(&self, a: usize, exclude: Option<usize>) -> Vec<usize> {
        self.nbrs[a]
            .iter()
            .copied()
            .filter(|&x| self.heavy[x] && Some(x) != exclude)
            .collect()
    }

    fn bond(&self, a: usize, b: usize) -> Option<usize> {
        self.bond_of.get(&(a.min(b), a.max(b))).copied()
    }

    fn distances(&self) -> Vec<f64> {
        let n = self.n;
        let mut d = vec![1e8; n * n];
        let mut q = std::collections::VecDeque::new();
        for s in 0..n {
            d[s * n + s] = 0.0;
            q.push_back(s);
            while let Some(c) = q.pop_front() {
                let dc = d[s * n + c];
                for &x in &self.nbrs[c] {
                    if d[s * n + x] == 1e8 {
                        d[s * n + x] = dc + 1.0;
                        q.push_back(x);
                    }
                }
            }
        }
        d
    }
}

/// Bonds (or atom pairs) carrying a non-ring torsion: `_getBondsForTorsions`.
type TorsionBond = (usize, usize, Vec<usize>, Vec<usize>);

fn colinear_flags(mol: &Molecule) -> Vec<bool> {
    // '*#*' and '[$([C](=*)=*)]' on RDKit's aromaticity model.
    chematic_perception::with_rdkit_parity_view(mol, |view| {
        let m = view.unwrap_or(mol);
        let n = m.atom_count();
        let mut flags = vec![false; n];
        let mut doubles = vec![0usize; n];
        for (_, b) in m.bonds() {
            let (a1, a2) = (b.atom1.0 as usize, b.atom2.0 as usize);
            match b.order {
                BondOrder::Triple => {
                    flags[a1] = true;
                    flags[a2] = true;
                }
                BondOrder::Double => {
                    doubles[a1] += 1;
                    doubles[a2] += 1;
                }
                _ => {}
            }
        }
        for (i, f) in flags.iter_mut().enumerate() {
            let a = m.atom(AtomIdx(i as u32));
            if doubles[i] >= 2 && !a.wildcard && a.element.atomic_number() == 6 && !a.aromatic {
                *f = true;
            }
        }
        flags
    })
}

fn torsion_bonds(g: &Graph, flags: &[bool], ignore_colinear: bool) -> Vec<TorsionBond> {
    let mut out = Vec::new();
    let mut done = vec![false; g.bonds.len()];
    for (bi, &(b1, b2)) in g.bonds.iter().enumerate() {
        if g.ring_bond[bi] {
            continue;
        }
        let (mut a1, mut a2) = (b1, b2);
        let mut nb1 = g.heavy_nbrs(a1, Some(a2));
        let mut nb2 = g.heavy_nbrs(a2, Some(a1));
        if done[bi] || nb1.is_empty() || nb2.is_empty() {
            continue;
        }
        done[bi] = true;
        if flags[a1] || flags[a2] {
            if ignore_colinear {
                continue;
            }
            let mut cur = bi;
            while nb1.len() == 1 && flags[a1] {
                let old = a1;
                a1 = nb1[0];
                cur = g.bond(old, a1).expect("neighbour bond");
                nb1 = g.heavy_nbrs(a1, Some(old));
                done[cur] = true;
            }
            while nb2.len() == 1 && flags[a2] {
                done[cur] = true;
                let old = a2;
                a2 = nb2[0];
                cur = g.bond(old, a2).expect("neighbour bond");
                nb2 = g.heavy_nbrs(a2, Some(old));
                done[cur] = true;
            }
            if !nb1.is_empty() && !nb2.is_empty() {
                out.push((a1, a2, nb1, nb2));
            }
        } else {
            out.push((a1, a2, nb1, nb2));
        }
    }
    out
}

/// `_getIndexforTorsion`.
fn reference_atoms(nbrs: &[usize], inv: &[u32]) -> Vec<usize> {
    let all_same = nbrs.windows(2).all(|w| inv[w[0]] == inv[w[1]])
        && nbrs.iter().all(|&a| inv[a] == inv[nbrs[0]]);
    let all_diff =
        (0..nbrs.len()).all(|i| ((i + 1)..nbrs.len()).all(|j| inv[nbrs[i]] != inv[nbrs[j]]));
    let smallest = || {
        let mut s = nbrs.to_vec();
        s.sort_by_key(|&a| inv[a]);
        vec![s[0]]
    };
    if nbrs.len() == 1 {
        vec![nbrs[0]]
    } else if all_same {
        nbrs.to_vec()
    } else if all_diff {
        smallest()
    } else if nbrs.len() == 3 {
        let (a, b, c) = (inv[nbrs[0]], inv[nbrs[1]], inv[nbrs[2]]);
        if a == b && a != c && b != c {
            vec![nbrs[2]]
        } else if a != b && a == c && b != c {
            vec![nbrs[1]]
        } else {
            vec![nbrs[0]]
        }
    } else {
        smallest()
    }
}

/// RDKit 2026.09 `GetSymmSSSR` / `RingInfo` rings: the relevant cycles,
/// each rotated to start at its smallest atom and turned so the second atom
/// is smaller than the last (`RingUtils::normalizeRing`), sorted by size and
/// then lexicographically (`MolOps::details::ringComparer`).
fn symmetrized_rings(g: &Graph) -> Vec<Vec<usize>> {
    let input: Vec<(usize, usize, bool)> = g
        .bonds
        .iter()
        .zip(&g.ring_eligible)
        .map(|(&(a, b), &e)| (a, b, e))
        .collect();
    let mut rings = chematic_perception::relevant_cycles_from_graph(g.n, &input, usize::MAX)
        .unwrap_or_default();
    for r in &mut rings {
        if let Some(start) = (0..r.len()).min_by_key(|&i| r[i]) {
            r.rotate_left(start);
        }
        if r.len() > 2 && r[r.len() - 1] < r[1] {
            r[1..].reverse();
        }
    }
    rings.sort_by(|a, b| a.len().cmp(&b.len()).then_with(|| a.cmp(b)));
    rings
}

/// RDKit `TorsionFingerprints.CalculateTorsionLists`.
pub fn rdkit_torsion_lists(
    mol: &Molecule,
    opts: &RdkitTfdOptions,
) -> Result<RdkitTorsionLists, RdkitTfdError> {
    let g = Graph::new(mol);
    let inv = chematic_fp::rdkit_morgan_redundant_atom_ids(mol, opts.symm_radius)
        .map_err(|e| RdkitTfdError::Morgan(e.to_string()))?;
    let flags = colinear_flags(mol);
    let mut non_ring = Vec::new();
    for (a1, a2, nb1, nb2) in torsion_bonds(&g, &flags, opts.ignore_colinear_bonds) {
        let d1 = reference_atoms(&nb1, &inv);
        let d2 = reference_atoms(&nb2, &inv);
        let (quartets, dev) = if d1.len() == 1 && d2.len() == 1 {
            (vec![[d1[0], a1, a2, d2[0]]], 180.0)
        } else if d1.len() == 1 {
            let dev = if nb2.len() == 2 { 90.0 } else { 60.0 };
            (d2.iter().map(|&x| [d1[0], a1, a2, x]).collect(), dev)
        } else if d2.len() == 1 {
            let dev = if nb1.len() == 2 { 90.0 } else { 60.0 };
            (d1.iter().map(|&x| [x, a1, a2, d2[0]]).collect(), dev)
        } else {
            let q: Vec<[usize; 4]> = d1
                .iter()
                .flat_map(|&x| d2.iter().map(move |&y| [x, a1, a2, y]))
                .collect();
            let dev = if nb1.len() == 2 && nb2.len() == 2 {
                90.0
            } else if nb1.len() == 3 && nb2.len() == 3 {
                60.0
            } else {
                30.0
            };
            (q, dev)
        };
        non_ring.push(RdkitTorsion {
            quartets,
            max_dev: if opts.max_dev == RdkitTfdMaxDev::Equal {
                180.0
            } else {
                dev
            },
        });
    }
    let ring = symmetrized_rings(&g)
        .into_iter()
        .map(|r| {
            let num = r.len();
            let max_dev = if num >= 14 {
                180.0
            } else {
                let k = num as f64 - 14.0;
                180.0 * (-0.025 * k * k).exp()
            };
            RdkitTorsion {
                quartets: (0..num)
                    .map(|i| [r[i], r[(i + 1) % num], r[(i + 2) % num], r[(i + 3) % num]])
                    .collect(),
                max_dev,
            }
        })
        .collect();
    Ok(RdkitTorsionLists { non_ring, ring })
}

/// NumPy's pairwise float64 summation (`pairwise_sum_DOUBLE`).
fn numpy_pairwise_sum(a: &[f64]) -> f64 {
    let n = a.len();
    if n < 8 {
        let mut res = 0.0;
        for v in a {
            res += v;
        }
        res
    } else if n <= 128 {
        let mut r = [0.0f64; 8];
        r.copy_from_slice(&a[..8]);
        let mut i = 8;
        while i < n - (n % 8) {
            for j in 0..8 {
                r[j] += a[i + j];
            }
            i += 8;
        }
        let mut res = ((r[0] + r[1]) + (r[2] + r[3])) + ((r[4] + r[5]) + (r[6] + r[7]));
        while i < n {
            res += a[i];
            i += 1;
        }
        res
    } else {
        let mut n2 = n / 2;
        n2 -= n2 % 8;
        numpy_pairwise_sum(&a[..n2]) + numpy_pairwise_sum(&a[n2..])
    }
}

/// `numpy.std` of a 1-D float64 array.
fn numpy_std(a: &[f64]) -> f64 {
    let n = a.len() as f64;
    let mean = numpy_pairwise_sum(a) / n;
    let sq: Vec<f64> = a
        .iter()
        .map(|v| {
            let d = v - mean;
            d * d
        })
        .collect();
    (numpy_pairwise_sum(&sq) / n).sqrt()
}

/// RDKit `TorsionFingerprints.CalculateTorsionWeights` (central bond chosen
/// automatically), in the order of [`rdkit_torsion_lists`].
pub fn rdkit_torsion_weights(
    mol: &Molecule,
    ignore_colinear_bonds: bool,
) -> Result<Vec<f64>, RdkitTfdError> {
    let g = Graph::new(mol);
    let n = g.n;
    let dist = g.distances();
    // _findCentralBond
    let mut stds: Vec<(f64, usize)> = Vec::new();
    for i in 0..n {
        if g.heavy_nbrs(i, None).len() < 2 {
            continue;
        }
        let row: Vec<f64> = (0..n)
            .filter(|&j| j != i)
            .map(|j| dist[i * n + j])
            .collect();
        stds.push((numpy_std(&row), i));
    }
    stds.sort_by(|a, b| a.0.total_cmp(&b.0).then(a.1.cmp(&b.1)));
    let aid1 = stds.first().ok_or(RdkitTfdError::NoCentralBond)?.1;
    let aid2 = stds[1..]
        .iter()
        .find(|(_, j)| g.bond(aid1, *j).is_some())
        .ok_or(RdkitTfdError::NoCentralBond)?
        .1;
    // _calculateBeta
    let mut dmax = 0.0f64;
    for &(b1, b2) in &g.bonds {
        if g.heavy_nbrs(b1, None).len() > 1 && g.heavy_nbrs(b2, None).len() > 1 {
            let d = dist[aid1 * n + b1].max(dist[aid1 * n + b2]);
            if d > dmax {
                dmax = d;
            }
        }
    }
    let dmax2 = dmax / 2.0;
    let beta = -(0.1f64).ln() / (dmax2 * dmax2);
    let min_d = |b1: usize, b2: usize| {
        dist[aid1 * n + b1]
            .min(dist[aid1 * n + b2])
            .min(dist[aid2 * n + b1])
            .min(dist[aid2 * n + b2])
            + 1.0
    };
    let flags = colinear_flags(mol);
    let mut weights = Vec::new();
    for (b1, b2, _, _) in torsion_bonds(&g, &flags, ignore_colinear_bonds) {
        let d = if (b1, b2) == (aid1, aid2) || (b2, b1) == (aid1, aid2) {
            0.0
        } else {
            min_d(b1, b2)
        };
        weights.push((-beta * (d * d)).exp());
    }
    for r in symmetrized_rings(&g) {
        let num = r.len();
        let mut sum = 0.0;
        for i in 0..num {
            sum += min_d(r[i], r[(i + 1) % num]);
        }
        let w = sum / num as f64;
        weights.push((-beta * (w * w)).exp() * (num as f64 / 2.0));
    }
    Ok(weights)
}

fn signed_dihedral_degrees(p: [[f64; 3]; 4]) -> f64 {
    let sub = |a: [f64; 3], b: [f64; 3]| [a[0] - b[0], a[1] - b[1], a[2] - b[2]];
    let cross = |a: [f64; 3], b: [f64; 3]| {
        [
            a[1] * b[2] - a[2] * b[1],
            a[2] * b[0] - a[0] * b[2],
            a[0] * b[1] - a[1] * b[0],
        ]
    };
    let dot = |a: [f64; 3], b: [f64; 3]| a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
    let beg_end = sub(p[2], p[1]);
    let beg_nbr = sub(p[0], p[1]);
    let crs1 = cross(beg_nbr, beg_end);
    let end_nbr = sub(p[3], p[2]);
    let crs2 = cross(end_nbr, beg_end);
    let lsq = dot(crs1, crs1) * dot(crs2, crs2);
    let cos = dot(crs1, crs2) / lsq.sqrt();
    let mut ang = if cos <= -1.0 {
        std::f64::consts::PI
    } else if cos >= 1.0 {
        0.0
    } else {
        cos.acos()
    };
    if dot(cross(crs1, crs2), beg_end) < 0.0 {
        ang *= -1.0;
    }
    ang / std::f64::consts::PI * 180.0
}

fn check_coords(n: usize, coords: &[[f64; 3]]) -> Result<(), RdkitTfdError> {
    if coords.len() != n {
        return Err(RdkitTfdError::LengthMismatch {
            atoms: n,
            rows: coords.len(),
        });
    }
    if let Some(i) = coords.iter().position(|p| !p.iter().all(|v| v.is_finite())) {
        return Err(RdkitTfdError::NonFiniteCoordinate { atom_index: i });
    }
    Ok(())
}

/// RDKit `CalculateTorsionAngles`: per torsion, the angles of its quartets
/// in [0, 360) (non-ring) or the mean |dihedral| (ring).
pub fn rdkit_torsion_angles(
    lists: &RdkitTorsionLists,
    coords: &[[f64; 3]],
) -> Vec<(Vec<f64>, f64)> {
    let at = |q: &[usize; 4]| [coords[q[0]], coords[q[1]], coords[q[2]], coords[q[3]]];
    let mut out = Vec::with_capacity(lists.non_ring.len() + lists.ring.len());
    for t in &lists.non_ring {
        let angles = t
            .quartets
            .iter()
            .map(|q| {
                let a = signed_dihedral_degrees(at(q));
                if a < 0.0 { a + 360.0 } else { a }
            })
            .collect();
        out.push((angles, t.max_dev));
    }
    for t in &lists.ring {
        let mut sum = 0.0;
        for q in &t.quartets {
            sum += signed_dihedral_degrees(at(q)).abs();
        }
        out.push((vec![sum / t.quartets.len() as f64], t.max_dev));
    }
    out
}

/// Python >= 3.12 `sum()` of floats (Neumaier compensated summation).
fn python_sum(a: &[f64]) -> f64 {
    let mut f = 0.0f64;
    let mut c = 0.0f64;
    for &x in a {
        let t = f + x;
        if f.abs() >= x.abs() {
            c += (f - t) + x;
        } else {
            c += (x - t) + f;
        }
        f = t;
    }
    if c != 0.0 && c.is_finite() {
        f += c;
    }
    f
}

/// RDKit `CalculateTFD` (sums as Python 3.12+ `sum()`).
pub fn rdkit_tfd_from_angles(
    torsions1: &[(Vec<f64>, f64)],
    torsions2: &[(Vec<f64>, f64)],
    weights: Option<&[f64]>,
) -> f64 {
    let mut deviations: Vec<f64> = torsions1
        .iter()
        .zip(torsions2)
        .map(|((t1s, dev), (t2s, _))| {
            let mut mindiff = 180.0f64;
            for t1 in t1s {
                for t2 in t2s {
                    let mut diff = (t1 - t2).abs();
                    if 360.0 - diff < diff {
                        diff = 360.0 - diff;
                    }
                    if diff < mindiff {
                        mindiff = diff;
                    }
                }
            }
            mindiff / dev
        })
        .collect();
    let sum_weights = match weights {
        Some(w) => {
            for (d, wi) in deviations.iter_mut().zip(w) {
                *d *= wi;
            }
            python_sum(w)
        }
        None => deviations.len() as f64,
    };
    let mut tfd = python_sum(&deviations);
    if sum_weights != 0.0 {
        tfd /= sum_weights;
    }
    tfd
}

/// TFD between two conformers of `mol` (RDKit `GetTFDBetweenConformers`
/// for one pair).
pub fn rdkit_tfd(
    mol: &Molecule,
    coords1: &[[f64; 3]],
    coords2: &[[f64; 3]],
    opts: &RdkitTfdOptions,
) -> Result<f64, RdkitTfdError> {
    let m = rdkit_tfd_matrix(mol, &[coords1, coords2], opts)?;
    Ok(m[0])
}

/// RDKit `GetTFDMatrix`: lower triangle, row by row ((1,0), (2,0), (2,1), ...).
pub fn rdkit_tfd_matrix(
    mol: &Molecule,
    conformers: &[&[[f64; 3]]],
    opts: &RdkitTfdOptions,
) -> Result<Vec<f64>, RdkitTfdError> {
    for c in conformers {
        check_coords(mol.atom_count(), c)?;
    }
    let lists = rdkit_torsion_lists(mol, opts)?;
    let weights = if opts.use_weights {
        Some(rdkit_torsion_weights(mol, opts.ignore_colinear_bonds)?)
    } else {
        None
    };
    let torsions: Vec<_> = conformers
        .iter()
        .map(|c| rdkit_torsion_angles(&lists, c))
        .collect();
    let mut out = Vec::new();
    for i in 0..torsions.len() {
        for j in 0..i {
            out.push(rdkit_tfd_from_angles(
                &torsions[i],
                &torsions[j],
                weights.as_deref(),
            ));
        }
    }
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn numpy_sums_follow_pairwise_blocks() {
        let small = [0.1, 0.2, 0.3];
        assert_eq!(numpy_pairwise_sum(&small), (0.1 + 0.2) + 0.3);
        let mid: Vec<f64> = (0..21).map(|i| i as f64 * 0.1).collect();
        let big: Vec<f64> = (0..300).map(|i| (i as f64).sqrt()).collect();
        let naive = |a: &[f64]| a.iter().sum::<f64>();
        assert!((numpy_pairwise_sum(&mid) - naive(&mid)).abs() < 1e-12);
        assert!((numpy_pairwise_sum(&big) - naive(&big)).abs() < 1e-9);
        assert_eq!(numpy_std(&[1.0, 1.0, 1.0]), 0.0);
        assert_eq!(numpy_std(&[0.0, 2.0]), 1.0);
    }

    #[test]
    fn python_sum_is_compensated() {
        assert_eq!(python_sum(&[]), 0.0);
        assert_eq!(python_sum(&[1e16, 1.0, -1e16]), 1.0);
        assert_eq!(python_sum(&[1.0, 1e16, -1e16]), 1.0);
        assert_eq!(python_sum(&[0.1; 10]), 1.0);
    }

    #[test]
    fn reference_atoms_cover_rdkit_cases() {
        // inv indexed by atom.
        let inv = [5, 5, 7, 7, 9];
        assert_eq!(reference_atoms(&[2], &inv), vec![2]);
        assert_eq!(reference_atoms(&[0, 1], &inv), vec![0, 1]);
        assert_eq!(reference_atoms(&[2, 0], &inv), vec![0]);
        assert_eq!(reference_atoms(&[0, 1, 4], &inv), vec![4]);
        assert_eq!(reference_atoms(&[0, 4, 1], &inv), vec![4]);
        assert_eq!(reference_atoms(&[4, 0, 1], &inv), vec![4]);
        assert_eq!(reference_atoms(&[0, 1, 2, 3], &inv), vec![0]);
    }

    #[test]
    fn dihedral_signs_and_limits() {
        let trans = [
            [1.0, 1.0, 0.0],
            [0.0, 0.0, 0.0],
            [1.0, 0.0, 0.0],
            [0.0, -1.0, 0.0],
        ];
        assert!((signed_dihedral_degrees(trans).abs() - 180.0).abs() < 1e-12);
        let cis = [
            [0.0, 1.0, 0.0],
            [0.0, 0.0, 0.0],
            [1.0, 0.0, 0.0],
            [1.0, 1.0, 0.0],
        ];
        assert_eq!(signed_dihedral_degrees(cis), 0.0);
        let plus = [
            [0.0, 1.0, 0.0],
            [0.0, 0.0, 0.0],
            [1.0, 0.0, 0.0],
            [1.0, 0.0, 1.0],
        ];
        let minus = [
            [0.0, 1.0, 0.0],
            [0.0, 0.0, 0.0],
            [1.0, 0.0, 0.0],
            [1.0, 0.0, -1.0],
        ];
        assert!((signed_dihedral_degrees(plus) + signed_dihedral_degrees(minus)).abs() < 1e-12);
    }

    #[test]
    fn tfd_from_angles_folds_and_weights() {
        let a = vec![(vec![10.0], 180.0), (vec![350.0, 20.0], 90.0)];
        let b = vec![(vec![100.0], 180.0), (vec![5.0], 90.0)];
        // deviations 90/180 and min(15, 15)/90
        let unweighted = rdkit_tfd_from_angles(&a, &b, None);
        assert!((unweighted - (0.5 + 15.0 / 90.0) / 2.0).abs() < 1e-15);
        let w = rdkit_tfd_from_angles(&a, &b, Some(&[1.0, 0.0]));
        assert_eq!(w, 0.5);
        assert_eq!(rdkit_tfd_from_angles(&a, &b, Some(&[0.0, 0.0])), 0.0);
        assert_eq!(rdkit_tfd_from_angles(&[], &[], None), 0.0);
    }

    #[test]
    fn colinear_chains_are_walked_when_kept() {
        // Hept-3-yne-like chain with a branch: C-C(C)-C#C-C(C)-C.
        let mol = chematic_smiles::parse("CC(C)C#CC(C)C").unwrap();
        let ignored = rdkit_torsion_lists(&mol, &RdkitTfdOptions::default()).unwrap();
        assert!(ignored.non_ring.is_empty());
        let kept = rdkit_torsion_lists(
            &mol,
            &RdkitTfdOptions {
                ignore_colinear_bonds: false,
                ..RdkitTfdOptions::default()
            },
        )
        .unwrap();
        assert_eq!(kept.non_ring.len(), 1);
        assert_eq!(kept.non_ring[0].quartets.len(), 4);
        // Allene: only the central C is colinear; kept, its two double bonds
        // collapse to one torsion over 1-3-5-6 (RDKit 2026.09.3 output).
        let allene = chematic_smiles::parse("CC(C)C=C=CC(C)C").unwrap();
        let quartets = |o: &RdkitTfdOptions| -> Vec<Vec<[usize; 4]>> {
            rdkit_torsion_lists(&allene, o)
                .unwrap()
                .non_ring
                .into_iter()
                .map(|t| t.quartets)
                .collect()
        };
        assert_eq!(
            quartets(&RdkitTfdOptions::default()),
            vec![
                vec![[0, 1, 3, 4], [2, 1, 3, 4]],
                vec![[4, 5, 6, 7], [4, 5, 6, 8]]
            ]
        );
        assert_eq!(
            quartets(&RdkitTfdOptions {
                ignore_colinear_bonds: false,
                ..RdkitTfdOptions::default()
            }),
            vec![
                vec![[0, 1, 3, 4], [2, 1, 3, 4]],
                vec![[1, 3, 5, 6]],
                vec![[4, 5, 6, 7], [4, 5, 6, 8]]
            ]
        );
        assert_eq!(
            kept.non_ring[0].quartets,
            vec![[0, 1, 5, 6], [0, 1, 5, 7], [2, 1, 5, 6], [2, 1, 5, 7]]
        );
        // A terminal alkyne has nothing past the triple bond.
        let terminal = chematic_smiles::parse("CC(C)C#C").unwrap();
        let o = RdkitTfdOptions {
            ignore_colinear_bonds: false,
            ..RdkitTfdOptions::default()
        };
        assert!(
            rdkit_torsion_lists(&terminal, &o)
                .unwrap()
                .non_ring
                .is_empty()
        );
    }

    #[test]
    fn torsion_max_deviation_depends_on_substitution() {
        let spec = RdkitTfdOptions {
            max_dev: RdkitTfdMaxDev::Spec,
            ..RdkitTfdOptions::default()
        };
        let max_devs = |smiles: &str| {
            let mol = chematic_smiles::parse(smiles).unwrap();
            let lists = rdkit_torsion_lists(&mol, &spec).unwrap();
            lists.non_ring.iter().map(|t| t.max_dev).collect::<Vec<_>>()
        };
        assert_eq!(max_devs("CC(C)(C)C(C)(C)C"), [60.0]);
        assert_eq!(max_devs("CC(C)C(C)(C)C"), [30.0]);
        let colinear = RdkitTfdOptions {
            ignore_colinear_bonds: false,
            ..spec
        };
        let mol = chematic_smiles::parse("CCC#CC#CCC").unwrap();
        let lists = rdkit_torsion_lists(&mol, &colinear).unwrap();
        assert_eq!(lists.non_ring.len(), 1);
        assert_eq!(lists.non_ring[0].quartets, [[0, 1, 6, 7]]);
        let mol = chematic_smiles::parse("C(#CCC)CC").unwrap();
        let reversed = rdkit_torsion_lists(&mol, &colinear).unwrap();
        assert_eq!(reversed.non_ring.len(), 1, "{reversed:?}");
        let macrocycle = chematic_smiles::parse("C1CCCCCCCCCCCCC1").unwrap();
        let lists = rdkit_torsion_lists(&macrocycle, &spec).unwrap();
        assert!(!lists.ring.is_empty());
        assert!(lists.ring.iter().all(|t| t.max_dev == 180.0));
        for smiles in [
            "CC(C)(CC)C(C)(CCC)CCCC",
            "CC(CC)C(C)CCC",
            "CCC(C)(CC)CC(C)CC",
            "N#CCC(C)CC",
        ] {
            let mol = chematic_smiles::parse(smiles).unwrap();
            let equal = rdkit_torsion_lists(&mol, &RdkitTfdOptions::default()).unwrap();
            assert!(
                equal.non_ring.iter().all(|t| t.max_dev == 180.0),
                "{smiles}"
            );
            let lists = rdkit_torsion_lists(&mol, &spec).unwrap();
            assert_eq!(lists.non_ring.len(), equal.non_ring.len(), "{smiles}");
            assert!(
                lists
                    .non_ring
                    .iter()
                    .all(|t| [30.0, 60.0, 90.0, 180.0].contains(&t.max_dev))
            );
        }
    }
}
