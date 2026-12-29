//! RDKit-compatible Dragon-style 3D descriptor vectors.
//!
//! Ports of RDKit 2026.09.3 `Code/GraphMol/Descriptors/{AUTOCORR3D,RDF,MORSE,
//! WHIM,GETAWAY,CoulombMat,MolData3Ddescriptors,Data3Ddescriptors}.cpp`:
//!
//! | Function | RDKit Python | Length |
//! |---|---|---|
//! | [`rdkit_autocorr3d`] | `rdMolDescriptors.CalcAUTOCORR3D` | 80 |
//! | [`rdkit_rdf`] | `rdMolDescriptors.CalcRDF` | 210 |
//! | [`rdkit_morse`] | `rdMolDescriptors.CalcMORSE` | 224 |
//! | [`rdkit_whim`] | `rdMolDescriptors.CalcWHIM` | 114 |
//! | [`rdkit_getaway`] | `rdMolDescriptors.CalcGETAWAY` | 273 |
//! | [`rdkit_coulomb_matrix`] | `rdMolDescriptors.CalcCoulombMat` | n × n |
//!
//! The `*_custom` variants take one weight per atom, like RDKit's
//! `customAtomPropName` argument (RDKit uses `1.0` for atoms without the
//! property; pass that value explicitly here).
//!
//! The vectors are not the same as chematic's older [`crate::whim_descriptors`],
//! [`crate::getaway_descriptors`], [`crate::rdf_descriptors`] and
//! [`crate::autocorr_3d`], which use their own, shorter definitions.
//!
//! Behaviour kept from RDKit on purpose: values are rounded to 3 decimals; the
//! atom weights index RDKit's Dragon tables by atomic number (1..=110), so
//! dummy atoms and Z > 110 are refused; NaN results (for example a single
//! atom, or coincident atoms in MORSE) are returned as NaN. For molecules with
//! more than one fragment RDKit's GETAWAY loops over every integer up to its
//! `1e8` "disconnected" distance (tens of seconds); this port visits only the
//! distances that occur and returns the same values.
//! For corrected Kier–Hall weighting (RDKit #9962), pass the result of
//! [`kier_hall_intrinsic_state_weights`] to a custom-weight descriptor.

use chematic_chem::rdkit_n_outer_elecs;
use chematic_core::{AtomIdx, Molecule};

use crate::coords::{Coords3D, Point3};
use crate::rdkit_shape_descriptors::rdkit_pbf;

/// Why an RDKit-compatible 3D descriptor vector could not be computed.
#[derive(Debug, Clone, PartialEq, Eq)]
#[non_exhaustive]
pub enum Rdkit3dDescriptorError {
    /// The molecule has no atoms.
    ZeroAtoms,
    /// `coords` (or custom weights) does not have one row per atom.
    LengthMismatch { atoms: usize, rows: usize },
    /// A coordinate is NaN or infinite.
    NonFiniteCoordinate { atom_index: usize },
    /// RDKit's Dragon tables cover atomic numbers 1..=110 only.
    UnsupportedElement {
        atom_index: usize,
        atomic_number: u8,
    },
}

impl std::fmt::Display for Rdkit3dDescriptorError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::ZeroAtoms => write!(f, "molecule has no atoms"),
            Self::LengthMismatch { atoms, rows } => {
                write!(f, "expected {atoms} rows (one per atom), got {rows}")
            }
            Self::NonFiniteCoordinate { atom_index } => {
                write!(f, "coordinate of atom {atom_index} is not finite")
            }
            Self::UnsupportedElement {
                atom_index,
                atomic_number,
            } => write!(
                f,
                "atom {atom_index} has atomic number {atomic_number}; RDKit's 3D descriptor tables cover 1..=110"
            ),
        }
    }
}

impl std::error::Error for Rdkit3dDescriptorError {}

// ---------------------------------------------------------------------------
// Data3Ddescriptors.cpp tables (Dragon 6 values, relative to carbon)
// ---------------------------------------------------------------------------

#[rustfmt::skip]
const MW: [f64; 110] = [
    0.0841, 0.3333, 0.5779, 0.7504, 0.9001, 1.0, 1.1665, 1.3322, 1.582, 1.6803, 1.9143, 2.0237,
    2.2465, 2.3389, 2.5787, 2.6703, 2.9517, 3.3262, 3.2555, 3.3371, 3.7432, 3.9856, 4.2416, 4.3297,
    4.5745, 4.6503, 4.9067, 4.8868, 5.2914, 5.4446, 5.8052, 6.0458, 6.2381, 6.5745, 6.6528, 6.9775,
    7.1164, 7.2956, 7.4027, 7.5957, 7.7357, 7.9883, 8.1599, 8.4155, 8.5684, 8.8609, 8.9817, 9.3597,
    9.5604, 9.8843, 10.1382, 10.6245, 10.5662, 10.9317, 11.0662, 11.4344, 11.5659, 11.6666, 11.7326,
    12.01, 12.0733, 12.5196, 12.6531, 13.0933, 13.2327, 13.5304, 13.7327, 13.9267, 14.0661, 14.408,
    14.5684, 14.8618, 15.0664, 15.3072, 15.5043, 15.8393, 16.0047, 16.2431, 16.4005, 16.7019,
    17.0175, 17.2523, 17.4005, 17.4854, 17.4854, 18.4846, 18.5679, 18.8177, 18.9009, 19.3204,
    19.237, 19.8192, 19.7336, 20.3164, 20.2331, 20.5662, 20.5662, 20.8993, 20.9825, 21.3988,
    21.4821, 21.5654, 21.8152, 21.7319, 21.8152, 22.1482, 21.9817, 22.398, 22.3147, 22.5645,
];

#[rustfmt::skip]
const VDW: [f64; 110] = [
    0.2634, 0.5583, 1.2269, 0.0, 0.0, 1.0, 0.758, 0.7148, 0.6467, 0.7434, 2.381, 1.0539, 0.0,
    1.8848, 1.1871, 1.1871, 1.0909, 1.3523, 4.2328, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.8814,
    0.5583, 0.5466, 1.3309, 0.0, 1.2886, 1.396, 1.2886, 1.6778, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0,
    0.0, 0.0, 0.8814, 1.0355, 0.8027, 1.4631, 2.0797, 0.0, 1.7794, 1.5802, 2.051, 0.0, 0.0, 0.0,
    0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0,
    0.0, 1.0355, 0.931, 0.758, 1.5326, 1.6778, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 1.3095,
    0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0,
];

#[rustfmt::skip]
const NEG: [f64; 110] = [
    0.9418, 0.0, 0.3236, 0.6582, 0.8291, 1.0, 1.16, 1.3273, 1.4545, 1.6364, 0.2036, 0.48, 0.6218,
    0.7782, 0.9164, 1.0764, 1.2655, 1.2036, 0.1636, 0.3455, 0.3709, 0.3964, 0.5055, 0.6036, 0.8,
    0.8, 0.9309, 0.7055, 0.72, 0.8109, 0.88, 0.9527, 1.0255, 1.0945, 1.1709, 1.0582, 0.1127,
    0.2618, 0.2364, 0.3273, 0.5164, 0.4182, 0.0, 0.0, 0.0, 0.0, 0.6655, 0.72, 0.7782, 0.8364,
    0.8945, 0.9527, 1.0109, 0.8509, 0.08, 0.2473, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0,
    0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.3564, 0.0, 0.0, 0.0, 0.0, 0.0, 0.8, 0.8182, 0.8327,
    0.8509, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0,
    0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0,
];

#[rustfmt::skip]
const POL: [f64; 110] = [
    0.3807, 0.1136, 13.8068, 3.1818, 1.7216, 1.0, 0.625, 0.4545, 0.3182, 0.2216, 13.4091, 6.0227,
    3.8636, 3.0568, 2.0625, 1.6477, 1.2386, 0.9318, 24.6591, 12.9545, 10.1136, 8.2955, 7.0455,
    6.5909, 5.3409, 4.7727, 4.2614, 3.8636, 3.4659, 4.0341, 4.6136, 3.4489, 2.4489, 2.142, 1.733,
    1.4091, 26.875, 15.6818, 12.8977, 10.1705, 8.9205, 7.2727, 6.4773, 5.4545, 4.8864, 2.7273,
    4.0909, 4.0909, 5.7955, 4.375, 3.75, 3.125, 3.0398, 2.2955, 33.8636, 22.5568, 17.6705, 16.8182,
    16.0227, 17.8409, 17.1023, 16.3636, 15.7386, 13.3523, 14.4886, 13.9205, 13.4091, 12.8977,
    12.3864, 11.9318, 12.4432, 9.2045, 7.4432, 6.3068, 5.5114, 4.8295, 4.3182, 3.6932, 3.2955,
    3.2386, 4.3182, 3.8636, 4.2045, 3.8636, 3.4091, 3.0114, 27.6705, 21.7614, 18.2386, 18.2386,
    14.4318, 15.5682, 14.0909, 13.9205, 13.2386, 13.0682, 12.8977, 11.6477, 11.1932, 13.5227,
    10.3409, 9.9432, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0,
];

#[rustfmt::skip]
const IONPOL: [f64; 110] = [
    1.2076, 2.1835, 0.4788, 0.8279, 0.7369, 1.0, 1.2907, 1.2094, 1.5473, 1.9151, 0.4564, 0.679,
    0.5316, 0.7239, 0.9313, 0.92, 1.1516, 1.3996, 0.3855, 0.5429, 0.5827, 0.6064, 0.5991, 0.6009,
    0.6602, 0.7018, 0.6999, 0.6785, 0.6862, 0.8343, 0.5328, 0.7016, 0.8717, 0.8661, 1.0492, 1.2433,
    0.371, 0.5058, 0.5521, 0.5891, 0.6002, 0.6299, 0.6465, 0.6537, 0.6624, 0.7404, 0.6728, 0.7987,
    0.5139, 0.6522, 0.7645, 0.8001, 0.9282, 1.0772, 0.3458, 0.4628, 0.4953, 0.4919, 0.486, 0.4907,
    0.4929, 0.5012, 0.5036, 0.5461, 0.5208, 0.5274, 0.5348, 0.5424, 0.5492, 0.5554, 0.4819, 0.6061,
    0.6705, 0.6984, 0.6957, 0.7494, 0.7963, 0.7956, 0.8193, 0.9269, 0.5425, 0.6587, 0.647, 0.7472,
    0.0, 0.9545, 0.3617, 0.4688, 0.4591, 0.5601, 0.5231, 0.5501, 0.5564, 0.5352, 0.5305, 0.5321,
    0.5504, 0.5579, 0.5701, 0.5772, 0.5844, 0.5906, 0.4352, 0.5328, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0,
];

// 2.3026 is a covalent radius ratio, not ln(10).
#[allow(clippy::approx_constant)]
#[rustfmt::skip]
const RCOV: [f64; 110] = [
    0.4079, 0.3684, 1.6842, 1.2632, 1.1053, 1.0, 0.9342, 0.8684, 0.75, 0.7632, 2.1842, 1.8553,
    1.5921, 1.4605, 1.4079, 1.3816, 1.3421, 1.3947, 2.6711, 2.3158, 2.2368, 2.1053, 2.0132, 1.8289,
    1.8289, 1.7368, 1.6579, 1.6316, 1.7368, 1.6053, 1.6053, 1.5789, 1.5658, 1.5789, 1.5789, 1.5263,
    2.8947, 2.5658, 2.5, 2.3026, 2.1579, 2.0263, 1.9342, 1.9211, 1.8684, 1.8289, 1.9079, 1.8947,
    1.8684, 1.8289, 1.8289, 1.8158, 1.8289, 1.8421, 3.2105, 2.8289, 2.7237, 2.6842, 2.6711, 2.6447,
    2.6184, 2.6053, 2.6053, 2.5789, 2.5526, 2.5263, 2.5263, 2.4868, 2.5, 2.4605, 2.4605, 2.3026,
    2.2368, 2.1316, 1.9868, 1.8947, 1.8553, 1.7895, 1.7895, 1.7368, 1.9079, 1.9211, 1.9474, 1.8421,
    1.9737, 1.9737, 3.4211, 2.9079, 2.8289, 2.7105, 2.6316, 2.5789, 2.5, 2.4605, 2.3684, 2.2237,
    0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0,
];

// ---------------------------------------------------------------------------
// Shared molecule data (MolData3Ddescriptors.cpp)
// ---------------------------------------------------------------------------

/// RDKit's "disconnected" topological distance (`MolOps::getDistanceMat`).
const DISCONNECTED: f64 = 1e8;

struct Prepared {
    n: usize,
    z: Vec<usize>,
    pos: Vec<[f64; 3]>,
    /// Euclidean distances, row-major n × n.
    dist3d: Vec<f64>,
    /// Topological distances (bond count, `1e8` when disconnected), n × n.
    topo: Vec<f64>,
    /// Unweighted adjacency, n × n.
    adj: Vec<bool>,
}

impl Prepared {
    fn new(mol: &Molecule, coords: &[[f64; 3]]) -> Result<Self, Rdkit3dDescriptorError> {
        let n = mol.atom_count();
        if n == 0 {
            return Err(Rdkit3dDescriptorError::ZeroAtoms);
        }
        if coords.len() != n {
            return Err(Rdkit3dDescriptorError::LengthMismatch {
                atoms: n,
                rows: coords.len(),
            });
        }
        let mut z = Vec::with_capacity(n);
        for (i, p) in coords.iter().enumerate() {
            if !p.iter().all(|v| v.is_finite()) {
                return Err(Rdkit3dDescriptorError::NonFiniteCoordinate { atom_index: i });
            }
            let atom = mol.atom(AtomIdx(i as u32));
            let atomic_number = if atom.wildcard {
                0
            } else {
                atom.element.atomic_number()
            };
            if !(1..=110).contains(&atomic_number) {
                return Err(Rdkit3dDescriptorError::UnsupportedElement {
                    atom_index: i,
                    atomic_number,
                });
            }
            z.push(atomic_number as usize);
        }
        let mut dist3d = vec![0.0; n * n];
        for i in 0..n {
            for j in 0..i {
                let d = [
                    coords[i][0] - coords[j][0],
                    coords[i][1] - coords[j][1],
                    coords[i][2] - coords[j][2],
                ];
                let r = (d[0] * d[0] + d[1] * d[1] + d[2] * d[2]).sqrt();
                dist3d[i * n + j] = r;
                dist3d[j * n + i] = r;
            }
        }
        let mut adj = vec![false; n * n];
        let mut topo = vec![DISCONNECTED; n * n];
        let mut queue = std::collections::VecDeque::new();
        for s in 0..n {
            topo[s * n + s] = 0.0;
            queue.push_back(s);
            while let Some(cur) = queue.pop_front() {
                let d = topo[s * n + cur];
                for (nb, _) in mol.neighbors(AtomIdx(cur as u32)) {
                    let nb = nb.0 as usize;
                    if s == cur {
                        adj[s * n + nb] = true;
                    }
                    if topo[s * n + nb] == DISCONNECTED {
                        topo[s * n + nb] = d + 1.0;
                        queue.push_back(nb);
                    }
                }
            }
        }
        Ok(Self {
            n,
            z,
            pos: coords.to_vec(),
            dist3d,
            topo,
            adj,
        })
    }

    fn table(&self, t: &[f64; 110]) -> Vec<f64> {
        self.z.iter().map(|&z| t[z - 1]).collect()
    }

    fn rcov(&self) -> Vec<f64> {
        self.z.iter().map(|&z| RCOV[z - 1] / RCOV[5]).collect()
    }

    /// The seven standard weightings, in RDKit's u, m, v, e, p, i, s order.
    fn standard_weights(&self, mol: &Molecule) -> [Vec<f64>; 7] {
        [
            vec![1.0; self.n],
            self.table(&MW),
            self.table(&VDW),
            self.table(&NEG),
            self.table(&POL),
            self.table(&IONPOL),
            intrinsic_state_weights(mol, true),
        ]
    }
}

/// Kier–Hall intrinsic states using the heavy-neighbor count as the divisor.
///
/// Pass these weights to a custom-weight 3D descriptor. The default
/// RDKit-compatible descriptors reproduce RDKit 2026.09.3, including its
/// implicit-hydrogen divisor behavior (RDKit #9962).
pub fn kier_hall_intrinsic_state_weights(mol: &Molecule) -> Vec<f64> {
    intrinsic_state_weights(mol, false)
}

fn intrinsic_state_weights(mol: &Molecule, rdkit_legacy: bool) -> Vec<f64> {
    mol.atoms()
        .map(|(idx, atom)| {
            let z = atom.element.atomic_number();
            let degree = mol.degree(idx);
            if degree == 0 || z <= 1 {
                return 1.0;
            }
            let bonded_hydrogens = mol
                .neighbors(idx)
                .filter(|(nb, _)| mol.atom(*nb).element.atomic_number() == 1)
                .count() as i32;
            let hydrogens = i32::from(chematic_core::implicit_hcount(mol, idx)) + bonded_hydrogens;
            let subtract = if rdkit_legacy {
                hydrogens
            } else {
                bonded_hydrogens
            };
            let divisor = (degree as i32 - subtract) as f64;
            if divisor <= 0.0 {
                return 1.0;
            }
            let valence_electrons = f64::from(i32::from(rdkit_n_outer_elecs(z)) - hydrogens);
            let period = principal_quantum_number(z as usize) as f64;
            (1000.0 * (4.0 / (period * period) * valence_electrons + 1.0) / divisor).round()
                / 1000.0
        })
        .collect()
}

fn principal_quantum_number(z: usize) -> u32 {
    match z {
        0..=2 => 1,
        3..=10 => 2,
        11..=18 => 3,
        19..=36 => 4,
        37..=54 => 5,
        55..=86 => 6,
        _ => 7,
    }
}

fn round3(x: f64) -> f64 {
    (x * 1000.0).round() / 1000.0
}

fn checked_weights(n: usize, weights: &[f64]) -> Result<(), Rdkit3dDescriptorError> {
    if weights.len() == n {
        Ok(())
    } else {
        Err(Rdkit3dDescriptorError::LengthMismatch {
            atoms: n,
            rows: weights.len(),
        })
    }
}

// ---------------------------------------------------------------------------
// AUTOCORR3D
// ---------------------------------------------------------------------------

fn autocorr_row(p: &Prepared, w: &[f64]) -> [f64; 10] {
    let n = p.n;
    let denom = (n * n.saturating_sub(1)) as f64;
    // One pass serves all ten lags; each lag is summed in the same order as a
    // pass of its own.
    let mut acc = [0.0; 10];
    for j in 0..n {
        let mut col = [0.0; 10];
        for i in 0..n {
            let lag = p.topo[i * n + j];
            if (1.0..=10.0).contains(&lag) {
                col[lag as usize - 1] += w[i] * p.dist3d[i * n + j];
            }
        }
        for (a, c) in acc.iter_mut().zip(col) {
            *a += c * w[j];
        }
    }
    acc.map(|a| round3(if a.is_nan() { 0.0 } else { a } / denom))
}

/// RDKit `CalcAUTOCORR3D`: 80 values (TDB01u..TDB10r).
pub fn rdkit_autocorr3d(
    mol: &Molecule,
    coords: &[[f64; 3]],
) -> Result<Vec<f64>, Rdkit3dDescriptorError> {
    let p = Prepared::new(mol, coords)?;
    let [u, m, v, e, pol, i, s] = p.standard_weights(mol);
    let r = p.rcov();
    let mut out = Vec::with_capacity(80);
    for w in [&u, &m, &v, &e, &pol, &i, &s, &r] {
        out.extend_from_slice(&autocorr_row(&p, w));
    }
    Ok(out)
}

/// RDKit `CalcAUTOCORR3D(mol, CustomAtomProperty=...)`: 10 values.
pub fn rdkit_autocorr3d_custom(
    mol: &Molecule,
    coords: &[[f64; 3]],
    weights: &[f64],
) -> Result<Vec<f64>, Rdkit3dDescriptorError> {
    let p = Prepared::new(mol, coords)?;
    checked_weights(p.n, weights)?;
    Ok(autocorr_row(&p, weights).to_vec())
}

// ---------------------------------------------------------------------------
// RDF and MORSE
// ---------------------------------------------------------------------------

fn pair_sum(p: &Prepared, weights: &[&[f64]], kernel: impl Fn(f64) -> f64) -> Vec<f64> {
    let n = p.n;
    let mut acc = vec![0.0; weights.len()];
    for j in 0..n.saturating_sub(1) {
        for k in (j + 1)..n {
            let f = kernel(p.dist3d[j * n + k]);
            for (a, w) in acc.iter_mut().zip(weights) {
                *a += w[j] * w[k] * f;
            }
        }
    }
    acc
}

fn rdf_block(p: &Prepared, weights: &[&[f64]]) -> Vec<f64> {
    let bins = 30;
    let mut out = vec![0.0; bins * weights.len()];
    for b in 0..bins {
        let r = 1.0 + b as f64 * 0.5;
        let sums = pair_sum(p, weights, |d| (-100.0 * (r - d).powi(2)).exp());
        for (w, s) in sums.into_iter().enumerate() {
            out[w * bins + b] = round3(s);
        }
    }
    out
}

fn morse_block(p: &Prepared, weights: &[&[f64]]) -> Vec<f64> {
    let bins = 32;
    let mut out = vec![0.0; bins * weights.len()];
    for b in 0..bins {
        let r = b as f64;
        let sums = if b == 0 {
            pair_sum(p, weights, |_| 1.0)
        } else {
            pair_sum(p, weights, |d| (r * d).sin() / (r * d))
        };
        for (w, s) in sums.into_iter().enumerate() {
            out[w * bins + b] = round3(s);
        }
    }
    out
}

/// RDKit `CalcRDF`: 210 values (RDF010u..RDF155s).
pub fn rdkit_rdf(mol: &Molecule, coords: &[[f64; 3]]) -> Result<Vec<f64>, Rdkit3dDescriptorError> {
    let p = Prepared::new(mol, coords)?;
    let ws = p.standard_weights(mol);
    let refs: Vec<&[f64]> = ws.iter().map(Vec::as_slice).collect();
    Ok(rdf_block(&p, &refs))
}

/// RDKit `CalcRDF(mol, CustomAtomProperty=...)`: 30 values.
pub fn rdkit_rdf_custom(
    mol: &Molecule,
    coords: &[[f64; 3]],
    weights: &[f64],
) -> Result<Vec<f64>, Rdkit3dDescriptorError> {
    let p = Prepared::new(mol, coords)?;
    checked_weights(p.n, weights)?;
    Ok(rdf_block(&p, &[weights]))
}

/// RDKit `CalcMORSE`: 224 values (Mor01u..Mor32s).
///
/// Like RDKit 2026.09, the sums run in atom-index order and are then rounded
/// to 3 decimals, so a value that falls on a rounding tie can differ by 0.001
/// between two atom orders of the same molecule (RDKit-identical for each
/// order; seen in 9 of 296 NCI molecules). Kept for RDKit parity.
pub fn rdkit_morse(
    mol: &Molecule,
    coords: &[[f64; 3]],
) -> Result<Vec<f64>, Rdkit3dDescriptorError> {
    let p = Prepared::new(mol, coords)?;
    let ws = p.standard_weights(mol);
    let refs: Vec<&[f64]> = ws.iter().map(Vec::as_slice).collect();
    Ok(morse_block(&p, &refs))
}

/// RDKit `CalcMORSE(mol, CustomAtomProperty=...)`: 32 values.
pub fn rdkit_morse_custom(
    mol: &Molecule,
    coords: &[[f64; 3]],
    weights: &[f64],
) -> Result<Vec<f64>, Rdkit3dDescriptorError> {
    let p = Prepared::new(mol, coords)?;
    checked_weights(p.n, weights)?;
    Ok(morse_block(&p, &[weights]))
}

// ---------------------------------------------------------------------------
// Symmetric eigen decomposition (stands in for Eigen::JacobiSVD on the
// symmetric matrices RDKit decomposes)
// ---------------------------------------------------------------------------

/// Cyclic Jacobi on a symmetric n × n matrix (row-major). Returns the
/// eigenvalues and the eigenvectors as columns of a row-major matrix.
fn sym_eigen(mut a: Vec<f64>, n: usize) -> (Vec<f64>, Vec<f64>) {
    let mut v = vec![0.0; n * n];
    for i in 0..n {
        v[i * n + i] = 1.0;
    }
    for _sweep in 0..100 {
        let mut off = 0.0;
        let mut diag = 0.0;
        for i in 0..n {
            diag += a[i * n + i] * a[i * n + i];
            for j in (i + 1)..n {
                off += a[i * n + j] * a[i * n + j];
            }
        }
        if off <= f64::EPSILON * f64::EPSILON * diag.max(f64::MIN_POSITIVE) {
            break;
        }
        for p in 0..n {
            for q in (p + 1)..n {
                let apq = a[p * n + q];
                if apq == 0.0 {
                    continue;
                }
                let theta = (a[q * n + q] - a[p * n + p]) / (2.0 * apq);
                let t = theta.signum() / (theta.abs() + (theta * theta + 1.0).sqrt());
                let t = if theta == 0.0 { 1.0 } else { t };
                let c = 1.0 / (t * t + 1.0).sqrt();
                let s = t * c;
                for k in 0..n {
                    let akp = a[k * n + p];
                    let akq = a[k * n + q];
                    a[k * n + p] = c * akp - s * akq;
                    a[k * n + q] = s * akp + c * akq;
                }
                for k in 0..n {
                    let apk = a[p * n + k];
                    let aqk = a[q * n + k];
                    a[p * n + k] = c * apk - s * aqk;
                    a[q * n + k] = s * apk + c * aqk;
                }
                for k in 0..n {
                    let vkp = v[k * n + p];
                    let vkq = v[k * n + q];
                    v[k * n + p] = c * vkp - s * vkq;
                    v[k * n + q] = s * vkp + c * vkq;
                }
            }
        }
    }
    ((0..n).map(|i| a[i * n + i]).collect(), v)
}

/// Columns of `pos` centred on the unweighted mean (`GetCenterMatrix`).
fn centred(pos: &[[f64; 3]]) -> Vec<[f64; 3]> {
    let n = pos.len() as f64;
    let mut mean = [0.0; 3];
    for p in pos {
        for c in 0..3 {
            mean[c] += p[c];
        }
    }
    for m in &mut mean {
        *m /= n;
    }
    pos.iter()
        .map(|p| [p[0] - mean[0], p[1] - mean[1], p[2] - mean[2]])
        .collect()
}

// ---------------------------------------------------------------------------
// WHIM
// ---------------------------------------------------------------------------

/// `getWhimD`: the 18 intermediate values
/// L1 L2 L3 T A V P1 P2 P3 K E1 E2 E3 D G1 G2 G3 G.
fn whim_d(x: &[[f64; 3]], w: &[f64], th: f64) -> [f64; 18] {
    let n = x.len();
    let mut weight: f64 = w.iter().sum();
    if weight.abs() < 1e-4 {
        weight = 1.0;
    }
    let mut cov = vec![0.0; 9];
    for a in 0..3 {
        for b in 0..3 {
            let mut s = 0.0;
            for (row, wi) in x.iter().zip(w) {
                s += row[a] * wi * row[b];
            }
            cov[a * 3 + b] = s / weight;
        }
    }
    let (evals, evecs) = sym_eigen(cov, 3);
    // Singular values are |eigenvalues|, sorted descending.
    let mut order = [0usize, 1, 2];
    order.sort_by(|&i, &j| evals[j].abs().total_cmp(&evals[i].abs()));
    let sv = [
        evals[order[0]].abs(),
        evals[order[1]].abs(),
        evals[order[2]].abs(),
    ];
    let mut scores = vec![[0.0f64; 3]; n];
    for (row, out) in x.iter().zip(scores.iter_mut()) {
        for (c, &col) in order.iter().enumerate() {
            out[c] = row[0] * evecs[col] + row[1] * evecs[3 + col] + row[2] * evecs[6 + col];
        }
    }

    let mut r = [0.0; 18];
    r[0] = sv[0];
    r[1] = sv[1];
    r[2] = sv[2];
    r[3] = sv[0] + sv[1] + sv[2];
    r[4] = sv[0] * sv[1] + sv[0] * sv[2] + sv[1] * sv[2];
    r[5] = r[3] + r[4] + sv[0] * sv[1] * sv[2];
    let t = sv[0] + sv[1] + sv[2];
    r[6] = sv[0] / t;
    r[7] = sv[1] / t;
    r[8] = sv[2] / t;
    let mut k = 0.0;
    for v in &r[..3] {
        k += (v / r[3] - 1.0 / 3.0).abs();
    }
    r[9] = 3.0 / 4.0 * k;
    for c in 0..3 {
        let s4: f64 = scores.iter().map(|s| s[c].powi(4)).sum();
        r[10 + c] = if s4 > 0.0 {
            n as f64 * r[c].powi(2) / s4
        } else {
            0.0
        };
    }
    r[13] = (r[10] + r[11] + r[12]) / 3.0;

    for s in &mut scores {
        for v in s.iter_mut() {
            *v = round3(*v);
        }
    }
    let nat = n as f64;
    let mut gamma = [0.0; 3];
    for (c, g) in gamma.iter_mut().enumerate() {
        let mut sym = vec![0.0; 2 * n];
        let mut ns = 0.0;
        let mut na = 0.0;
        for j in 0..n {
            let mut matched = false;
            for k in 0..n {
                if j == k {
                    continue;
                }
                if (scores[j][c] + scores[k][c]).abs() <= th {
                    ns += 1.0;
                    matched = true;
                    sym[j] = 1.0;
                    sym[j + n] = 2.0;
                    sym[k] = 1.0;
                    sym[k + n] = 2.0;
                    break;
                }
            }
            if !matched {
                na += 1.0;
                sym[j] = 0.0;
                sym[j + n] = scores[j][c].abs();
            }
        }
        for aj in 0..n {
            if sym[aj + n] < th && sym[aj] < 1.0 {
                ns += 1.0;
                na -= 1.0;
            }
        }
        let ln2 = 2f64.ln();
        let gammainv = if ns == 0.0 {
            1.0 - (na / nat) * (1.0 / nat).ln() / ln2
        } else {
            1.0 - ((ns / nat) * (ns / nat).ln() / ln2 + (na / nat) * (1.0 / nat).ln() / ln2)
        };
        *g = 1.0 / gammainv;
    }
    r[14] = gamma[0];
    r[15] = gamma[1];
    r[16] = gamma[2];
    r[17] = (gamma[0] * gamma[1] * gamma[2]).powf(1.0 / 3.0);
    r
}

/// RDKit `CalcWHIM(mol, thresh=0.001)`: 114 values (pass 0.001 for RDKit's
/// Python default).
pub fn rdkit_whim(
    mol: &Molecule,
    coords: &[[f64; 3]],
    thresh: f64,
) -> Result<Vec<f64>, Rdkit3dDescriptorError> {
    let p = Prepared::new(mol, coords)?;
    let x = centred(&p.pos);
    let ws = p.standard_weights(mol);
    let w: Vec<[f64; 18]> = ws.iter().map(|wv| whim_d(&x, wv, thresh)).collect();
    let mut res = vec![0.0; 114];
    let map1 = [0usize, 1, 2, 6, 7, 14, 15, 16, 10, 11, 12];
    for (k, wk) in w.iter().enumerate() {
        for (i, &m) in map1.iter().enumerate() {
            res[i + 11 * k] = round3(wk[m]);
        }
    }
    for (i, wi) in w.iter().take(2).enumerate() {
        res[i + 13 * 7] = round3(wi[17]);
    }
    for (i, wi) in w.iter().enumerate() {
        res[i + 11 * 7] = round3(wi[3]);
        res[i + 12 * 7] = round3(wi[4]);
        res[i + 13 * 7 + 2] = round3(wi[9]);
        res[i + 14 * 7 + 2] = round3(wi[13]);
        res[i + 15 * 7 + 2] = round3(wi[5]);
    }
    Ok(res)
}

/// RDKit `CalcWHIM(mol, thresh, CustomAtomProperty=...)`: 17 values.
pub fn rdkit_whim_custom(
    mol: &Molecule,
    coords: &[[f64; 3]],
    thresh: f64,
    weights: &[f64],
) -> Result<Vec<f64>, Rdkit3dDescriptorError> {
    let p = Prepared::new(mol, coords)?;
    checked_weights(p.n, weights)?;
    let w = whim_d(&centred(&p.pos), weights, thresh);
    let map1 = [
        0usize, 1, 2, 6, 7, 14, 15, 16, 10, 11, 12, 3, 4, 17, 9, 13, 5,
    ];
    Ok(map1.iter().map(|&m| round3(w[m])).collect())
}

// ---------------------------------------------------------------------------
// GETAWAY
// ---------------------------------------------------------------------------

/// C `printf("%.*g", prec, x)` (also iostream's default `operator<<` with
/// precision 6).
fn c_format_g(x: f64, prec: usize) -> String {
    if x == 0.0 {
        return if x.is_sign_negative() { "-0" } else { "0" }.to_string();
    }
    if !x.is_finite() {
        return if x.is_nan() {
            "nan".to_string()
        } else if x > 0.0 {
            "inf".to_string()
        } else {
            "-inf".to_string()
        };
    }
    let p = prec.max(1);
    let sci = format!("{:.*e}", p - 1, x);
    let (mantissa, exp) = sci.split_once('e').expect("exponent");
    let exp: i32 = exp.parse().expect("exponent digits");
    let strip = |s: &str| -> String {
        if s.contains('.') {
            s.trim_end_matches('0').trim_end_matches('.').to_string()
        } else {
            s.to_string()
        }
    };
    if exp < -4 || exp >= p as i32 {
        let sign = if exp < 0 { '-' } else { '+' };
        format!("{}e{}{:02}", strip(mantissa), sign, exp.abs())
    } else {
        let decimals = (p as i32 - 1 - exp).max(0) as usize;
        strip(&format!("{:.*}", decimals, x))
    }
}

/// `round_to_n_digits_`: `atof(sprintf("%.*g", n, x))`.
fn round_to_n_digits(x: f64, n: usize) -> f64 {
    c_format_g(x, n).parse().unwrap_or(x)
}

/// C `atoi`: leading whitespace, optional sign, digits; 0 when none.
fn c_atoi(s: &str) -> i64 {
    let s = s.trim_start();
    let (neg, rest) = match s.as_bytes().first() {
        Some(b'-') => (true, &s[1..]),
        Some(b'+') => (false, &s[1..]),
        _ => (false, s),
    };
    let mut v: i64 = 0;
    for b in rest.bytes() {
        if !b.is_ascii_digit() {
            break;
        }
        v = v.wrapping_mul(10).wrapping_add(i64::from(b - b'0'));
    }
    if neg { -v } else { v }
}

fn count_leading_zeros(s: &str) -> usize {
    s.bytes().take_while(|&b| b == b'0').count()
}

/// `IsClose2`: compares the fractional digits of the default-formatted values.
fn is_close2(a: f64, b: f64) -> bool {
    let sa = c_format_g(a, 6);
    let sb = c_format_g(b, 6);
    let frac = |s: &str| -> String {
        match s.find('.') {
            Some(i) => s[i + 1..].to_string(),
            None => s.to_string(),
        }
    };
    let mut ta = frac(&sa);
    let mut tb = frac(&sb);
    if count_leading_zeros(&ta) == count_leading_zeros(&tb) {
        if ta.len() > tb.len() {
            tb.push('0');
        }
        if ta.len() < tb.len() {
            ta.push('0');
        }
    }
    ta.len() == tb.len() && (c_atoi(&ta) - c_atoi(&tb)).abs() < 2
}

/// `clusterArray2`, ported statement by statement (including its quirks).
fn cluster_array2(mut data: Vec<f64>) -> Vec<f64> {
    let mut store = Vec::new();
    data.sort_by(|a, b| b.total_cmp(a));
    let mut b: std::collections::VecDeque<f64> = data.into();
    let mut count = 0i64;
    while let Some(dk) = b.pop_front() {
        count += 1;
        if b.is_empty() {
            store.push(count as f64);
        }
        let mut i = 0usize;
        while i < b.len() {
            if is_close2(dk, b[i]) {
                count += 1;
            } else {
                store.push(count as f64);
                for _ in 0..i {
                    b.pop_front();
                }
                count = 0;
                break;
            }
            if i == b.len() - 1 {
                store.push(count as f64);
                b.pop_front();
                count = 0;
            }
            i += 1;
        }
    }
    store
}

/// Accumulators for one weighting.
#[derive(Default, Clone)]
struct GetawayAcc {
    hats_k: [f64; 9],
    h_k: [f64; 9],
    r_k: [f64; 8],
    r_p: [f64; 8],
    hats_t: f64,
    h0_t: f64,
    r0_t: f64,
}

/// Leverage matrix H = X pinv(XᵀX) Xᵀ (singular values <= 1e-3 dropped) and
/// the R matrix sqrt(h_ii h_jj) / r_ij.
fn getaway_leverage(p: &Prepared) -> (Vec<f64>, Vec<f64>) {
    let n = p.n;
    let x = centred(&p.pos);
    // Weighted = X^T X; H = X pinv(Weighted) X^T with singular values <= 1e-3 dropped.
    let mut xtx = vec![0.0; 9];
    for a in 0..3 {
        for b in 0..3 {
            xtx[a * 3 + b] = x.iter().map(|r| r[a] * r[b]).sum();
        }
    }
    let (evals, evecs) = sym_eigen(xtx, 3);
    let mut pinv = [[0.0f64; 3]; 3];
    for (k, &l) in evals.iter().enumerate() {
        if l.abs() > 1e-3 {
            for a in 0..3 {
                for b in 0..3 {
                    pinv[a][b] += evecs[a * 3 + k] * evecs[b * 3 + k] / l;
                }
            }
        }
    }
    let mut h = vec![0.0; n * n];
    for i in 0..n {
        let mut t = [0.0; 3];
        for (b, tb) in t.iter_mut().enumerate() {
            *tb = (0..3).map(|a| x[i][a] * pinv[a][b]).sum();
        }
        for j in 0..n {
            h[i * n + j] = t[0] * x[j][0] + t[1] * x[j][1] + t[2] * x[j][2];
        }
    }
    let mut r = vec![0.0; n * n];
    for i in 0..n.saturating_sub(1) {
        for j in (i + 1)..n {
            let v = (h[i * n + i] * h[j * n + j]).sqrt() / p.dist3d[i * n + j];
            r[i * n + j] = v;
            r[j * n + i] = v;
        }
    }

    (h, r)
}

/// ITH, ISH, HIC, HGM, RCON, RARS, REIG.
fn getaway_head(mol: &Molecule, p: &Prepared, h: &[f64], r: &[f64], precision: usize) -> Vec<f64> {
    let n = p.n;
    let mut head = vec![0.0; 7];
    let heavy_lev: Vec<f64> = (0..n)
        .filter(|&i| p.z[i] > 1)
        .map(|i| round_to_n_digits(h[i * n + i], precision))
        .collect();
    let clusters = cluster_array2(heavy_lev.clone());
    let num_heavy = heavy_lev.len() as f64;
    let ith0 = num_heavy * num_heavy.ln() / 2f64.ln();
    let mut ith = ith0;
    for c in clusters {
        ith -= c * c.ln() / 2f64.ln();
    }
    head[0] = round3(ith);
    head[1] = round3(ith / ith0);
    let coords3 = Coords3D {
        points: p
            .pos
            .iter()
            .map(|q| Point3::new(q[0], q[1], q[2]))
            .collect(),
    };
    let pbf = rdkit_pbf(mol, &coords3).map(|d| d.value).unwrap_or(0.0);
    let dd = if pbf < 1e-5 { 2.0 } else { 3.0 };
    let mut hic = 0.0;
    for i in 0..n {
        let hii = h[i * n + i];
        hic -= hii / dd * (hii / dd).ln() / 2f64.ln();
    }
    head[2] = round3(hic);
    let mut hgm = 1.0;
    for i in 0..n {
        hgm *= h[i * n + i];
    }
    head[3] = round3(100.0 * hgm.powf(1.0 / n as f64));
    // RCON, RARS, REIG
    let row_sums: Vec<f64> = (0..n).map(|i| r[i * n..(i + 1) * n].iter().sum()).collect();
    let rars = row_sums.iter().sum::<f64>() / n as f64;
    let (r_evals, _) = sym_eigen(r.to_vec(), n);
    let reig = r_evals.iter().fold(0.0f64, |m, v| m.max(v.abs()));
    let mut rcon = 0.0;
    for i in 0..n.saturating_sub(1) {
        for j in (i + 1)..n {
            if p.adj[i * n + j] {
                rcon += (row_sums[i] * row_sums[j]).sqrt();
            }
        }
    }
    head[4] = round3(rcon);
    head[5] = round3(rars);
    head[6] = round3(reig);

    head
}

fn getaway_accumulate(p: &Prepared, h: &[f64], r: &[f64], w: &[f64], far: &[f64]) -> GetawayAcc {
    let n = p.n;
    let mut acc = GetawayAcc::default();
    // i == 0: diagonal of H.
    for j in 0..n {
        let hjj = h[j * n + j];
        if hjj > 0.0 {
            acc.hats_k[0] += w[j] * hjj * w[j] * hjj;
            acc.h_k[0] += w[j] * hjj * w[j];
        }
    }
    for lag in 1..9 {
        let lagf = lag as f64;
        let (mut hats, mut h0, mut r0, mut rmax) = (0.0, 0.0, 0.0, 0.0f64);
        for j in 0..n.saturating_sub(1) {
            for k in (j + 1)..n {
                if p.topo[j * n + k] == lagf {
                    hats += w[j] * h[j * n + j] * w[k] * h[k * n + k];
                    if h[j * n + k] > 0.0 {
                        h0 += w[j] * h[j * n + k] * w[k];
                    }
                    let t = w[j] * r[j * n + k] * w[k];
                    r0 += t;
                    if t > rmax {
                        rmax = t;
                    }
                }
            }
        }
        acc.hats_k[lag] = hats;
        acc.h_k[lag] = h0;
        acc.r_k[lag - 1] = r0;
        acc.r_p[lag - 1] = rmax;
    }
    for &d in far {
        for j in 0..n.saturating_sub(1) {
            for k in (j + 1)..n {
                if p.topo[j * n + k] == d {
                    acc.hats_t += 2.0 * (w[j] * h[j * n + j] * w[k] * h[k * n + k]);
                    if h[j * n + k] > 0.0 {
                        acc.h0_t += 2.0 * (w[j] * h[j * n + k] * w[k]);
                    }
                    acc.r0_t += 2.0 * (w[j] * r[j * n + k] * w[k]);
                }
            }
        }
    }
    acc
}

fn getaway_core(
    mol: &Molecule,
    p: &Prepared,
    weights: &[&[f64]],
    precision: usize,
) -> (Vec<f64>, Vec<GetawayAcc>) {
    let (h, r) = getaway_leverage(p);
    let head = getaway_head(mol, p, &h, &r, precision);
    // Distinct topological distances >= 9 that occur (RDKit iterates every
    // integer up to the maximum; absent distances contribute nothing).
    let mut far: Vec<f64> = p.topo.iter().copied().filter(|&d| d >= 9.0).collect();
    far.sort_by(f64::total_cmp);
    far.dedup();

    let accs = weights
        .iter()
        .map(|w| getaway_accumulate(p, &h, &r, w, &far))
        .collect();
    (head, accs)
}

impl GetawayAcc {
    /// H0..H8, HT, HATS0..HATS8, HATST
    fn h_block(&self) -> Vec<f64> {
        let mut out = Vec::with_capacity(20);
        let mut ht = self.h_k[0] + self.h0_t;
        let mut hatst = self.hats_k[0] + self.hats_t;
        for ii in 1..9 {
            ht += 2.0 * self.h_k[ii];
            hatst += 2.0 * self.hats_k[ii];
        }
        out.extend(self.h_k.iter().map(|&v| round3(v)));
        out.push(round3(ht));
        out.extend(self.hats_k.iter().map(|&v| round3(v)));
        out.push(round3(hatst));
        out
    }

    /// R1..R8, RT, R1+..R8+, RT+
    fn r_block(&self) -> Vec<f64> {
        let mut out = Vec::with_capacity(18);
        let mut rt = 0.0;
        for v in &self.r_k {
            rt += 2.0 * v;
        }
        let rtm = self
            .r_p
            .iter()
            .fold(0.0f64, |m, &v| if v > m { v } else { m });
        out.extend(self.r_k.iter().map(|&v| round3(v)));
        out.push(round3(rt + self.r0_t));
        out.extend(self.r_p.iter().map(|&v| round3(v)));
        out.push(round3(rtm));
        out
    }
}

/// RDKit `CalcGETAWAY(mol, precision=2)`: 273 values (ITH..RTs+).
pub fn rdkit_getaway(
    mol: &Molecule,
    coords: &[[f64; 3]],
    precision: usize,
) -> Result<Vec<f64>, Rdkit3dDescriptorError> {
    let p = Prepared::new(mol, coords)?;
    let ws = p.standard_weights(mol);
    let refs: Vec<&[f64]> = ws.iter().map(Vec::as_slice).collect();
    let (head, accs) = getaway_core(mol, &p, &refs, precision);
    let mut out = Vec::with_capacity(273);
    out.extend_from_slice(&head[..4]);
    for a in &accs {
        out.extend(a.h_block());
    }
    out.extend_from_slice(&head[4..7]);
    for a in &accs {
        out.extend(a.r_block());
    }
    Ok(out)
}

/// RDKit `CalcGETAWAY(mol, precision, CustomAtomProperty=...)`: 45 values.
pub fn rdkit_getaway_custom(
    mol: &Molecule,
    coords: &[[f64; 3]],
    precision: usize,
    weights: &[f64],
) -> Result<Vec<f64>, Rdkit3dDescriptorError> {
    let p = Prepared::new(mol, coords)?;
    checked_weights(p.n, weights)?;
    let (head, accs) = getaway_core(mol, &p, &[weights], precision);
    let mut out = Vec::with_capacity(45);
    out.extend_from_slice(&head[..4]);
    out.extend(accs[0].h_block());
    out.extend_from_slice(&head[4..7]);
    out.extend(accs[0].r_block());
    Ok(out)
}

// ---------------------------------------------------------------------------
// Coulomb matrix
// ---------------------------------------------------------------------------

/// RDKit `CalcCoulombMat`: `0.5 Z^2.4` on the diagonal, `Zi Zj / r_ij` off it.
pub fn rdkit_coulomb_matrix(
    mol: &Molecule,
    coords: &[[f64; 3]],
) -> Result<Vec<Vec<f64>>, Rdkit3dDescriptorError> {
    let n = mol.atom_count();
    if n == 0 {
        return Err(Rdkit3dDescriptorError::ZeroAtoms);
    }
    if coords.len() != n {
        return Err(Rdkit3dDescriptorError::LengthMismatch {
            atoms: n,
            rows: coords.len(),
        });
    }
    if let Some(i) = coords.iter().position(|p| !p.iter().all(|v| v.is_finite())) {
        return Err(Rdkit3dDescriptorError::NonFiniteCoordinate { atom_index: i });
    }
    let z: Vec<f64> = (0..n)
        .map(|i| {
            let atom = mol.atom(AtomIdx(i as u32));
            // RDKit dummy atoms have atomic number 0.
            if atom.wildcard {
                0.0
            } else {
                f64::from(atom.element.atomic_number())
            }
        })
        .collect();
    let mut out = vec![vec![0.0; n]; n];
    for i in 0..n {
        out[i][i] = 0.5 * z[i].powf(2.4);
        for j in 0..i {
            let d = [
                coords[i][0] - coords[j][0],
                coords[i][1] - coords[j][1],
                coords[i][2] - coords[j][2],
            ];
            let v = z[i] * z[j] / (d[0] * d[0] + d[1] * d[1] + d[2] * d[2]).sqrt();
            out[i][j] = v;
            out[j][i] = v;
        }
    }
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn c_format_g_matches_printf() {
        assert_eq!(c_format_g(0.0, 6), "0");
        assert_eq!(c_format_g(-0.0, 6), "-0");
        assert_eq!(c_format_g(f64::NAN, 6), "nan");
        assert_eq!(c_format_g(f64::INFINITY, 6), "inf");
        assert_eq!(c_format_g(f64::NEG_INFINITY, 6), "-inf");
        assert_eq!(c_format_g(0.25, 6), "0.25");
        assert_eq!(c_format_g(0.125, 2), "0.12");
        assert_eq!(c_format_g(1.0, 6), "1");
        assert_eq!(c_format_g(1.0e-5, 6), "1e-05");
        assert_eq!(c_format_g(1234567.0, 6), "1.23457e+06");
        assert_eq!(c_format_g(0.000123, 6), "0.000123");
        assert_eq!(c_format_g(12.5, 0), "1e+01");
        assert_eq!(round_to_n_digits(0.04567, 2), 0.046);
    }

    #[test]
    fn c_atoi_and_clusters_follow_rdkit() {
        assert_eq!(c_atoi("  -42x"), -42);
        assert_eq!(c_atoi("+7"), 7);
        assert_eq!(c_atoi("e-05"), 0);
        assert_eq!(count_leading_zeros("0045"), 2);
        assert!(is_close2(0.25, 0.26));
        assert!(!is_close2(0.25, 0.28));
        assert!(is_close2(0.1, 0.11));
        assert_eq!(cluster_array2(vec![]), Vec::<f64>::new());
        assert_eq!(cluster_array2(vec![0.5]), vec![1.0]);
        assert_eq!(cluster_array2(vec![0.25, 0.5, 0.26]), vec![1.0, 2.0]);
    }

    #[test]
    fn symmetric_eigenvalues() {
        let (vals, _) = sym_eigen(vec![2.0, 1.0, 1.0, 2.0], 2);
        let mut v = vals;
        v.sort_by(f64::total_cmp);
        assert!((v[0] - 1.0).abs() < 1e-12 && (v[1] - 3.0).abs() < 1e-12);
        let (vals, _) = sym_eigen(vec![1.0, 0.0, 0.0, 1.0], 2);
        assert_eq!(vals, vec![1.0, 1.0]);
    }

    #[test]
    fn istate_weights_count_heavy_neighbors_with_any_hydrogen_representation() {
        let cases = [
            ("C=O", vec![3.0, 7.0]),
            ("[CH2]=O", vec![3.0, 7.0]),
            ("[H]C([H])=O", vec![1.0, 3.0, 1.0, 7.0]),
        ];
        for (smiles, expected) in cases {
            let molecule = chematic_smiles::parse(smiles).unwrap();
            assert_eq!(
                kier_hall_intrinsic_state_weights(&molecule),
                expected,
                "{smiles}"
            );
        }

        // I-state-weighted lag 1 for a single bond of length 1 equals
        // the product of the two intrinsic states.
        let formaldehyde = chematic_smiles::parse("C=O").unwrap();
        let coordinates = [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0]];
        let weights = kier_hall_intrinsic_state_weights(&formaldehyde);
        let corrected = rdkit_autocorr3d_custom(&formaldehyde, &coordinates, &weights).unwrap();
        let legacy = rdkit_autocorr3d(&formaldehyde, &coordinates).unwrap();
        assert_eq!(corrected[0], 21.0);
        assert_eq!(legacy[60], 7.0);
    }

    #[test]
    fn principal_quantum_number_follows_periods() {
        let got: Vec<u32> = [1, 2, 3, 10, 11, 18, 19, 36, 37, 54, 55, 86, 87, 118]
            .into_iter()
            .map(principal_quantum_number)
            .collect();
        assert_eq!(got, [1, 1, 2, 2, 3, 3, 4, 4, 5, 5, 6, 6, 7, 7]);
    }
}
