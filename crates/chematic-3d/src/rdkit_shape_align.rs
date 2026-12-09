//! RDKit-compatible Gaussian shape alignment (`rdShapeAlign`).
//!
//! Port of RDKit 2026.09.3 `External/pubchem_shape/PubChemShape.cpp` and the
//! PubChem `pubchem-align3d` code it builds (commit daefab3,
//! `shape_functions1.cpp`, `shape_functions2.cpp`, `shape_neighbor.cpp`;
//! public domain, National Center for Biotechnology Information; authors
//! Evan Bolton, Leonid Zaslavsky, Paul Thiessen).
//!
//! Heavy atoms are Gaussians with Bondi radii; with colours, pharmacophore
//! features (donor, acceptor, ring, basic, acidic; Gobbi & Poppinger SMARTS)
//! are extra Gaussians that only overlap features of the same type. Both
//! shapes go into their principal-axes frame, the fit shape is optimised from
//! 4 or 16 starting orientations by gradient steps on a quaternion and a
//! translation, and the best pose is mapped back into the reference frame.
//! Coordinates are kept in single precision where PubChem keeps them.
//!
//! Supported options are RDKit's defaults plus `useColors`, `opt_param` and
//! the iteration limits. PubChem feature annotations, atom subsets, custom
//! radii and custom features are not supported.

use std::collections::{BTreeMap, BTreeSet};

use chematic_core::Molecule;

use crate::rdkit_embed::substruct::{Target, substruct_match};
use crate::rdkit_shape_similarity::{Shape, apply, canonical_transform};

/// Why a shape could not be built or aligned.
#[derive(Debug, Clone, PartialEq)]
pub enum RdkitShapeAlignError {
    /// The molecule has no atoms.
    ZeroAtoms,
    /// A coordinate set does not have one row per atom.
    LengthMismatch { atoms: usize, rows: usize },
    /// A coordinate is NaN or infinite.
    NonFiniteCoordinate { atom_index: usize },
    /// No heavy atom to build a shape from.
    NoHeavyAtoms,
    /// RDKit has no van der Waals radius for this element.
    NoRadius {
        atom_index: usize,
        atomic_number: u8,
    },
    /// RDKit's atom model of the molecule (needed for colour features) is
    /// unavailable.
    Perception(String),
}

impl std::fmt::Display for RdkitShapeAlignError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::ZeroAtoms => write!(f, "molecule has no atoms"),
            Self::LengthMismatch { atoms, rows } => {
                write!(f, "expected {atoms} coordinate rows, got {rows}")
            }
            Self::NonFiniteCoordinate { atom_index } => {
                write!(f, "coordinate of atom {atom_index} is not finite")
            }
            Self::NoHeavyAtoms => write!(f, "molecule has no heavy atoms"),
            Self::NoRadius {
                atom_index,
                atomic_number,
            } => write!(
                f,
                "no van der Waals radius for atom {atom_index} (Z={atomic_number})"
            ),
            Self::Perception(e) => write!(f, "pharmacophore features unavailable: {e}"),
        }
    }
}

impl std::error::Error for RdkitShapeAlignError {}

/// Options for [`rdkit_shape_align`] (RDKit `AlignMol` defaults).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct RdkitShapeAlignOptions {
    /// Score pharmacophore features ("colours") too (`useColors`).
    pub use_colors: bool,
    /// Weight of shape against colour in the optimisation: 1.0 shape only,
    /// 0.0 colour only (`opt_param`).
    pub opt_param: f64,
    /// Iterations on every starting pose (`max_preiters`).
    pub max_preiters: u32,
    /// Further iterations on the poses that survive (`max_postiters`).
    pub max_postiters: u32,
}

impl Default for RdkitShapeAlignOptions {
    fn default() -> Self {
        Self {
            use_colors: true,
            opt_param: 1.0,
            max_preiters: 10,
            max_postiters: 30,
        }
    }
}

/// Result of [`rdkit_shape_align`].
#[derive(Debug, Clone, PartialEq)]
pub struct RdkitShapeAlignment {
    /// Shape Tanimoto of the aligned pose.
    pub shape_tanimoto: f64,
    /// Colour Tanimoto of the aligned pose (0 without colours).
    pub color_tanimoto: f64,
    /// The probe's coordinates moved onto the reference.
    pub coords: Vec<[f64; 3]>,
}

// ---------------------------------------------------------------- constants

const D2_CUTOFF: f64 = 4.5 * 4.5;
const PI: f64 = std::f64::consts::PI;
const P: f64 = 2.7;
const RADIUS_COLOR: f64 = 1.08265;

fn p2() -> f64 {
    P * P
}

fn kappa() -> f64 {
    let lambda = (4.0 * PI) / (3.0 * P);
    PI / lambda.powf(2.0 / 3.0)
}

/// Bondi radii used by RDKit's PubChemShape.
fn vdw_radius(z: usize) -> Option<f64> {
    Some(match z {
        1 => 1.10,
        2 => 1.40,
        3 => 1.81,
        4 => 1.53,
        5 => 1.92,
        6 => 1.70,
        7 => 1.55,
        8 => 1.52,
        9 => 1.47,
        10 => 1.54,
        11 => 2.27,
        12 => 1.73,
        13 => 1.84,
        14 => 2.10,
        15 => 1.80,
        16 => 1.80,
        17 => 1.75,
        18 => 1.88,
        19 => 2.75,
        20 => 2.31,
        31 => 1.87,
        32 => 2.11,
        33 => 1.85,
        34 => 1.90,
        35 => 1.83,
        36 => 2.02,
        37 => 3.03,
        38 => 2.49,
        49 => 1.93,
        50 => 2.17,
        51 => 2.06,
        52 => 2.06,
        53 => 1.98,
        54 => 2.16,
        55 => 3.43,
        56 => 2.68,
        81 => 1.96,
        82 => 2.02,
        83 => 2.07,
        84 => 1.97,
        85 => 2.02,
        86 => 2.20,
        87 => 3.48,
        88 => 2.83,
        _ => return None,
    })
}

/// Gobbi & Poppinger feature SMARTS, grouped by feature type 1..=5.
const PH4_PATTERNS: [&[&str]; 5] = [
    &["[$([N;!H0;v3,v4&+1]),$([O,S;H1;+0]),n&H1&+0]"],
    &[
        "[$([O,S;H1;v2;!$(*-*=[O,N,P,S])]),$([O,S;H0;v2]),$([O,S;-]),$([N;v3;!$(N-*=[O,N,P,S])]),n&H0&+0,$([o,s;+0;!$([o,s]:n);!$([o,s]:c:n)])]",
    ],
    &[
        "[r]1[r][r]1",
        "[r]1[r][r][r]1",
        "[r]1[r][r][r][r]1",
        "[r]1[r][r][r][r][r]1",
        "[r]1[r][r][r][r][r][r]1",
    ],
    &[
        "[#7;+,$([N;H2&+0][$([C,a]);!$([C,a](=O))]),$([N;H1&+0]([$([C,a]);!$([C,a](=O))])[$([C,a]);!$([C,a](=O))]),$([N;H0&+0]([C;!$(C(=O))])([C;!$(C(=O))])[C;!$(C(=O))])]",
    ],
    &["[$([C,S](=[O,S,P])-[O;H1,-1])]"],
];

// ------------------------------------------------------------ shape input

#[derive(Debug, Clone)]
struct ShapeInput {
    coord: Vec<f32>,
    alpha: Vec<f64>,
    atom_type: Vec<u32>,
    volume_idx: Vec<u32>,
    color_map: BTreeMap<u32, Vec<u32>>,
    shift: [f64; 3],
    inertial_rot: [f64; 9],
    sov: f64,
    sof: f64,
}

/// RDKit `SubstructMatch` (uniquify) of every feature pattern, in order:
/// matched atoms and feature type (1 donor, 2 acceptor, 3 ring, 4 basic,
/// 5 acidic).
#[doc(hidden)]
pub fn rdkit_shape_features(
    mol: &Molecule,
) -> Result<Vec<(Vec<usize>, u32)>, RdkitShapeAlignError> {
    features(mol)
}

fn features(mol: &Molecule) -> Result<Vec<(Vec<usize>, u32)>, RdkitShapeAlignError> {
    let view = chematic_smiles::rdkit_mol_view(mol)
        .map_err(|e| RdkitShapeAlignError::Perception(e.to_string()))?;
    let mut out = Vec::new();
    for (k, group) in PH4_PATTERNS.iter().enumerate() {
        for smarts in group.iter() {
            let q = chematic_smarts::parse_smarts(smarts).expect("feature SMARTS parse");
            // A fresh target per pattern: the recursive-query cache is keyed
            // by query address, which a dropped pattern's successor can reuse.
            let target = Target::new(&view);
            let mut seen = BTreeSet::new();
            for m in substruct_match(&target, &q) {
                let mut key = m.clone();
                key.sort_unstable();
                if seen.insert(key) {
                    out.push((m, k as u32 + 1));
                }
            }
        }
    }
    Ok(out)
}

fn check(mol: &Molecule, coords: &[[f64; 3]]) -> Result<(), RdkitShapeAlignError> {
    let n = mol.atom_count();
    if n == 0 {
        return Err(RdkitShapeAlignError::ZeroAtoms);
    }
    if coords.len() != n {
        return Err(RdkitShapeAlignError::LengthMismatch {
            atoms: n,
            rows: coords.len(),
        });
    }
    if let Some(i) = coords.iter().position(|p| !p.iter().all(|v| v.is_finite())) {
        return Err(RdkitShapeAlignError::NonFiniteCoordinate { atom_index: i });
    }
    Ok(())
}

/// The conformer moved into its principal-axes frame (`normalize`), the
/// rotation used, and the original centroid of that frame.
type Normalised = (Vec<[f64; 3]>, [f64; 9], [f64; 3]);

fn normalise(shape: &Shape<'_>, coords: &[[f64; 3]]) -> Result<Normalised, RdkitShapeAlignError> {
    let t = canonical_transform(shape).map_err(|_| RdkitShapeAlignError::NoHeavyAtoms)?;
    let conf = coords.iter().map(|p| apply(&t, p)).collect();
    let mut rot = [0.0; 9];
    for i in 0..3 {
        for j in 0..3 {
            rot[i * 3 + j] = t[i][j];
        }
    }
    let c = [t[0][3], t[1][3], t[2][3]];
    // invTrans (transposed rotation, zero translation) applied to c.
    let centroid = [
        t[0][0] * c[0] + t[1][0] * c[1] + t[2][0] * c[2] + 0.0,
        t[0][1] * c[0] + t[1][1] * c[1] + t[2][1] * c[2] + 0.0,
        t[0][2] * c[0] + t[1][2] * c[1] + t[2][2] * c[2] + 0.0,
    ];
    Ok((conf, rot, centroid))
}

/// Heavy-atom radii, their centroid and their float coordinates.
type HeavyAtoms = (Vec<f64>, [f64; 3], Vec<f32>);

/// `extractAtomRadii` + `extractAtomCoords`: heavy-atom radii, centroid and
/// (optionally centred) float coordinates.
fn heavy_atoms(
    z: &[usize],
    conf: &[[f64; 3]],
    normalize: bool,
) -> Result<HeavyAtoms, RdkitShapeAlignError> {
    let mut rad = Vec::new();
    let mut ave = [0.0f64; 3];
    let mut heavy = Vec::new();
    for (i, &zi) in z.iter().enumerate() {
        if zi <= 1 {
            continue;
        }
        for k in 0..3 {
            ave[k] += conf[i][k];
        }
        rad.push(vdw_radius(zi).ok_or(RdkitShapeAlignError::NoRadius {
            atom_index: i,
            atomic_number: zi as u8,
        })?);
        heavy.push(i);
    }
    let nsel = heavy.len() as f64;
    for a in &mut ave {
        *a /= nsel;
    }
    let mut coord = Vec::new();
    for &i in &heavy {
        for k in 0..3 {
            let v = if normalize {
                conf[i][k] - ave[k]
            } else {
                conf[i][k]
            };
            coord.push(v as f32);
        }
    }
    Ok((rad, ave, coord))
}

/// `extractFeatureCoords`: one point per feature, the mean of its atoms.
fn feature_points(
    feats: &[(Vec<usize>, u32)],
    z: &[usize],
    conf: &[[f64; 3]],
    ave: &[f64; 3],
    normalize: bool,
    coord: &mut Vec<f32>,
) -> Result<(), RdkitShapeAlignError> {
    for (atoms, _) in feats {
        let mut f = [0.0f64; 3];
        for &a in atoms {
            if z[a] <= 1 {
                return Err(RdkitShapeAlignError::Perception(
                    "feature on a hydrogen or dummy atom".into(),
                ));
            }
            for k in 0..3 {
                f[k] += conf[a][k];
            }
        }
        for k in 0..3 {
            f[k] /= atoms.len() as f64;
            if normalize {
                f[k] -= ave[k];
            }
            coord.push(f[k] as f32);
        }
    }
    Ok(())
}

/// `PrepareConformer`.
fn prepare(
    mol: &Molecule,
    coords: &[[f64; 3]],
    use_colors: bool,
    normalize: bool,
) -> Result<ShapeInput, RdkitShapeAlignError> {
    check(mol, coords)?;
    let shape = Shape::new(mol, coords).map_err(|_| RdkitShapeAlignError::ZeroAtoms)?;
    let z = shape.z.clone();
    if !z.iter().any(|&x| x > 1) {
        return Err(RdkitShapeAlignError::NoHeavyAtoms);
    }
    let feats = if use_colors {
        features(mol)?
    } else {
        Vec::new()
    };
    let (conf, inertial_rot, shift) = if normalize {
        normalise(&shape, coords)?
    } else {
        (
            coords.to_vec(),
            [1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0],
            [0.0; 3],
        )
    };
    let (mut rad, ave, mut coord) = heavy_atoms(&z, &conf, normalize)?;
    let mut atom_type = vec![0u32; rad.len()];
    feature_points(&feats, &z, &conf, &ave, normalize, &mut coord)?;
    for (_, t) in &feats {
        rad.push(RADIUS_COLOR);
        atom_type.push(*t);
    }
    let kap = kappa();
    let alpha: Vec<f64> = rad
        .iter()
        .map(|&r| if r > 0.0 { kap / (r * r) } else { 0.0 })
        .collect();
    let volume_idx: Vec<u32> = (0..atom_type.len() as u32)
        .filter(|&k| atom_type[k as usize] == 0)
        .collect();
    let mut color_map: BTreeMap<u32, Vec<u32>> = BTreeMap::new();
    for (k, &t) in atom_type.iter().enumerate() {
        if t > 0 {
            color_map.entry(t).or_default().push(k as u32);
        }
    }
    let sov = overlap_and_gradient(
        None,
        &coord,
        &alpha,
        &volume_idx,
        &coord,
        &alpha,
        &volume_idx,
        None,
    );
    let sof = if feats.is_empty() {
        0.0
    } else {
        feature_overlap(&coord, &alpha, &color_map, &coord, &alpha, &color_map, None)
    };
    Ok(ShapeInput {
        coord,
        alpha,
        atom_type,
        volume_idx,
        color_map,
        shift,
        inertial_rot,
        sov,
        sof,
    })
}

// ------------------------------------------------------- overlap functions

/// PubChem's `exp` (`expApproxDouble`: (1 + x/1024)^1024).
fn exp_approx(x: f64) -> f64 {
    let mut y = 1.0 + 0.000_976_562_5 * x;
    for _ in 0..10 {
        y *= y;
    }
    y
}

fn a_ak(a1: f64, a2: f64) -> f64 {
    let sum = a1 + a2;
    if sum > 0.0 { a1 * a2 / sum } else { 0.0 }
}

fn overlap0(a1: f64, a2: f64) -> f64 {
    let sum = a1 + a2;
    let a_pi = if sum > 0.0 { PI / sum } else { 0.0 };
    p2() * a_pi * a_pi.sqrt()
}

fn transform(m: Option<&[f64; 12]>, x: f64, y: f64, z: f64) -> (f64, f64, f64) {
    match m {
        None => (x, y, z),
        Some(m) => (
            m[9] + m[0] * x + m[1] * y + m[2] * z,
            m[10] + m[3] * x + m[4] * y + m[5] * z,
            m[11] + m[6] * x + m[7] * y + m[8] * z,
        ),
    }
}

/// `ComputeOverlapAndAnalyticGradient`; returns the overlap.
#[allow(clippy::too_many_arguments)]
fn overlap_and_gradient(
    m: Option<&[f64; 12]>,
    ref_coord: &[f32],
    ref_alpha: &[f64],
    ref_idx: &[u32],
    fit_coord: &[f32],
    fit_alpha: &[f64],
    fit_idx: &[u32],
    mut g: Option<&mut [f64; 7]>,
) -> f64 {
    let mut o = 0.0;
    if let Some(g) = g.as_deref_mut() {
        *g = [0.0; 7];
    }
    for &i in fit_idx {
        let i = i as usize;
        let (x, y, z) = transform(
            m,
            f64::from(fit_coord[i * 3]),
            f64::from(fit_coord[i * 3 + 1]),
            f64::from(fit_coord[i * 3 + 2]),
        );
        for &j in ref_idx {
            let j = j as usize;
            let mut xd = f64::from(ref_coord[j * 3]) - x;
            let mut yd = f64::from(ref_coord[j * 3 + 1]) - y;
            let mut zd = f64::from(ref_coord[j * 3 + 2]) - z;
            let d2 = xd * xd + yd * yd + zd * zd;
            if d2 < D2_CUTOFF {
                let a1 = fit_alpha[i];
                let a2 = ref_alpha[j];
                let ak = a_ak(a1, a2);
                let oe = overlap0(a1, a2);
                let e = exp_approx(-d2 * ak);
                o += oe * e;
                if let Some(g) = g.as_deref_mut() {
                    let d0 = -2.0 * oe * ak;
                    xd *= d0 * e;
                    yd *= d0 * e;
                    zd *= d0 * e;
                    let (xp2, yp2, zp2) = (x + x, y + y, z + z);
                    g[0] += xd * xp2;
                    g[2] += xd * zp2;
                    g[3] -= xd * yp2;
                    g[4] += xd;
                    g[0] += yd * yp2;
                    g[1] -= yd * zp2;
                    g[3] += yd * xp2;
                    g[5] += yd;
                    g[0] += zd * zp2;
                    g[1] += zd * yp2;
                    g[2] -= zd * xp2;
                    g[6] += zd;
                }
            }
        }
    }
    o
}

/// `ComputeFeatureOverlap`.
fn feature_overlap(
    ref_coord: &[f32],
    ref_alpha: &[f64],
    ref_map: &BTreeMap<u32, Vec<u32>>,
    fit_coord: &[f32],
    fit_alpha: &[f64],
    fit_map: &BTreeMap<u32, Vec<u32>>,
    m: Option<&[f64; 12]>,
) -> f64 {
    let mut overlap = 0.0;
    for (t, ref_idx) in ref_map {
        let Some(fit_idx) = fit_map.get(t) else {
            continue;
        };
        for &i in fit_idx {
            let i = i as usize;
            let (x, y, z) = transform(
                m,
                f64::from(fit_coord[i * 3]),
                f64::from(fit_coord[i * 3 + 1]),
                f64::from(fit_coord[i * 3 + 2]),
            );
            for &j in ref_idx {
                let j = j as usize;
                let xd = x - f64::from(ref_coord[j * 3]);
                let yd = y - f64::from(ref_coord[j * 3 + 1]);
                let zd = z - f64::from(ref_coord[j * 3 + 2]);
                let d2 = xd * xd + yd * yd + zd * zd;
                if d2 < D2_CUTOFF {
                    let a1 = fit_alpha[i];
                    let a2 = ref_alpha[j];
                    let ak = a_ak(a1, a2);
                    let oe = overlap0(a1, a2);
                    overlap += oe * exp_approx(-d2 * ak);
                }
            }
        }
    }
    overlap
}

// ------------------------------------------------- quaternions and matrices

fn quat_to_matrix(q: &[f64; 7]) -> [f64; 12] {
    let (q0, q1, q2, q3) = (q[0], q[1], q[2], q[3]);
    let (sqw, sqx, sqy, sqz) = (q0 * q0, q1 * q1, q2 * q2, q3 * q3);
    let qxqy = q1 * q2;
    let qwqz = q0 * q3;
    let qxqz = q1 * q3;
    let qwqy = q0 * q2;
    let qyqz = q2 * q3;
    let qwqx = q0 * q1;
    [
        sqw + sqx - sqy - sqz,
        2.0 * (qxqy - qwqz),
        2.0 * (qxqz + qwqy),
        2.0 * (qxqy + qwqz),
        sqw - sqx + sqy - sqz,
        2.0 * (qyqz - qwqx),
        2.0 * (qxqz - qwqy),
        2.0 * (qyqz + qwqx),
        sqw - sqx - sqy + sqz,
        q[4],
        q[5],
        q[6],
    ]
}

fn combine(t1: &[f64; 12], t2: &[f64; 12]) -> [f64; 12] {
    [
        t1[0] * t2[0] + t1[1] * t2[3] + t1[2] * t2[6],
        t1[0] * t2[1] + t1[1] * t2[4] + t1[2] * t2[7],
        t1[0] * t2[2] + t1[1] * t2[5] + t1[2] * t2[8],
        t1[3] * t2[0] + t1[4] * t2[3] + t1[5] * t2[6],
        t1[3] * t2[1] + t1[4] * t2[4] + t1[5] * t2[7],
        t1[3] * t2[2] + t1[4] * t2[5] + t1[5] * t2[8],
        t1[6] * t2[0] + t1[7] * t2[3] + t1[8] * t2[6],
        t1[6] * t2[1] + t1[7] * t2[4] + t1[8] * t2[7],
        t1[6] * t2[2] + t1[7] * t2[5] + t1[8] * t2[8],
        t1[0] * t2[9] + t1[1] * t2[10] + t1[2] * t2[11] + t1[9],
        t1[3] * t2[9] + t1[4] * t2[10] + t1[5] * t2[11] + t1[10],
        t1[6] * t2[9] + t1[7] * t2[10] + t1[8] * t2[11] + t1[11],
    ]
}

fn matrix_to_quat(m: &[f64; 12]) -> [f64; 7] {
    let trace = 1.0 + m[0] + m[4] + m[8];
    let (qw, qx, qy, qz);
    if trace > 0.00001 {
        let s = 2.0 * trace.sqrt();
        qw = 0.25 * s;
        let si = 1.0 / s;
        qx = (m[7] - m[5]) * si;
        qy = (m[2] - m[6]) * si;
        qz = (m[3] - m[1]) * si;
    } else if m[0] > m[4] && m[0] > m[8] {
        let s = 2.0 * (1.0 + m[0] - m[4] - m[8]).sqrt();
        let si = 1.0 / s;
        qw = (m[7] - m[5]) * si;
        qx = 0.25 * s;
        qy = (m[3] + m[1]) * si;
        qz = (m[2] + m[6]) * si;
    } else if m[4] > m[8] {
        let s = 2.0 * (1.0 + m[4] - m[0] - m[8]).sqrt();
        let si = 1.0 / s;
        qw = (m[2] - m[6]) * si;
        qx = (m[3] + m[1]) * si;
        qy = 0.25 * s;
        qz = (m[7] + m[5]) * si;
    } else {
        let s = 2.0 * (1.0 + m[8] - m[0] - m[4]).sqrt();
        let si = 1.0 / s;
        qw = (m[3] - m[1]) * si;
        qx = (m[2] + m[6]) * si;
        qy = (m[7] + m[5]) * si;
        qz = 0.25 * s;
    }
    let s = 1.0 / (qw * qw + qx * qx + qy * qy + qz * qz).sqrt();
    [qw * s, qx * s, qy * s, qz * s, m[9], m[10], m[11]]
}

/// Eigenvalues of the steric inertia tensor (`VStericFrameRotation`), as
/// floats.
fn steric_eigenvalues(coord: &[f32], n: usize) -> [f32; 3] {
    let mut it = [[0.0f64; 3]; 3];
    for i in 0..n {
        let (sx, sy, sz) = (
            f64::from(coord[i * 3]),
            f64::from(coord[i * 3 + 1]),
            f64::from(coord[i * 3 + 2]),
        );
        let (xx, yy, zz) = (sx * sx, sy * sy, sz * sz);
        if i == 0 {
            it[0][0] = yy + zz;
            it[1][1] = xx + zz;
            it[2][2] = xx + yy;
            it[0][1] = sx * sy;
            it[0][2] = sx * sz;
            it[1][2] = sy * sz;
        } else {
            it[0][0] += yy + zz;
            it[1][1] += xx + zz;
            it[2][2] += xx + yy;
            it[0][1] += sx * sy;
            it[0][2] += sx * sz;
            it[1][2] += sy * sz;
        }
    }
    let mut e = [it[0][0], it[1][1], it[2][2]];
    let conv = 0.000001;
    let thresh_val = 1.0 / (5.0 * 3.0 * 3.0);
    if n > 1 {
        let mut iter = 0u32;
        while iter < 50 {
            iter += 1;
            let sum = it[0][1].abs() + it[0][2].abs() + it[1][2].abs();
            if sum < conv {
                break;
            }
            let thresh = if 4 > iter { sum * thresh_val } else { 0.0 };
            for p in 0..2 {
                for q in (p + 1)..3 {
                    let g = 100.0 * it[p][q].abs();
                    if 4 < iter && g < conv {
                        it[p][q] = 0.0;
                    } else if thresh < it[p][q].abs() {
                        let t = if g < conv {
                            it[p][q] / (e[q] - e[p])
                        } else {
                            let theta = (e[q] - e[p]) / (2.0 * it[p][q]);
                            if 0.0 > theta {
                                -1.0 / ((1.0 + theta * theta).sqrt() - theta)
                            } else {
                                1.0 / ((1.0 + theta * theta).sqrt() + theta)
                            }
                        };
                        let c = 1.0 / (1.0 + t * t).sqrt();
                        let s = t * c;
                        let tau = s / (1.0 + c);
                        let tz = t * it[p][q];
                        it[p][q] = 0.0;
                        for r in 0..p {
                            let (g, h) = (it[r][p], it[r][q]);
                            it[r][p] = g - s * (h + g * tau);
                            it[r][q] = h + s * (g - h * tau);
                        }
                        for r in (p + 1)..q {
                            let (g, h) = (it[p][r], it[r][q]);
                            it[p][r] = g - s * (h + g * tau);
                            it[r][q] = h + s * (g - h * tau);
                        }
                        for r in (q + 1)..3 {
                            let (g, h) = (it[p][r], it[q][r]);
                            it[p][r] = g - s * (h + g * tau);
                            it[q][r] = h + s * (g - h * tau);
                        }
                        e[p] -= tz;
                        e[q] += tz;
                    }
                }
            }
        }
        if e[0] - e[1] > 0.0001 {
            e.swap(0, 1);
        }
        if e[1] - e[2] > 0.0001 {
            e.swap(1, 2);
            if e[0] - e[1] > 0.0001 {
                e.swap(0, 1);
            }
        }
    }
    [e[0] as f32, e[1] as f32, e[2] as f32]
}

/// `CalculateQrat`.
fn qrat(ev: [f32; 3], threshold: f32) -> u32 {
    let mut d = [
        ev[1] + ev[2] - ev[0],
        ev[0] + ev[2] - ev[1],
        ev[0] + ev[1] - ev[2],
    ];
    d.sort_by(|a, b| b.partial_cmp(a).unwrap_or(std::cmp::Ordering::Equal));
    if d[1] > 0.0 {
        u32::from(threshold < d[1] / d[0]) + u32::from(threshold < d[2] / d[1])
    } else {
        1000
    }
}

// PubChem's rounded value, not FRAC_1_SQRT_2: the poses depend on it.
#[allow(clippy::approx_constant)]
const QMVAL: f64 = 0.707106781187;
const QROT1: f64 = 0.977659114061;
const QROT: f64 = 0.210196709523;
const DROT1: f64 = 0.911634686611;
const DROT2: f64 = 0.411001457621;

const QMATRIX: [[f64; 7]; 16] = [
    [1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0],
    [0.0, 1.0, 0.0, 0.0, 0.0, 0.0, 0.0],
    [0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0],
    [0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 0.0],
    [QMVAL, -QMVAL, 0.0, 0.0, 0.0, 0.0, 0.0],
    [QMVAL, QMVAL, 0.0, 0.0, 0.0, 0.0, 0.0],
    [0.0, 0.0, -QMVAL, QMVAL, 0.0, 0.0, 0.0],
    [0.0, 0.0, QMVAL, QMVAL, 0.0, 0.0, 0.0],
    [QMVAL, 0.0, 0.0, -QMVAL, 0.0, 0.0, 0.0],
    [0.0, QMVAL, QMVAL, 0.0, 0.0, 0.0, 0.0],
    [QMVAL, 0.0, 0.0, QMVAL, 0.0, 0.0, 0.0],
    [0.0, -QMVAL, QMVAL, 0.0, 0.0, 0.0, 0.0],
    [QMVAL, 0.0, QMVAL, 0.0, 0.0, 0.0, 0.0],
    [0.0, QMVAL, 0.0, QMVAL, 0.0, 0.0, 0.0],
    [0.0, -QMVAL, 0.0, QMVAL, 0.0, 0.0, 0.0],
    [QMVAL, 0.0, -QMVAL, 0.0, 0.0, 0.0, 0.0],
];

const MATRIX: [[f64; 12]; 16] = [
    [1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0],
    [1.0, 0.0, 0.0, 0.0, -1.0, 0.0, 0.0, 0.0, -1.0, 0.0, 0.0, 0.0],
    [-1.0, 0.0, 0.0, 0.0, -1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0],
    [-1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, -1.0, 0.0, 0.0, 0.0],
    [1.0, 0.0, 0.0, 0.0, 0.0, 1.0, 0.0, -1.0, 0.0, 0.0, 0.0, 0.0],
    [1.0, 0.0, 0.0, 0.0, 0.0, -1.0, 0.0, 1.0, 0.0, 0.0, 0.0, 0.0],
    [
        -1.0, 0.0, 0.0, 0.0, 0.0, -1.0, 0.0, -1.0, 0.0, 0.0, 0.0, 0.0,
    ],
    [-1.0, 0.0, 0.0, 0.0, 0.0, 1.0, 0.0, 1.0, 0.0, 0.0, 0.0, 0.0],
    [0.0, 1.0, 0.0, -1.0, 0.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0],
    [0.0, 1.0, 0.0, 1.0, 0.0, 0.0, 0.0, 0.0, -1.0, 0.0, 0.0, 0.0],
    [0.0, -1.0, 0.0, 1.0, 0.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0],
    [
        0.0, -1.0, 0.0, -1.0, 0.0, 0.0, 0.0, 0.0, -1.0, 0.0, 0.0, 0.0,
    ],
    [0.0, 0.0, 1.0, 0.0, 1.0, 0.0, -1.0, 0.0, 0.0, 0.0, 0.0, 0.0],
    [0.0, 0.0, 1.0, 0.0, -1.0, 0.0, 1.0, 0.0, 0.0, 0.0, 0.0, 0.0],
    [
        0.0, 0.0, -1.0, 0.0, -1.0, 0.0, -1.0, 0.0, 0.0, 0.0, 0.0, 0.0,
    ],
    [0.0, 0.0, -1.0, 0.0, 1.0, 0.0, 1.0, 0.0, 0.0, 0.0, 0.0, 0.0],
];

const PQMATRIX: [[[f64; 7]; 7]; 4] = [
    [
        [1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0],
        [QROT1, QROT, 0.0, 0.0, 0.0, 0.0, 0.0],
        [QROT1, -QROT, 0.0, 0.0, 0.0, 0.0, 0.0],
        [QROT1, 0.0, QROT, 0.0, 0.0, 0.0, 0.0],
        [QROT1, 0.0, -QROT, 0.0, 0.0, 0.0, 0.0],
        [QROT1, 0.0, 0.0, QROT, 0.0, 0.0, 0.0],
        [QROT1, 0.0, 0.0, -QROT, 0.0, 0.0, 0.0],
    ],
    [
        [0.0, 1.0, 0.0, 0.0, 0.0, 0.0, 0.0],
        [QROT, QROT1, 0.0, 0.0, 0.0, 0.0, 0.0],
        [QROT, -QROT1, 0.0, 0.0, 0.0, 0.0, 0.0],
        [0.0, QROT1, QROT, 0.0, 0.0, 0.0, 0.0],
        [0.0, QROT1, -QROT, 0.0, 0.0, 0.0, 0.0],
        [0.0, QROT1, 0.0, QROT, 0.0, 0.0, 0.0],
        [0.0, QROT1, 0.0, -QROT, 0.0, 0.0, 0.0],
    ],
    [
        [0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0],
        [QROT, 0.0, 0.0, QROT1, 0.0, 0.0, 0.0],
        [QROT, 0.0, 0.0, -QROT1, 0.0, 0.0, 0.0],
        [0.0, QROT, 0.0, QROT1, 0.0, 0.0, 0.0],
        [0.0, -QROT, 0.0, QROT1, 0.0, 0.0, 0.0],
        [0.0, 0.0, QROT, QROT1, 0.0, 0.0, 0.0],
        [0.0, 0.0, -QROT, QROT1, 0.0, 0.0, 0.0],
    ],
    [
        [0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 0.0],
        [QROT, 0.0, QROT1, 0.0, 0.0, 0.0, 0.0],
        [QROT, 0.0, -QROT1, 0.0, 0.0, 0.0, 0.0],
        [0.0, QROT, QROT1, 0.0, 0.0, 0.0, 0.0],
        [0.0, -QROT, QROT1, 0.0, 0.0, 0.0, 0.0],
        [0.0, 0.0, QROT1, QROT, 0.0, 0.0, 0.0],
        [0.0, 0.0, QROT1, -QROT, 0.0, 0.0, 0.0],
    ],
];

const PMATRIX: [[[f64; 12]; 7]; 4] = [
    [
        [1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0],
        [
            1.0, 0.0, 0.0, 0.0, DROT1, -DROT2, 0.0, DROT2, DROT1, 0.0, 0.0, 0.0,
        ],
        [
            1.0, 0.0, 0.0, 0.0, DROT1, DROT2, 0.0, -DROT2, DROT1, 0.0, 0.0, 0.0,
        ],
        [
            DROT1, 0.0, DROT2, 0.0, 1.0, 0.0, -DROT2, 0.0, DROT1, 0.0, 0.0, 0.0,
        ],
        [
            DROT1, 0.0, -DROT2, 0.0, 1.0, 0.0, DROT2, 0.0, DROT1, 0.0, 0.0, 0.0,
        ],
        [
            DROT1, -DROT2, 0.0, DROT2, DROT1, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0,
        ],
        [
            DROT1, DROT2, 0.0, -DROT2, DROT1, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0,
        ],
    ],
    [
        [1.0, 0.0, 0.0, 0.0, -1.0, 0.0, 0.0, 0.0, -1.0, 0.0, 0.0, 0.0],
        [
            1.0, 0.0, 0.0, 0.0, -DROT1, -DROT2, 0.0, DROT2, -DROT1, 0.0, 0.0, 0.0,
        ],
        [
            1.0, 0.0, 0.0, 0.0, -DROT1, DROT2, 0.0, -DROT2, -DROT1, 0.0, 0.0, 0.0,
        ],
        [
            DROT1, DROT2, 0.0, DROT2, -DROT1, 0.0, 0.0, 0.0, -1.0, 0.0, 0.0, 0.0,
        ],
        [
            DROT1, -DROT2, 0.0, -DROT2, -DROT1, 0.0, 0.0, 0.0, -1.0, 0.0, 0.0, 0.0,
        ],
        [
            DROT1, 0.0, DROT2, 0.0, -1.0, 0.0, DROT2, 0.0, -DROT1, 0.0, 0.0, 0.0,
        ],
        [
            DROT1, 0.0, -DROT2, 0.0, -1.0, 0.0, -DROT2, 0.0, -DROT1, 0.0, 0.0, 0.0,
        ],
    ],
    [
        [-1.0, 0.0, 0.0, 0.0, -1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0],
        [
            -DROT1, -DROT2, 0.0, DROT2, -DROT1, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0,
        ],
        [
            -DROT1, DROT2, 0.0, -DROT2, -DROT1, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0,
        ],
        [
            -DROT1, 0.0, DROT2, 0.0, -1.0, 0.0, DROT2, 0.0, DROT1, 0.0, 0.0, 0.0,
        ],
        [
            -DROT1, 0.0, -DROT2, 0.0, -1.0, 0.0, -DROT2, 0.0, DROT1, 0.0, 0.0, 0.0,
        ],
        [
            -1.0, 0.0, 0.0, 0.0, -DROT1, DROT2, 0.0, DROT2, DROT1, 0.0, 0.0, 0.0,
        ],
        [
            -1.0, 0.0, 0.0, 0.0, -DROT1, -DROT2, 0.0, -DROT2, DROT1, 0.0, 0.0, 0.0,
        ],
    ],
    [
        [-1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, -1.0, 0.0, 0.0, 0.0],
        [
            -DROT1, 0.0, DROT2, 0.0, 1.0, 0.0, -DROT2, 0.0, -DROT1, 0.0, 0.0, 0.0,
        ],
        [
            -DROT1, 0.0, -DROT2, 0.0, 1.0, 0.0, DROT2, 0.0, -DROT1, 0.0, 0.0, 0.0,
        ],
        [
            -DROT1, DROT2, 0.0, DROT2, DROT1, 0.0, 0.0, 0.0, -1.0, 0.0, 0.0, 0.0,
        ],
        [
            -DROT1, -DROT2, 0.0, -DROT2, DROT1, 0.0, 0.0, 0.0, -1.0, 0.0, 0.0, 0.0,
        ],
        [
            -1.0, 0.0, 0.0, 0.0, DROT1, DROT2, 0.0, DROT2, -DROT1, 0.0, 0.0, 0.0,
        ],
        [
            -1.0, 0.0, 0.0, 0.0, DROT1, -DROT2, 0.0, -DROT2, -DROT1, 0.0, 0.0, 0.0,
        ],
    ],
];

// ------------------------------------------------------------ optimisation

struct Pair<'a> {
    r: &'a ShapeInput,
    f: &'a ShapeInput,
    rmap: BTreeMap<u32, Vec<u32>>,
    fmap: BTreeMap<u32, Vec<u32>>,
    consider_color: bool,
    opt_param: f64,
}

impl Pair<'_> {
    fn volume(&self, m: &[f64; 12], g: Option<&mut [f64; 7]>) -> f64 {
        overlap_and_gradient(
            Some(m),
            &self.r.coord,
            &self.r.alpha,
            &self.r.volume_idx,
            &self.f.coord,
            &self.f.alpha,
            &self.f.volume_idx,
            g,
        )
    }

    fn color(&self, m: &[f64; 12]) -> f64 {
        feature_overlap(
            &self.r.coord,
            &self.r.alpha,
            &self.rmap,
            &self.f.coord,
            &self.f.alpha,
            &self.fmap,
            Some(m),
        )
    }
}

/// One component of the step update shared by the first step of an
/// iteration (`qom`) and the line search (`qc`).
fn bracket_step(cur: f64, old_q: f64, g: f64, old_g: f64, size: f64) -> f64 {
    let mut step = ((cur * old_g.abs()) + (old_q * g.abs())) / (old_g.abs() + g.abs()) - cur;
    let new_step = size * g;
    if step.abs() > new_step.abs() {
        step *= (new_step / step).abs();
    }
    step
}

const MAX_Q: f64 = 0.075;
const MAX_T: f64 = 0.500;
const MIN_Q: f64 = 0.0002;
const MIN_T: f64 = 0.0020;
const MIN_VOL: f64 = 0.0020;

/// Optimisation state of one starting pose.
#[derive(Clone, Copy)]
struct Pose {
    qom: [f64; 7],
    old_q: [f64; 7],
    old_g: [f64; 7],
    qs: f64,
    ts: f64,
    st_tot: f64,
    allowed: bool,
    fcomb_best: f64,
}

/// Clamp the translation and rotation parts of a step to PubChem's maxima;
/// returns their largest magnitudes before clamping.
fn clamp_step(step: &mut [f64; 7]) -> (f64, f64) {
    let mt = step[4].abs().max(step[5].abs()).max(step[6].abs());
    if mt > MAX_T {
        let sf = MAX_T / mt;
        for v in &mut step[4..7] {
            if v.abs() > MAX_T {
                *v *= sf;
            }
        }
    }
    let mq = step[1].abs().max(step[2].abs()).max(step[3].abs());
    if mq > MAX_Q {
        let sf = MAX_Q / mq;
        for v in &mut step[1..4] {
            if v.abs() > MAX_Q {
                *v *= sf;
            }
        }
    }
    (mq, mt)
}

/// The next line-search step after a step that did not improve the overlap
/// (PubChem uses the quaternion step size for every component here).
fn refine_step(step: &mut [f64; 7], qc: &[f64; 7], pose: &Pose, g: &[f64; 7]) {
    let (old_q, old_g, size) = (&pose.old_q, &pose.old_g, pose.qs);
    for k in 1..7 {
        let (lim, cap, small) = if k < 4 {
            (0.1, 0.001, 0.0005)
        } else {
            (0.5, 0.01, 0.005)
        };
        if g[k].is_sign_negative() != old_g[k].is_sign_negative() {
            step[k] = bracket_step(qc[k], old_q[k], g[k], old_g[k], size);
        } else if 1.0 > g[k].abs() {
            step[k] = size * g[k];
        } else if g[k].abs() > old_g[k].abs() {
            step[k] += size * g[k];
        } else {
            let mut delta = g[k] * (step[k] / (old_g[k] - g[k]));
            if delta.abs() > (step[k] * lim).abs() && delta.abs() > cap {
                delta *= small / delta.abs();
            }
            step[k] += delta;
        }
    }
}

/// Line search from `pose.qom` along `step`; returns whether it converged.
fn line_search(pair: &Pair<'_>, pose: &mut Pose, step: &mut [f64; 7], g: &mut [f64; 7]) -> bool {
    let old_overlap = pose.st_tot;
    let mut line_iter = 0u32;
    loop {
        let (mq, mt) = clamp_step(step);
        if MIN_Q > mq && MIN_T > mt {
            pose.st_tot = 0.0;
            return true;
        }
        let quat_sq = step[1] * step[1] + step[2] * step[2] + step[3] * step[3];
        step[0] = (1.0 - quat_sq).sqrt();
        let mc = combine(&quat_to_matrix(step), &quat_to_matrix(&pose.qom));
        let qc = matrix_to_quat(&mc);
        pose.st_tot = pair.volume(&mc, Some(g));
        if pose.st_tot > old_overlap {
            pose.qom = qc;
            return false;
        }
        if line_iter == 2 {
            pose.qs *= 0.1;
            pose.ts *= 0.1;
            for k in 1..7 {
                step[k] = if k < 4 { pose.qs } else { pose.ts } * pose.old_g[k];
            }
            pose.qs *= 5.0;
            pose.ts *= 5.0;
        } else if 3 < line_iter {
            pose.qom = qc;
            return true;
        } else {
            refine_step(step, &qc, pose, g);
        }
        pose.qom = pose.old_q;
        line_iter += 1;
    }
}

/// Gradient iterations `start..end` of one pose.
fn optimise_pose(pair: &Pair<'_>, pose: &mut Pose, start: u32, end: u32) {
    let mut g = pose.old_g;
    for iter in start..end {
        let mut step = [0.0f64; 7];
        for k in 1..7 {
            let size = if k < 4 { pose.qs } else { pose.ts };
            step[k] = if iter != 0 && g[k].is_sign_negative() != pose.old_g[k].is_sign_negative() {
                bracket_step(pose.qom[k], pose.old_q[k], g[k], pose.old_g[k], size)
            } else {
                size * g[k]
            };
        }
        let old_overlap = pose.st_tot;
        pose.old_q = pose.qom;
        pose.old_g = g;
        let converged = line_search(pair, pose, &mut step, &mut g);
        if converged || MIN_VOL > (pose.st_tot - old_overlap) {
            if old_overlap > pose.st_tot {
                pose.st_tot = old_overlap;
                pose.qom = pose.old_q;
            }
            break;
        }
    }
}

/// Shape, colour and combined scores of an overlap and a pose
/// (`fst`, `fct`, `fcomb`).
fn pose_score(pair: &Pair<'_>, st: f64, m: &[f64; 12]) -> (f64, f64, f64) {
    let st_sum = pair.r.sov + pair.f.sov;
    let ct_sum = pair.r.sof + pair.f.sof;
    let mut fst = 0.0;
    if st_sum > 0.0 && st_sum > st {
        fst = st / (st_sum - st);
    }
    let mut fct = 0.0;
    if pair.consider_color && ct_sum > 0.0 {
        let ct = pair.color(m);
        if ct_sum > ct {
            fct = ct / (ct_sum - ct);
        }
    }
    let comb = if pair.consider_color {
        pair.opt_param * (fst - fct) + fct
    } else {
        fst
    };
    (fst, fct, comb)
}

/// Starting poses: the 16 axis permutations, or for shapes PubChem calls
/// symmetric, the best of 7 small rotations around each of 4 sign flips.
fn starting_poses(pair: &Pair<'_>) -> Vec<([f64; 7], [f64; 12])> {
    let thr = 0.7225f32;
    let rq = qrat(steric_eigenvalues(&pair.r.coord, pair.r.alpha.len()), thr);
    let fq = qrat(steric_eigenvalues(&pair.f.coord, pair.f.alpha.len()), thr);
    if rq > 0 || fq > 0 {
        return (0..16).map(|p| (QMATRIX[p], MATRIX[p])).collect();
    }
    (0..4)
        .map(|p| {
            let mut m_loc = 0;
            let mut best = -1.0f64;
            for k in 0..7 {
                let mut g = [0.0; 7];
                let st = pair.volume(&PMATRIX[p][k], Some(&mut g));
                let (_, _, comb) = pose_score(pair, st, &quat_to_matrix(&PQMATRIX[p][k]));
                if comb > best {
                    m_loc = k;
                    best = comb;
                }
            }
            (PQMATRIX[p][m_loc], PMATRIX[p][m_loc])
        })
        .collect()
}

/// `Neighbor_Conformers`; returns (matrix as floats, shape score, colour score).
fn neighbor_conformers(
    pair: &Pair<'_>,
    max_preiters: u32,
    max_postiters: u32,
) -> ([f32; 12], f64, f64) {
    let mut poses: Vec<Pose> = starting_poses(pair)
        .into_iter()
        .map(|(q, m)| {
            let mut g = [0.0; 7];
            let st_tot = pair.volume(&m, Some(&mut g));
            Pose {
                qom: q,
                old_q: [0.0; 7],
                old_g: g,
                qs: -0.0010,
                ts: -0.0100,
                st_tot,
                allowed: true,
                fcomb_best: 0.0,
            }
        })
        .collect();
    let (mut nbr_st, mut nbr_ct) = (0.0, 0.0);
    let (mut prelim, mut nbr_comb) = (0.0f64, 0.0f64);
    let mut best_qom = [1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0];
    for icycle in 0..2 {
        for pose in &mut poses {
            if icycle == 1 && pose.fcomb_best <= 0.7 * prelim {
                pose.allowed = false;
            }
            if !pose.allowed {
                continue;
            }
            if icycle == 0 {
                optimise_pose(pair, pose, 0, max_preiters);
            } else {
                optimise_pose(pair, pose, max_preiters, max_preiters + max_postiters);
            }
            let (fst, fct, comb) = pose_score(pair, pose.st_tot, &quat_to_matrix(&pose.qom));
            if pose.fcomb_best < comb {
                pose.fcomb_best = comb;
            }
            if icycle == 0 {
                if prelim < comb {
                    prelim = comb;
                }
            } else if nbr_comb < comb {
                best_qom = pose.qom;
                nbr_st = fst;
                nbr_ct = fct;
                nbr_comb = comb;
            }
        }
    }
    let m = quat_to_matrix(&best_qom);
    let mut out = [0.0f32; 12];
    for k in 0..12 {
        out[k] = m[k] as f32;
    }
    (out, nbr_st, nbr_ct)
}

fn joint_maps(
    a: &ShapeInput,
    b: &ShapeInput,
) -> (BTreeMap<u32, Vec<u32>>, BTreeMap<u32, Vec<u32>>) {
    let ra: BTreeSet<u32> = a.atom_type.iter().copied().filter(|&t| t > 0).collect();
    let joint: BTreeSet<u32> = b
        .atom_type
        .iter()
        .copied()
        .filter(|&t| t > 0 && ra.contains(&t))
        .collect();
    let restrict = |m: &BTreeMap<u32, Vec<u32>>| {
        m.iter()
            .filter(|(t, _)| joint.contains(t))
            .map(|(t, v)| (*t, v.clone()))
            .collect::<BTreeMap<_, _>>()
    };
    (restrict(&a.color_map), restrict(&b.color_map))
}

type Mat4 = [[f64; 4]; 4];

fn mat4_mul(a: &Mat4, b: &Mat4) -> Mat4 {
    let mut c = [[0.0; 4]; 4];
    for i in 0..4 {
        for j in 0..4 {
            let mut s = 0.0;
            for k in 0..4 {
                s += a[i][k] * b[k][j];
            }
            c[i][j] = s;
        }
    }
    c
}

/// RDKit `rdShapeAlign.AlignMol(ref, probe)`: aligns the probe onto the
/// reference and returns both Tanimoto scores and the moved probe
/// coordinates. Coordinates are one row per atom; hydrogens are ignored by
/// the shape but moved with the molecule.
pub fn rdkit_shape_align(
    ref_mol: &Molecule,
    ref_coords: &[[f64; 3]],
    probe: &Molecule,
    probe_coords: &[[f64; 3]],
    opts: &RdkitShapeAlignOptions,
) -> Result<RdkitShapeAlignment, RdkitShapeAlignError> {
    let r = prepare(ref_mol, ref_coords, opts.use_colors, true)?;
    let f = prepare(probe, probe_coords, opts.use_colors, true)?;
    let (rmap, fmap) = joint_maps(&r, &f);
    let pair = Pair {
        r: &r,
        f: &f,
        consider_color: !rmap.is_empty(),
        opt_param: opts.opt_param,
        rmap,
        fmap,
    };
    let (matrix, st, ct) = neighbor_conformers(&pair, opts.max_preiters, opts.max_postiters);
    // TransformConformer with the reference's shift and inverse rotation.
    let ident = || {
        let mut m = [[0.0; 4]; 4];
        for (i, row) in m.iter_mut().enumerate() {
            row[i] = 1.0;
        }
        m
    };
    let mut t0 = ident();
    t0[0][3] = f.shift[0];
    t0[1][3] = f.shift[1];
    t0[2][3] = f.shift[2];
    let mut t1 = ident();
    for i in 0..3 {
        for j in 0..3 {
            t1[i][j] = f.inertial_rot[i * 3 + j];
        }
    }
    let mut t2 = ident();
    for i in 0..3 {
        for j in 0..3 {
            t2[i][j] = f64::from(matrix[i * 3 + j]);
        }
        t2[i][3] = f64::from(matrix[9 + i]);
    }
    let mut t3 = ident();
    let ir = &r.inertial_rot;
    let rot = [
        ir[0], ir[3], ir[6], ir[1], ir[4], ir[7], ir[2], ir[5], ir[8],
    ];
    for i in 0..3 {
        for j in 0..3 {
            t3[i][j] = rot[i * 3 + j];
        }
        t3[i][3] = -r.shift[i];
    }
    let fin = mat4_mul(&mat4_mul(&mat4_mul(&t3, &t2), &t1), &t0);
    let t = [fin[0], fin[1], fin[2]];
    let coords = probe_coords.iter().map(|p| apply(&t, p)).collect();
    Ok(RdkitShapeAlignment {
        shape_tanimoto: st,
        color_tanimoto: ct,
        coords,
    })
}

/// RDKit `rdShapeAlign.ScoreMol(mol1, mol2, opts1, opts2)`: shape and colour
/// Tanimoto of two molecules where they are, without moving them.
pub fn rdkit_shape_score(
    mol1: &Molecule,
    coords1: &[[f64; 3]],
    mol2: &Molecule,
    coords2: &[[f64; 3]],
    use_colors: bool,
) -> Result<(f64, f64), RdkitShapeAlignError> {
    let s1 = prepare(mol1, coords1, use_colors, false)?;
    let s2 = prepare(mol2, coords2, use_colors, false)?;
    let ov = overlap_and_gradient(
        None,
        &s1.coord,
        &s1.alpha,
        &s1.volume_idx,
        &s2.coord,
        &s2.alpha,
        &s2.volume_idx,
        None,
    );
    let shape = ov / (s1.sov + s2.sov - ov);
    let mut color = 0.0;
    if use_colors {
        let (m1, m2) = joint_maps(&s1, &s2);
        let fo = feature_overlap(&s1.coord, &s1.alpha, &m1, &s2.coord, &s2.alpha, &m2, None);
        color = fo / (s1.sof + s2.sof - fo);
    }
    Ok((shape, color))
}

#[cfg(test)]
mod tests {
    use super::*;

    fn methane_like(smiles: &str) -> (Molecule, Vec<[f64; 3]>) {
        let mol = chematic_smiles::parse(smiles).unwrap();
        let coords = (0..mol.atom_count())
            .map(|i| [i as f64 * 1.4, (i % 2) as f64 * 0.3, 0.1 * i as f64])
            .collect();
        (mol, coords)
    }

    #[test]
    fn errors_are_reported() {
        let (m, x) = methane_like("CCO");
        let opts = RdkitShapeAlignOptions::default();
        assert_eq!(
            rdkit_shape_align(&m, &x[..2], &m, &x, &opts).unwrap_err(),
            RdkitShapeAlignError::LengthMismatch { atoms: 3, rows: 2 }
        );
        let mut bad = x.clone();
        bad[1][2] = f64::NAN;
        assert_eq!(
            rdkit_shape_score(&m, &x, &m, &bad, false).unwrap_err(),
            RdkitShapeAlignError::NonFiniteCoordinate { atom_index: 1 }
        );
        let (h, hx) = methane_like("[H][H]");
        assert_eq!(
            rdkit_shape_score(&h, &hx, &m, &x, false).unwrap_err(),
            RdkitShapeAlignError::NoHeavyAtoms
        );
        let empty = chematic_core::MoleculeBuilder::new().build();
        assert_eq!(
            rdkit_shape_score(&empty, &[], &m, &x, false).unwrap_err(),
            RdkitShapeAlignError::ZeroAtoms
        );
        for e in [
            RdkitShapeAlignError::ZeroAtoms,
            RdkitShapeAlignError::LengthMismatch { atoms: 1, rows: 2 },
            RdkitShapeAlignError::NonFiniteCoordinate { atom_index: 0 },
            RdkitShapeAlignError::NoHeavyAtoms,
            RdkitShapeAlignError::NoRadius {
                atom_index: 0,
                atomic_number: 118,
            },
            RdkitShapeAlignError::Perception("x".into()),
        ] {
            assert!(!e.to_string().is_empty());
        }
    }

    #[test]
    fn self_alignment_is_perfect() {
        let (m, x) = methane_like("OCCN");
        let got = rdkit_shape_align(&m, &x, &m, &x, &RdkitShapeAlignOptions::default()).unwrap();
        assert!(
            (got.shape_tanimoto - 1.0).abs() < 1e-6,
            "{}",
            got.shape_tanimoto
        );
        assert_eq!(got.coords.len(), 4);
        let (s, c) = rdkit_shape_score(&m, &x, &m, &x, true).unwrap();
        assert!((s - 1.0).abs() < 1e-9 && (c - 1.0).abs() < 1e-9, "{s} {c}");
    }

    #[test]
    fn exp_approx_and_step_helpers() {
        assert!((exp_approx(-1.0) - (-1.0f64).exp()).abs() < 1e-3);
        let mut step = [0.0, 1.0, -1.0, 0.0, 2.0, -2.0, 0.1];
        let (mq, mt) = clamp_step(&mut step);
        assert_eq!((mq, mt), (1.0, 2.0));
        assert_eq!(step[1], MAX_Q);
        assert_eq!(step[5], -MAX_T);
        assert_eq!(bracket_step(1.0, 0.0, 1.0, -1.0, 0.0), 0.0);
    }

    #[test]
    fn bondi_radii_cover_the_rdkit_table() {
        let known: Vec<usize> = (0..=120).filter(|&z| vdw_radius(z).is_some()).collect();
        assert_eq!(known.len(), 44);
        assert_eq!(vdw_radius(1), Some(1.10));
        assert_eq!(vdw_radius(6), Some(1.70));
        assert_eq!(vdw_radius(53), Some(1.98));
        assert_eq!(vdw_radius(88), Some(2.83));
        assert_eq!(vdw_radius(21), None);
        assert!(
            known
                .iter()
                .all(|&z| (1.0..3.5).contains(&vdw_radius(z).unwrap()))
        );
    }

    #[test]
    fn pharmacophore_features_cover_all_types() {
        let mol = chematic_smiles::parse("NCc1ccccc1C(=O)O").unwrap();
        let feats = rdkit_shape_features(&mol).unwrap();
        let types: std::collections::BTreeSet<u32> = feats.iter().map(|(_, t)| *t).collect();
        assert_eq!(types, [1, 2, 3, 4, 5].into_iter().collect());
        let ring = feats.iter().find(|(_, t)| *t == 3).unwrap();
        assert_eq!(ring.0.len(), 6);
    }

    #[test]
    fn different_molecules_align_with_and_without_colours() {
        let (r, rx) = methane_like("NCc1ccccc1C(=O)O");
        let probe = chematic_smiles::parse("OCCc1ccncc1").unwrap();
        let px: Vec<[f64; 3]> = (0..probe.atom_count())
            .map(|i| {
                let t = i as f64;
                [1.2 * t.cos() * t, 0.9 * t.sin() * t, 0.35 * t - 1.0]
            })
            .collect();
        for (use_colors, opt_param) in [(true, 0.5), (false, 1.0)] {
            let opts = RdkitShapeAlignOptions {
                use_colors,
                opt_param,
                ..RdkitShapeAlignOptions::default()
            };
            let got = rdkit_shape_align(&r, &rx, &probe, &px, &opts).unwrap();
            assert!((0.0..=1.0).contains(&got.shape_tanimoto), "{got:?}");
            assert!((0.0..=1.0).contains(&got.color_tanimoto), "{got:?}");
            assert_eq!(got.coords.len(), probe.atom_count());
        }
    }
}
