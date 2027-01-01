//! RDKit's point and molecule alignment (RDKit 2026.03.1):
//! `Numerics/Alignment/AlignPoints.cpp` (quaternion fit with Jacobi
//! diagonalisation), `Geometry/Transform3D` and `GraphMol/MolAlign`
//! (`AlignMol`, `GetBestRMS`, `GetAllConformerBestRMS`,
//! `GetAllConformerBestRMSToRef`, `CalcRMS`), with RDKit's operation order so
//! results agree bit for bit.

use super::RdkitSmilesError;
use super::mol::{BondType, Mol};
use chematic_core::Molecule;

mod matches;
mod superpose;
use matches::AtomMaps;
use superpose::best_rms_internal;

const TOLERANCE: f64 = 1.0e-6;

type Point = [f64; 3];

/// `RDGeom::Transform3D`: a row-major 4x4 matrix.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Transform3D(pub [f64; 16]);

impl Transform3D {
    fn identity() -> Self {
        let mut d = [0.0; 16];
        for i in 0..4 {
            d[i * 5] = 1.0;
        }
        Self(d)
    }

    /// `TransformPoint`.
    pub fn transform_point(&self, p: Point) -> Point {
        let d = &self.0;
        [
            d[0] * p[0] + d[1] * p[1] + d[2] * p[2] + d[3],
            d[4] * p[0] + d[5] * p[1] + d[6] * p[2] + d[7],
            d[8] * p[0] + d[9] * p[1] + d[10] * p[2] + d[11],
        ]
    }

    fn set_translation(&mut self, m: Point) {
        self.0[3] = m[0];
        self.0[7] = m[1];
        self.0[11] = m[2];
        self.0[15] = 1.0;
    }

    fn set_rotation_from_quaternion(&mut self, q: [f64; 4]) {
        let q00 = q[0] * q[0];
        let q11 = q[1] * q[1];
        let q22 = q[2] * q[2];
        let q33 = q[3] * q[3];
        let sum_sq = q00 + q11 + q22 + q33;
        let q01 = 2.0 * q[0] * q[1];
        let q02 = 2.0 * q[0] * q[2];
        let q03 = 2.0 * q[0] * q[3];
        let q12 = 2.0 * q[1] * q[2];
        let q13 = 2.0 * q[1] * q[3];
        let q23 = 2.0 * q[2] * q[3];
        let d = &mut self.0;
        d[0] = (q00 + q11 - q22 - q33) / sum_sq;
        d[1] = (q12 + q03) / sum_sq;
        d[2] = (q13 - q02) / sum_sq;
        d[4] = (q12 - q03) / sum_sq;
        d[5] = (q00 - q11 + q22 - q33) / sum_sq;
        d[6] = (q23 + q01) / sum_sq;
        d[8] = (q13 + q02) / sum_sq;
        d[9] = (q23 - q01) / sum_sq;
        d[10] = (q00 - q11 - q22 + q33) / sum_sq;
    }

    fn reflect(&mut self) {
        for i in 0..3 {
            for j in 0..3 {
                self.0[i * 4 + j] *= -1.0;
            }
        }
    }

    /// The matrix as rows.
    pub fn rows(&self) -> [[f64; 4]; 4] {
        let d = &self.0;
        [
            [d[0], d[1], d[2], d[3]],
            [d[4], d[5], d[6], d[7]],
            [d[8], d[9], d[10], d[11]],
            [d[12], d[13], d[14], d[15]],
        ]
    }
}

fn length_sq(p: Point) -> f64 {
    p[0] * p[0] + p[1] * p[1] + p[2] * p[2]
}

/// `_weightedSumOfPoints`.
fn weighted_sum_of_points(points: &[Point], weights: Option<&[f64]>) -> Point {
    let mut res = [0.0; 3];
    for (i, p) in points.iter().enumerate() {
        let mut t = *p;
        if let Some(w) = weights {
            for v in &mut t {
                *v *= w[i];
            }
        }
        for k in 0..3 {
            res[k] += t[k];
        }
    }
    res
}

/// `_weightedSumOfLenSq`.
fn weighted_sum_of_len_sq(points: &[Point], weights: Option<&[f64]>) -> f64 {
    let mut res = 0.0;
    for (i, p) in points.iter().enumerate() {
        let mut l = length_sq(*p);
        if let Some(w) = weights {
            l *= w[i];
        }
        res += l;
    }
    res
}

/// `jacobi`: eigenvalues (ascending) and eigenvectors (columns) of `quad`.
fn jacobi(quad: &mut [[f64; 4]; 4], max_iter: u32) -> ([f64; 4], [[f64; 4]; 4]) {
    let mut vals = [0.0; 4];
    let mut vecs = [[0.0; 4]; 4];
    for j in 0..4 {
        for row in &mut vecs {
            row[j] = 0.0;
        }
        vecs[j][j] = 1.0;
        vals[j] = quad[j][j];
    }
    'iterate: for _ in 0..max_iter {
        let mut diag_norm = 0.0;
        let mut off_diag_norm = 0.0;
        for j in 0..4 {
            diag_norm += f64::abs(vals[j]);
            for i in 0..j {
                off_diag_norm += f64::abs(quad[i][j]);
            }
        }
        if diag_norm.abs() > 1.0e-16 && (off_diag_norm / diag_norm) <= TOLERANCE {
            break 'iterate;
        }
        for j in 1..4 {
            for i in 0..j {
                let b = quad[i][j];
                if b.abs() > 0.0 {
                    let dma = vals[j] - vals[i];
                    let t = if (dma.abs() + b.abs()) <= dma.abs() {
                        b / dma
                    } else {
                        let q = 0.5 * dma / b;
                        let t = 1.0 / (q.abs() + (1.0 + q * q).sqrt());
                        if q < 0.0 { -t } else { t }
                    };
                    let c = 1.0 / (t * t + 1.0).sqrt();
                    let s = t * c;
                    quad[i][j] = 0.0;
                    for k in 0..i {
                        let atemp = c * quad[k][i] - s * quad[k][j];
                        quad[k][j] = s * quad[k][i] + c * quad[k][j];
                        quad[k][i] = atemp;
                    }
                    for k in i + 1..j {
                        let atemp = c * quad[i][k] - s * quad[k][j];
                        quad[k][j] = s * quad[i][k] + c * quad[k][j];
                        quad[i][k] = atemp;
                    }
                    for k in j + 1..4 {
                        let atemp = c * quad[i][k] - s * quad[j][k];
                        quad[j][k] = s * quad[i][k] + c * quad[j][k];
                        quad[i][k] = atemp;
                    }
                    for row in vecs.iter_mut() {
                        let vtemp = c * row[i] - s * row[j];
                        row[j] = s * row[i] + c * row[j];
                        row[i] = vtemp;
                    }
                    let dtemp = c * c * vals[i] + s * s * vals[j] - 2.0 * c * s * b;
                    vals[j] = s * s * vals[i] + c * c * vals[j] + 2.0 * c * s * b;
                    vals[i] = dtemp;
                }
            }
        }
    }
    for j in 0..3 {
        let mut k = j;
        let mut dtemp = vals[k];
        for (i, &v) in vals.iter().enumerate().skip(j + 1) {
            if v < dtemp {
                k = i;
                dtemp = v;
            }
        }
        if k > j {
            vals[k] = vals[j];
            vals[j] = dtemp;
            for row in vecs.iter_mut() {
                row.swap(j, k);
            }
        }
    }
    (vals, vecs)
}

/// `RDNumeric::Alignments::AlignPoints`: the sum of squared residuals of
/// the best fit of `probe` onto `reference`, and the transform achieving it.
pub fn align_points(
    reference: &[Point],
    probe: &[Point],
    weights: Option<&[f64]>,
    reflect: bool,
    max_iterations: u32,
) -> Result<(f64, Transform3D), RdkitSmilesError> {
    let npt = reference.len();
    if npt != probe.len() || weights.is_some_and(|w| w.len() != npt) {
        return Err(RdkitSmilesError::Unsupported(
            "Mismatch in number of points".into(),
        ));
    }
    let wts_sum = match weights {
        Some(w) => {
            let mut res = 0.0;
            for &x in w {
                if x <= 0.0 {
                    return Err(RdkitSmilesError::Unsupported(
                        "Negative weight specified for a point".into(),
                    ));
                }
                res += x;
            }
            res
        }
        None => npt as f64,
    };
    // _computeCovarianceMat
    let mut cov = [[0.0f64; 3]; 3];
    for i in 0..npt {
        let r = reference[i];
        let p = probe[i];
        let w = weights.map_or(1.0, |w| w[i]);
        for a in 0..3 {
            for b in 0..3 {
                cov[a][b] += w * p[a] * r[b];
            }
        }
    }
    let sums = PointSums {
        reference: weighted_sum_of_points(reference, weights),
        probe: weighted_sum_of_points(probe, weights),
        reference_len_sq: weighted_sum_of_len_sq(reference, weights),
        probe_len_sq: weighted_sum_of_len_sq(probe, weights),
        cov,
        weight: wts_sum,
    };
    Ok(sums.best_fit(reflect, max_iterations))
}

/// The (weighted) sums over the paired points that determine their best fit.
struct PointSums {
    reference: Point,
    probe: Point,
    reference_len_sq: f64,
    probe_len_sq: f64,
    /// `_computeCovarianceMat`: probe coordinate by reference coordinate.
    cov: [[f64; 3]; 3],
    weight: f64,
}

impl PointSums {
    /// `_covertCovMatToQuad`.
    fn quad(&self) -> [[f64; 4]; 4] {
        let (rpt_sum, ppt_sum, cov, wts_sum) = (self.reference, self.probe, self.cov, self.weight);
        let temp = ppt_sum[0] / wts_sum;
        let pxrx = cov[0][0] - temp * rpt_sum[0];
        let pxry = cov[0][1] - temp * rpt_sum[1];
        let pxrz = cov[0][2] - temp * rpt_sum[2];
        let temp = ppt_sum[1] / wts_sum;
        let pyrx = cov[1][0] - temp * rpt_sum[0];
        let pyry = cov[1][1] - temp * rpt_sum[1];
        let pyrz = cov[1][2] - temp * rpt_sum[2];
        let temp = ppt_sum[2] / wts_sum;
        let pzrx = cov[2][0] - temp * rpt_sum[0];
        let pzry = cov[2][1] - temp * rpt_sum[1];
        let pzrz = cov[2][2] - temp * rpt_sum[2];
        let mut quad = [[0.0f64; 4]; 4];
        quad[0][0] = -2.0 * (pxrx + pyry + pzrz);
        quad[1][1] = -2.0 * (pxrx - pyry - pzrz);
        quad[2][2] = -2.0 * (pyry - pzrz - pxrx);
        quad[3][3] = -2.0 * (pzrz - pxrx - pyry);
        quad[0][1] = 2.0 * (pyrz - pzry);
        quad[1][0] = quad[0][1];
        quad[0][2] = 2.0 * (pzrx - pxrz);
        quad[2][0] = quad[0][2];
        quad[0][3] = 2.0 * (pxry - pyrx);
        quad[3][0] = quad[0][3];
        quad[1][2] = -2.0 * (pxry + pyrx);
        quad[2][1] = quad[1][2];
        quad[1][3] = -2.0 * (pzrx + pxrz);
        quad[3][1] = quad[1][3];
        quad[2][3] = -2.0 * (pyrz + pzry);
        quad[3][2] = quad[2][3];

        quad
    }

    /// The part of the squared residual that no rotation changes.
    fn fixed_residual(&self, eigenvalue: f64) -> f64 {
        eigenvalue - (length_sq(self.probe) + length_sq(self.reference)) / self.weight
            + self.reference_len_sq
            + self.probe_len_sq
    }

    /// The sum of squared residuals of the best fit, and its transform.
    fn best_fit(mut self, reflect: bool, max_iterations: u32) -> (f64, Transform3D) {
        let mut trans = Transform3D::identity();
        if reflect {
            self.reference = self.reference.map(|v| -v);
            self.cov = self.cov.map(|row| row.map(|v| -v));
        }
        let mut quad = self.quad();
        let (vals, vecs) = jacobi(&mut quad, max_iterations);
        let quater = [vecs[0][0], vecs[1][0], vecs[2][0], vecs[3][0]];
        trans.set_rotation_from_quaternion(quater);
        if reflect {
            trans.reflect();
        }
        let mut ssr = self.fixed_residual(vals[0]);
        if ssr < 0.0 && ssr.abs() < TOLERANCE {
            ssr = 0.0;
        }
        if reflect {
            self.reference = self.reference.map(|v| -v);
        }
        let moved = trans.transform_point(self.probe);
        let mut mv = self.reference;
        for k in 0..3 {
            mv[k] -= moved[k];
        }
        for v in &mut mv {
            *v /= self.weight;
        }
        trans.set_translation(mv);
        (ssr, trans)
    }
}

/// An atom map: `(probe atom, reference atom)` pairs.
pub type AtomMap = Vec<(usize, usize)>;

fn check_coords(mol: &Mol, coords: &[Point], what: &str) -> Result<(), RdkitSmilesError> {
    if coords.len() != mol.atoms.len() {
        return Err(RdkitSmilesError::Unsupported(format!(
            "{what} has {} positions for {} atoms",
            coords.len(),
            mol.atoms.len()
        )));
    }
    Ok(())
}

/// `alignConfsOnAtomMap`: mean squared deviation after the best fit.
fn align_confs_on_atom_map(
    probe: &[Point],
    reference: &[Point],
    map: &[(usize, usize)],
    weights: Option<&[f64]>,
    reflect: bool,
    max_iterations: u32,
) -> Result<(f64, Transform3D), RdkitSmilesError> {
    let mut prb = Vec::with_capacity(map.len());
    let mut refp = Vec::with_capacity(map.len());
    for &(p, r) in map {
        let (Some(&pp), Some(&rr)) = (probe.get(p), reference.get(r)) else {
            return Err(RdkitSmilesError::Unsupported(
                "atom map index out of range".into(),
            ));
        };
        prb.push(pp);
        refp.push(rr);
    }
    let (ssr, trans) = align_points(&refp, &prb, weights, reflect, max_iterations)?;
    Ok((ssr / prb.len() as f64, trans))
}

/// The probe molecule as `getAllMatchesPrbRef` matches it: per atom
/// whether its formal charge is ignored, per bond whether it matches any
/// single or double bond (`details::symmetrizeTerminalAtoms`).
fn symmetrized_terminal_groups(mol: &Mol) -> (Vec<bool>, Vec<bool>) {
    // [O,N;D1;$([O,N;D1]-[*]=[O,N;D1]),$([O,N;D1]=[*]-[O,N;D1])]~[*]
    let terminal = |a: usize| matches!(mol.atoms[a].anum, 7 | 8) && mol.degree(a) == 1;
    let mut neutral = vec![false; mol.atoms.len()];
    let mut either = vec![false; mol.bonds.len()];
    for x in 0..mol.atoms.len() {
        if !terminal(x) {
            continue;
        }
        let b = mol.atom_bonds[x][0];
        let y = mol.bonds[b].other(x);
        let other_end = |want_first: BondType, want_second: BondType| {
            mol.bonds[b].bt == want_first
                && mol.atom_bonds[y].iter().any(|&b2| {
                    let z = mol.bonds[b2].other(y);
                    b2 != b && z != x && mol.bonds[b2].bt == want_second && terminal(z)
                })
        };
        if other_end(BondType::Single, BondType::Double)
            || other_end(BondType::Double, BondType::Single)
        {
            neutral[x] = true;
            either[b] = true;
        }
    }
    (neutral, either)
}

/// `Atom::Match(what)` of a plain query atom (`ignore_charge`: its formal
/// charge was set to 0).
fn atom_match(q: &Mol, qa: usize, m: &Mol, ma: usize, ignore_charge: bool) -> bool {
    let (a, b) = (&q.atoms[qa], &m.atoms[ma]);
    if a.anum != b.anum {
        return false;
    }
    if a.anum == 0 {
        return !(a.isotope != 0 && b.isotope != 0 && a.isotope != b.isotope);
    }
    let charge = if ignore_charge { 0 } else { a.charge };
    !((charge != 0 && charge != b.charge)
        || (a.isotope != 0 && a.isotope != b.isotope)
        || (a.radicals != 0 && a.radicals != b.radicals))
}

/// All matches of `probe` (as the query) in `reference`, as
/// `getAllMatchesPrbRef` (`uniquify=false`) enumerates them. RDKit applies
/// conjugated-terminal-group symmetrization to the probe copy only.
fn all_matches_between(
    probe: &Mol,
    reference: &Mol,
    max_matches: usize,
    symmetrize: bool,
) -> Result<AtomMaps, RdkitSmilesError> {
    let (neutral, either) = if symmetrize {
        symmetrized_terminal_groups(probe)
    } else {
        (
            vec![false; probe.atoms.len()],
            vec![false; probe.bonds.len()],
        )
    };
    let vc = |q: usize, t: usize| atom_match(probe, q, reference, t, neutral[q]);
    let ec = |qb: usize, tb: usize| {
        let (q, t) = (&probe.bonds[qb], &reference.bonds[tb]);
        if either[qb] {
            return matches!(t.bt, BondType::Single | BondType::Double);
        }
        if q.bt != t.bt {
            return false;
        }
        if q.bt == BondType::Dative {
            // The direction must match too.
            return atom_match(probe, q.begin, reference, t.begin, neutral[q.begin])
                && atom_match(probe, q.end, reference, t.end, neutral[q.end]);
        }
        true
    };
    let matches = AtomMaps::find(reference, probe, &vc, &ec, max_matches);
    if matches.is_empty() {
        return Err(RdkitSmilesError::Unsupported(
            "No sub-structure match found between the reference and probe mol".into(),
        ));
    }
    Ok(matches)
}

fn all_matches(
    mol: &Mol,
    max_matches: usize,
    symmetrize: bool,
) -> Result<AtomMaps, RdkitSmilesError> {
    all_matches_between(mol, mol, max_matches, symmetrize)
}

/// Result of an RDKit-style alignment.
#[derive(Clone, Debug, PartialEq)]
pub struct RdkitAlignment {
    /// The RMSD.
    pub rmsd: f64,
    /// The transform taking the probe onto the reference.
    pub transform: Transform3D,
    /// The atom map used, `(probe atom, reference atom)`.
    pub atom_map: AtomMap,
}

/// `getAlignmentTransform` / `AlignMol`.
#[allow(clippy::too_many_arguments)]
pub(crate) fn align_mol(
    probe_mol: &Mol,
    reference_mol: &Mol,
    probe: &[Point],
    reference: &[Point],
    atom_map: Option<&[(usize, usize)]>,
    weights: Option<&[f64]>,
    reflect: bool,
    max_iterations: u32,
) -> Result<RdkitAlignment, RdkitSmilesError> {
    check_coords(probe_mol, probe, "probe")?;
    check_coords(reference_mol, reference, "reference")?;
    let map: AtomMap = match atom_map {
        Some(m) => m.to_vec(),
        None => {
            // `SubstructMatch(refMol, prbMol, match)`: the first match.
            let mut first = Vec::new();
            first_match(probe_mol, reference_mol)?.for_each(|_, map| {
                first = map.iter().copied().enumerate().collect();
                Ok(())
            })?;
            first
        }
    };
    let (msd, transform) =
        align_confs_on_atom_map(probe, reference, &map, weights, reflect, max_iterations)?;
    Ok(RdkitAlignment {
        rmsd: msd.sqrt(),
        transform,
        atom_map: map,
    })
}

fn first_match(probe: &Mol, reference: &Mol) -> Result<AtomMaps, RdkitSmilesError> {
    all_matches_between(probe, reference, 1, false).map_err(|_| {
        RdkitSmilesError::Unsupported(
            "No sub-structure match found between the probe and query mol".into(),
        )
    })
}

/// `GetBestRMS(prbMol, refMol, maxMatches, symmetrizeConjugatedTerminalGroups,
/// weights)` (one thread); also returns the best transform and match (`GetBestAlignmentTransform`).
pub(crate) fn best_rms(
    probe_mol: &Mol,
    reference_mol: &Mol,
    probe: &[Point],
    reference: &[Point],
    max_matches: usize,
    symmetrize: bool,
    weights: Option<&[f64]>,
) -> Result<RdkitAlignment, RdkitSmilesError> {
    check_coords(probe_mol, probe, "probe")?;
    check_coords(reference_mol, reference, "reference")?;
    let matches = all_matches_between(probe_mol, reference_mol, max_matches, symmetrize)?;
    best_rms_internal(probe, reference, &matches, weights, true)
}

/// RDKit `GetAllConformerBestRMS`: lower-triangular best RMSDs in
/// `(1,0), (2,0), (2,1), ...` order. Atom matches are computed once and
/// reused for every conformer pair.
fn all_conformer_best_rms_internal(
    mol: &Mol,
    conformers: &[Vec<Point>],
    max_matches: usize,
    symmetrize: bool,
    weights: Option<&[f64]>,
) -> Result<Vec<f64>, RdkitSmilesError> {
    for coords in conformers {
        check_coords(mol, coords, "conformer")?;
    }
    if conformers.len() < 2 {
        return Ok(Vec::new());
    }
    let matches = all_matches(mol, max_matches, symmetrize)?;
    let mut result = Vec::with_capacity(conformers.len() * (conformers.len() - 1) / 2);
    for probe_id in 1..conformers.len() {
        for reference_id in 0..probe_id {
            result.push(
                best_rms_internal(
                    &conformers[probe_id],
                    &conformers[reference_id],
                    &matches,
                    weights,
                    true,
                )?
                .rmsd,
            );
        }
    }
    Ok(result)
}

/// RDKit 2026.09.1 `GetAllConformerBestRMSToRef`: Cartesian best RMSDs in
/// reference-major order: `(ref0, probe0), (ref0, probe1), ...`.
/// Atom matches are computed once and reused for every pair.
fn all_conformer_best_rms_to_ref_internal(
    probe_mol: &Mol,
    reference_mol: &Mol,
    probe_conformers: &[Vec<Point>],
    reference_conformers: &[Vec<Point>],
    max_matches: usize,
    symmetrize: bool,
    weights: Option<&[f64]>,
) -> Result<Vec<f64>, RdkitSmilesError> {
    for coords in probe_conformers {
        check_coords(probe_mol, coords, "probe conformer")?;
    }
    for coords in reference_conformers {
        check_coords(reference_mol, coords, "reference conformer")?;
    }
    if probe_conformers.is_empty() || reference_conformers.is_empty() {
        return Ok(Vec::new());
    }
    let matches = all_matches_between(probe_mol, reference_mol, max_matches, symmetrize)?;
    let mut result = Vec::with_capacity(probe_conformers.len() * reference_conformers.len());
    for reference in reference_conformers {
        for probe in probe_conformers {
            result.push(best_rms_internal(probe, reference, &matches, weights, true)?.rmsd);
        }
    }
    Ok(result)
}

/// `CalcRMS(prbMol, refMol, maxMatches, symmetrizeConjugatedTerminalGroups,
/// weights)`: the smallest in-place RMSD over all matches.
pub(crate) fn calc_rms(
    probe_mol: &Mol,
    reference_mol: &Mol,
    probe: &[Point],
    reference: &[Point],
    max_matches: usize,
    symmetrize: bool,
    weights: Option<&[f64]>,
) -> Result<f64, RdkitSmilesError> {
    check_coords(probe_mol, probe, "probe")?;
    check_coords(reference_mol, reference, "reference")?;
    let matches = all_matches_between(probe_mol, reference_mol, max_matches, symmetrize)?;
    Ok(best_rms_internal(probe, reference, &matches, weights, false)?.rmsd)
}

/// `rdMolAlign.GetAlignmentTransform` / `AlignMol(prb, ref, atomMap,
/// weights, reflect, maxIters)` for two conformers of `mol`.
pub fn rdkit_align_mol(
    mol: &Molecule,
    probe: &[[f64; 3]],
    reference: &[[f64; 3]],
    atom_map: Option<&[(usize, usize)]>,
    weights: Option<&[f64]>,
    reflect: bool,
    max_iterations: u32,
) -> Result<RdkitAlignment, RdkitSmilesError> {
    let m = super::rdkit_mol_sanitized(mol)?;
    align_mol(
        &m,
        &m,
        probe,
        reference,
        atom_map,
        weights,
        reflect,
        max_iterations,
    )
}

/// [`rdkit_align_mol`] for a probe and a reference that are different
/// molecules: without `atom_map`, the first match of the probe in the
/// reference is used.
#[allow(clippy::too_many_arguments)]
pub fn rdkit_align_mol_to_ref(
    probe_mol: &Molecule,
    reference_mol: &Molecule,
    probe: &[[f64; 3]],
    reference: &[[f64; 3]],
    atom_map: Option<&[(usize, usize)]>,
    weights: Option<&[f64]>,
    reflect: bool,
    max_iterations: u32,
) -> Result<RdkitAlignment, RdkitSmilesError> {
    align_mol(
        &super::rdkit_mol_sanitized(probe_mol)?,
        &super::rdkit_mol_sanitized(reference_mol)?,
        probe,
        reference,
        atom_map,
        weights,
        reflect,
        max_iterations,
    )
}

/// [`rdkit_best_rms`] for a probe and a reference that are different
/// molecules, over every match of the probe in the reference.
#[allow(clippy::too_many_arguments)]
pub fn rdkit_best_rms_to_ref(
    probe_mol: &Molecule,
    reference_mol: &Molecule,
    probe: &[[f64; 3]],
    reference: &[[f64; 3]],
    max_matches: usize,
    symmetrize: bool,
    weights: Option<&[f64]>,
) -> Result<RdkitAlignment, RdkitSmilesError> {
    best_rms(
        &super::rdkit_mol_sanitized(probe_mol)?,
        &super::rdkit_mol_sanitized(reference_mol)?,
        probe,
        reference,
        max_matches,
        symmetrize,
        weights,
    )
}

/// [`rdkit_calc_rms`] for a probe and a reference that are different
/// molecules, over every match of the probe in the reference.
#[allow(clippy::too_many_arguments)]
pub fn rdkit_calc_rms_to_ref(
    probe_mol: &Molecule,
    reference_mol: &Molecule,
    probe: &[[f64; 3]],
    reference: &[[f64; 3]],
    max_matches: usize,
    symmetrize: bool,
    weights: Option<&[f64]>,
) -> Result<f64, RdkitSmilesError> {
    calc_rms(
        &super::rdkit_mol_sanitized(probe_mol)?,
        &super::rdkit_mol_sanitized(reference_mol)?,
        probe,
        reference,
        max_matches,
        symmetrize,
        weights,
    )
}

/// `rdMolAlign.GetBestRMS` for two conformers of `mol`.
pub fn rdkit_best_rms(
    mol: &Molecule,
    probe: &[[f64; 3]],
    reference: &[[f64; 3]],
    max_matches: usize,
    symmetrize: bool,
    weights: Option<&[f64]>,
) -> Result<RdkitAlignment, RdkitSmilesError> {
    let m = super::rdkit_mol_sanitized(mol)?;
    best_rms(&m, &m, probe, reference, max_matches, symmetrize, weights)
}

/// `rdMolAlign.GetAllConformerBestRMS` in lower-triangle order.
pub fn rdkit_all_conformer_best_rms(
    mol: &Molecule,
    conformers: &[Vec<[f64; 3]>],
    max_matches: usize,
    symmetrize: bool,
    weights: Option<&[f64]>,
) -> Result<Vec<f64>, RdkitSmilesError> {
    let m = super::rdkit_mol_sanitized(mol)?;
    all_conformer_best_rms_internal(&m, conformers, max_matches, symmetrize, weights)
}

/// RDKit 2026.09.1 `rdMolAlign.GetAllConformerBestRMSToRef` in
/// reference-major order.
pub fn rdkit_all_conformer_best_rms_to_ref(
    probe_mol: &Molecule,
    reference_mol: &Molecule,
    probe_conformers: &[Vec<[f64; 3]>],
    reference_conformers: &[Vec<[f64; 3]>],
    max_matches: usize,
    symmetrize: bool,
    weights: Option<&[f64]>,
) -> Result<Vec<f64>, RdkitSmilesError> {
    let probe = super::rdkit_mol_sanitized(probe_mol)?;
    let reference = super::rdkit_mol_sanitized(reference_mol)?;
    all_conformer_best_rms_to_ref_internal(
        &probe,
        &reference,
        probe_conformers,
        reference_conformers,
        max_matches,
        symmetrize,
        weights,
    )
}

/// `rdMolAlign.CalcRMS`: smallest in-place RMSD over all atom mappings.
pub fn rdkit_calc_rms(
    mol: &Molecule,
    probe: &[[f64; 3]],
    reference: &[[f64; 3]],
    max_matches: usize,
    symmetrize: bool,
    weights: Option<&[f64]>,
) -> Result<f64, RdkitSmilesError> {
    let m = super::rdkit_mol_sanitized(mol)?;
    calc_rms(&m, &m, probe, reference, max_matches, symmetrize, weights)
}

/// `RDNumeric::Alignments::AlignPoints`: sum of squared residuals and the
/// best-fit transform.
pub fn rdkit_align_points(
    reference: &[[f64; 3]],
    probe: &[[f64; 3]],
    weights: Option<&[f64]>,
    reflect: bool,
    max_iterations: u32,
) -> Result<(f64, Transform3D), RdkitSmilesError> {
    align_points(reference, probe, weights, reflect, max_iterations)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn aligning_a_rotated_copy_recovers_it() {
        let reference = [
            [0.0, 0.0, 0.0],
            [1.5, 0.0, 0.0],
            [1.5, 1.2, 0.3],
            [-0.4, 0.9, -1.1],
        ];
        // Rotate 90 degrees about z and translate.
        let probe: Vec<Point> = reference
            .iter()
            .map(|p| [-p[1] + 2.0, p[0] - 1.0, p[2] + 0.5])
            .collect();
        let (ssr, t) = align_points(&reference, &probe, None, false, 50).unwrap();
        assert!(ssr.abs() < 1e-12);
        for (p, r) in probe.iter().zip(&reference) {
            let q = t.transform_point(*p);
            for k in 0..3 {
                assert!((q[k] - r[k]).abs() < 1e-9);
            }
        }
    }

    #[test]
    fn best_rms_tries_symmetric_matches() {
        // Propane: swapping the terminal carbons is a second match.
        let mol = crate::parse("CCC").unwrap();
        let reference = [[0.0, 0.0, 0.0], [1.5, 0.0, 0.0], [2.0, 1.4, 0.0]];
        let probe = [[2.0, 1.4, 0.0], [1.5, 0.0, 0.0], [0.0, 0.0, 0.0]];
        let calc = crate::rdkit_calc_rms(&mol, &probe, &reference, 1_000_000, true, None).unwrap();
        assert_eq!(calc, 0.0);
        let best = crate::rdkit_best_rms(&mol, &probe, &reference, 1_000_000, true, None).unwrap();
        assert!(best.rmsd < 1e-6);
        assert_eq!(best.atom_map.len(), 3);
    }

    #[test]
    fn a_fragment_probe_aligns_onto_a_larger_reference() {
        let probe_mol = crate::parse("CO").unwrap();
        let reference_mol = crate::parse("CCO").unwrap();
        let reference = [[0.0, 0.0, 0.0], [1.5, 0.0, 0.0], [2.0, 1.4, 0.0]];
        let probe = [reference[1], reference[2]];
        let calc = rdkit_calc_rms_to_ref(
            &probe_mol,
            &reference_mol,
            &probe,
            &reference,
            100,
            true,
            None,
        );
        assert_eq!(calc.unwrap(), 0.0);
        let best = rdkit_best_rms_to_ref(
            &probe_mol,
            &reference_mol,
            &probe,
            &reference,
            100,
            true,
            None,
        );
        assert_eq!(best.unwrap().atom_map, [(0, 1), (1, 2)]);
        let first = rdkit_align_mol_to_ref(
            &probe_mol,
            &reference_mol,
            &probe,
            &reference,
            None,
            None,
            false,
            50,
        );
        assert!(first.unwrap().rmsd < 1e-7);
        // The larger molecule has no match in the smaller one.
        let none = rdkit_align_mol_to_ref(
            &reference_mol,
            &probe_mol,
            &reference,
            &probe,
            None,
            None,
            false,
            50,
        );
        assert!(none.is_err());
    }

    #[test]
    fn all_conformer_best_rms_reuses_matches_and_preserves_rdkit_order() {
        let mol = super::super::rdkit_mol_sanitized(&crate::parse("CCO").unwrap()).unwrap();
        let conformers = vec![
            vec![[0., 0., 0.], [1., 0., 0.], [1., 1., 0.]],
            vec![[2., -1., 0.], [2., 0., 0.], [1., 0., 0.]],
            vec![[0., 0., 0.], [1., 0., 0.], [1., 2., 0.]],
        ];
        let batch = all_conformer_best_rms_internal(&mol, &conformers, 100, true, None).unwrap();
        let matches = all_matches(&mol, 100, true).unwrap();
        let expected = [(1, 0), (2, 0), (2, 1)].map(|(probe, reference)| {
            best_rms_internal(
                &conformers[probe],
                &conformers[reference],
                &matches,
                None,
                true,
            )
            .unwrap()
            .rmsd
        });
        assert_eq!(batch, expected);
        assert!(batch[0] < 1e-7);
        assert!(batch[1] > 0.1);
    }

    #[test]
    fn all_conformer_best_rms_to_ref_is_reference_major() {
        let probe = super::super::rdkit_mol_sanitized(&crate::parse("CCO").unwrap()).unwrap();
        let reference = super::super::rdkit_mol_sanitized(&crate::parse("OCC").unwrap()).unwrap();
        let probe_conformers = vec![
            vec![[0., 0., 0.], [1., 0., 0.], [1., 1., 0.]],
            vec![[0., 0., 0.], [1., 0., 0.], [1., 2., 0.]],
        ];
        let reference_conformers = vec![
            vec![[1., 1., 0.], [1., 0., 0.], [0., 0., 0.]],
            vec![[1., 3., 0.], [1., 0., 0.], [0., 0., 0.]],
        ];
        let batch = all_conformer_best_rms_to_ref_internal(
            &probe,
            &reference,
            &probe_conformers,
            &reference_conformers,
            100,
            true,
            None,
        )
        .unwrap();
        let matches = all_matches_between(&probe, &reference, 100, true).unwrap();
        let expected: Vec<_> = reference_conformers
            .iter()
            .flat_map(|reference_coords| {
                probe_conformers.iter().map(|probe_coords| {
                    best_rms_internal(probe_coords, reference_coords, &matches, None, true)
                        .unwrap()
                        .rmsd
                })
            })
            .collect();
        assert_eq!(batch, expected);
        assert!(batch[0] < 1e-7);
        assert!(batch[2] > 0.1);
    }

    #[test]
    fn conformer_batches_reject_bad_coordinate_counts() {
        let mol = super::super::rdkit_mol_sanitized(&crate::parse("CCO").unwrap()).unwrap();
        let error = all_conformer_best_rms_internal(&mol, &[vec![[0., 0., 0.]]], 100, true, None)
            .unwrap_err();
        assert!(error.to_string().contains("1 positions for 3 atoms"));
    }
}

#[cfg(test)]
mod weighted_fit_boundary_tests {
    use super::*;

    #[test]
    fn weighted_rigid_and_reflected_fits_recover_known_geometry() {
        let reference = [
            [0.0, 0.0, 0.0],
            [2.0, 0.0, 0.0],
            [0.0, 3.0, 0.0],
            [0.0, 0.0, 4.0],
        ];
        for reflect in [false, true] {
            for weights in [[1.0, 1.0, 1.0, 1.0], [1.0, 2.0, 3.0, 4.0]] {
                let sign = if reflect { -1.0 } else { 1.0 };
                let probe: Vec<_> = reference
                    .iter()
                    .map(|p| [5.0 - sign * p[1], -2.0 + sign * p[0], 7.0 + sign * p[2]])
                    .collect();
                let (ssr, transform) =
                    align_points(&reference, &probe, Some(&weights), reflect, 100).unwrap();
                let mut residual = 0.0;
                for ((&probe, reference), weight) in probe.iter().zip(reference).zip(weights) {
                    let actual = transform.transform_point(probe);
                    for axis in 0..3 {
                        let difference = actual[axis] - reference[axis];
                        assert!(
                            difference.abs() < 2e-6,
                            "reflect={reflect}, weights={weights:?}, axis={axis}: actual={actual:?}, reference={reference:?}, ssr={ssr}"
                        );
                        residual += weight * difference * difference;
                    }
                }
                assert!(ssr.abs() < 1e-9);
                assert!((ssr - residual).abs() < 1e-9);
                let rows = transform.rows();
                let determinant = rows[0][0] * (rows[1][1] * rows[2][2] - rows[1][2] * rows[2][1])
                    - rows[0][1] * (rows[1][0] * rows[2][2] - rows[1][2] * rows[2][0])
                    + rows[0][2] * (rows[1][0] * rows[2][1] - rows[1][1] * rows[2][0]);
                assert!((determinant - sign).abs() < 1e-12);
                assert_eq!(rows[3], [0.0, 0.0, 0.0, 1.0]);
            }
        }
    }

    #[test]
    fn point_and_weight_mismatches_are_explicit_errors() {
        let points = [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0]];
        for result in [
            align_points(&points, &points[..1], None, false, 50),
            align_points(&points, &points, Some(&[1.0]), false, 50),
        ] {
            assert!(
                result
                    .unwrap_err()
                    .to_string()
                    .contains("Mismatch in number of points")
            );
        }
        for weight in [0.0, -1.0] {
            let result = align_points(&points, &points, Some(&[1.0, weight]), false, 50);
            assert!(
                result
                    .unwrap_err()
                    .to_string()
                    .contains("weight specified for a point")
            );
        }
    }
}

#[cfg(test)]
mod dative_alignment_boundary_tests {
    use crate::{parse, rdkit_align_mol, rdkit_best_rms, rdkit_calc_rms};

    #[test]
    fn equivalent_ammine_ligands_are_matched_without_reversing_dative_bonds() {
        // RDKit 2026.03.1: CalcRMS=GetBestRMS=0; identity-map fit
        // GetAlignmentTransform=0.9307312929830155 for these conformers.
        let mol = parse("[NH3]->[Cu+2](<-[NH3])<-[NH3]").unwrap();
        let reference = [[1., 0., 0.], [0., 0., 0.], [0., 2., 0.], [0., 0., 3.]];
        let probe = [reference[2], reference[1], reference[3], reference[0]];
        for symmetrize in [false, true] {
            assert!(
                rdkit_calc_rms(&mol, &probe, &reference, 100, symmetrize, None)
                    .unwrap()
                    .abs()
                    < 1e-12
            );
            let result = rdkit_best_rms(&mol, &probe, &reference, 100, symmetrize, None).unwrap();
            assert!(result.rmsd.abs() < 1e-7);
            assert!(result.atom_map.contains(&(1, 1)), "Cu must map to Cu");
            for &(p, r) in &result.atom_map {
                let got = result.transform.transform_point(probe[p]);
                for axis in 0..3 {
                    assert!((got[axis] - reference[r][axis]).abs() < 1e-7);
                }
            }
            for best_fit in [false, true] {
                let error = if best_fit {
                    rdkit_best_rms(&mol, &probe, &reference, 100, symmetrize, Some(&[1.]))
                        .err()
                        .unwrap()
                } else {
                    rdkit_calc_rms(&mol, &probe, &reference, 100, symmetrize, Some(&[1.]))
                        .err()
                        .unwrap()
                };
                assert!(error.to_string().contains("Mismatch in number of weights"));
            }
        }
        let fit = rdkit_align_mol(&mol, &probe, &reference, None, None, false, 50).unwrap();
        assert!((fit.rmsd - 0.9307312929830155).abs() < 1e-9);
        let error = rdkit_align_mol(&mol, &probe, &reference, Some(&[(0, 4)]), None, false, 50)
            .err()
            .unwrap();
        assert!(error.to_string().contains("atom map"));
    }
}
