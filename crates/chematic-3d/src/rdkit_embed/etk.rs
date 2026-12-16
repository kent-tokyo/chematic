//! ETKDG's experimental-torsion stage: `CrystalFF::getExperimentalTorsions`,
//! `DistGeom::construct3DForceField` (torsion M6, UFF inversion, distance
//! and angle constraints), `EmbeddingOps::minimizeWithExpTorsions` and the
//! planarity check (`construct3DImproperForceField`).

mod k_checks;
pub(super) use k_checks::basic_knowledge_accepted;

pub(super) use crate::vector3::{cross_rdkit as cross, dot_rdkit as dot, sub};
use chematic_ff::rdkit_fp::fmadd;
use std::sync::OnceLock;

use chematic_smarts::QueryMolecule;
use chematic_smiles::RdkitMolView;

use super::bounds::{BondsAndAngles, ForcedTorsion};
use super::dg::BoundsMatrix;
use super::substruct::{Target, substruct_match};
use super::torsion_prefs::{
    TORSION_PREFERENCES_MACROCYCLES, TORSION_PREFERENCES_SMALL_RINGS, TORSION_PREFERENCES_V1,
    TORSION_PREFERENCES_V2,
};

const MIN_MACROCYCLE_SIZE: usize = 9;
const KNOWN_DIST_TOL: f64 = 0.01;
const KNOWN_DIST_FORCE_CONSTANT: f64 = 100.0;
const ERROR_TOL: f64 = 0.00001;

/// One parsed line of a torsion table (`ExpTorsionAngle`).
pub(crate) struct ExpTorsionAngle {
    pub smarts: String,
    pub pattern: QueryMolecule,
    /// query atom indices of map numbers 1..4
    pub idx: [usize; 4],
    pub signs: [i32; 6],
    pub v: [f64; 6],
}

fn parse_table(data: &str) -> Vec<ExpTorsionAngle> {
    let mut out = Vec::new();
    for line in data.split('\n') {
        if line.is_empty() || line.starts_with('#') {
            continue;
        }
        let mut tok = line.split(' ').filter(|t| !t.is_empty());
        let smarts = tok.next().expect("smarts").to_string();
        let mut signs = [0i32; 6];
        let mut v = [0f64; 6];
        for i in 0..6 {
            signs[i] = tok.next().expect("sign").parse().expect("int");
            v[i] = tok.next().expect("V").parse().expect("double");
        }
        let pattern = chematic_smarts::parse_smarts(&smarts)
            .unwrap_or_else(|e| panic!("torsion SMARTS {smarts}: {e:?}"));
        let mut idx = [0usize; 4];
        for (i, a) in pattern.atoms.iter().enumerate() {
            if let Some(n) = a.atom_map
                && (1..5).contains(&n)
            {
                idx[usize::from(n) - 1] = i;
            }
        }
        out.push(ExpTorsionAngle {
            smarts,
            pattern,
            idx,
            signs,
            v,
        });
    }
    out
}

/// `ExpTorsionAngleCollection::getParams(version, smallRings, macrocycles)`.
fn params(version: u32, small_rings: bool, macrocycles: bool) -> &'static [ExpTorsionAngle] {
    static CACHE: OnceLock<[OnceLock<Vec<ExpTorsionAngle>>; 8]> = OnceLock::new();
    let cache = CACHE.get_or_init(Default::default);
    let key = (if version == 1 { 0 } else { 4 })
        + usize::from(small_rings) * 2
        + usize::from(macrocycles);
    cache[key].get_or_init(|| {
        let mut s = String::from(if version == 1 {
            TORSION_PREFERENCES_V1
        } else {
            TORSION_PREFERENCES_V2
        });
        if small_rings {
            s.push_str(TORSION_PREFERENCES_SMALL_RINGS);
        }
        if macrocycles {
            s.push_str(TORSION_PREFERENCES_MACROCYCLES);
        }
        parse_table(&s)
    })
}

/// `CrystalFFDetails` (the parts used without coordMap / CPCI).
#[derive(Clone, Debug, Default)]
pub struct CrystalFfDetails {
    pub exp_torsion_atoms: Vec<[usize; 4]>,
    /// (signs, force constants)
    pub exp_torsion_angles: Vec<([i32; 6], [f64; 6])>,
    /// [nbr0, centre, nbr1, nbr2, atomic number of centre, bound to sp2 O]
    pub improper_atoms: Vec<[usize; 6]>,
    pub bonds_angles: BondsAndAngles,
    pub bounds_mat_force_scaling: f64,
}

pub(super) fn excluded_fused_ring_bonds(view: &RdkitMolView) -> Vec<bool> {
    let mut excluded = vec![false; view.num_bonds()];
    for (i, first_ring) in view.bond_rings.iter().enumerate() {
        let mut first_membership = vec![false; view.num_bonds()];
        for &bond in first_ring {
            first_membership[bond] = true;
        }
        for second_ring in &view.bond_rings[i + 1..] {
            if first_ring.len() >= MIN_MACROCYCLE_SIZE && second_ring.len() >= MIN_MACROCYCLE_SIZE {
                continue;
            }
            let common = second_ring
                .iter()
                .filter(|&&bond| first_membership[bond])
                .take(2)
                .count();
            if common > 1 {
                mark_small_ring_bonds(first_ring, &mut excluded);
                mark_small_ring_bonds(second_ring, &mut excluded);
            }
        }
    }
    excluded
}

fn mark_small_ring_bonds(ring: &[usize], excluded: &mut [bool]) {
    if ring.len() < MIN_MACROCYCLE_SIZE {
        for &bond in ring {
            excluded[bond] = true;
        }
    }
}

pub(super) fn bond_ring_counts(view: &RdkitMolView) -> Vec<usize> {
    let mut counts = vec![0; view.num_bonds()];
    for ring in &view.bond_rings {
        for &bond in ring {
            counts[bond] += 1;
        }
    }
    counts
}

/// RDKit 2026.09.1 applies forced cis/trans amide and ester configurations
/// before matching the regular experimental torsion table.
/// `details.constrainedAtoms[i] && ... [l]` (an empty set constrains nothing).
fn all_constrained(constrained: &[bool], atoms: &[usize; 4]) -> bool {
    !constrained.is_empty() && atoms.iter().all(|&atom| constrained[atom])
}

fn add_forced_torsions(
    view: &RdkitMolView,
    details: &mut CrystalFfDetails,
    done_bonds: &mut [bool],
    excluded: &[bool],
    ring_counts: &[usize],
    forced_torsions: &[ForcedTorsion],
    constrained: &[bool],
) {
    for forced in forced_torsions {
        let [aid1, aid2, aid3, aid4] = forced.atoms;
        let central = view
            .bond_between(aid2, aid3)
            .expect("forced torsion central bond");
        if excluded[central] || ring_counts[central] > 3 {
            done_bonds[central] = true;
        }
        if done_bonds[central] || all_constrained(constrained, &forced.atoms) {
            continue;
        }
        done_bonds[central] = true;
        details.exp_torsion_atoms.push([aid1, aid2, aid3, aid4]);
        let mut signs = [1; 6];
        if forced.cis {
            signs[0] = -1;
        }
        let mut force_constants = [0.0; 6];
        force_constants[0] = 75.0;
        details.exp_torsion_angles.push((signs, force_constants));
    }
}

fn add_experimental_torsions(
    view: &RdkitMolView,
    details: &mut CrystalFfDetails,
    done_bonds: &mut [bool],
    excluded: &[bool],
    ring_counts: &[usize],
    use_small_ring_torsions: bool,
    use_macrocycle_torsions: bool,
    version: u32,
    constrained: &[bool],
) {
    let target = Target::new(view);
    for parameter in params(version, use_small_ring_torsions, use_macrocycle_torsions) {
        for matched in substruct_match(&target, &parameter.pattern) {
            let atoms = parameter.idx.map(|index| matched[index]);
            let central = view
                .bond_between(atoms[1], atoms[2])
                .expect("bond between central atoms");
            if excluded[central] || ring_counts[central] > 3 {
                done_bonds[central] = true;
            }
            // No ET term between atoms that are all fixed by a coordMap.
            if !done_bonds[central] && !all_constrained(constrained, &atoms) {
                done_bonds[central] = true;
                details.exp_torsion_atoms.push(atoms);
                details
                    .exp_torsion_angles
                    .push((parameter.signs, parameter.v));
            }
        }
        let _ = &parameter.smarts;
    }
}

pub(super) fn add_basic_impropers(view: &RdkitMolView, details: &mut CrystalFfDetails) {
    for center in 0..view.num_atoms() {
        let atom = &view.atoms[center];
        let z = atom.atomic_num;
        if !matches!(z, 6..=8) || atom.hybridization != 3 || view.degree(center) != 3 {
            continue;
        }
        let mut atoms = [usize::MAX; 4];
        atoms[1] = center;
        let mut position = 0;
        let mut bound_sp2_o = false;
        for neighbor in view.neighbors(center) {
            atoms[position] = neighbor;
            bound_sp2_o |= z == 6
                && view.atoms[neighbor].atomic_num == 8
                && view.atoms[neighbor].hybridization == 3;
            if position == 0 {
                position += 1;
            }
            position += 1;
        }
        details.improper_atoms.push([
            atoms[0],
            atoms[1],
            atoms[2],
            atoms[3],
            z as usize,
            usize::from(bound_sp2_o),
        ]);
    }
}

fn add_basic_ring_torsions(
    view: &RdkitMolView,
    details: &mut CrystalFfDetails,
    done_bonds: &mut [bool],
) {
    for ring in &view.atom_rings {
        if !(4..=6).contains(&ring.len()) {
            continue;
        }
        for position in 0..ring.len() {
            let atoms = std::array::from_fn(|offset| ring[(position + offset) % ring.len()]);
            let central = view.bond_between(atoms[1], atoms[2]).expect("ring bond");
            if done_bonds[central]
                || !atoms
                    .iter()
                    .all(|&atom| view.atoms[atom].hybridization == 3)
            {
                continue;
            }
            done_bonds[central] = true;
            details.exp_torsion_atoms.push(atoms);
            let mut signs = [1; 6];
            signs[1] = -1;
            let mut force_constants = [0.0; 6];
            force_constants[1] = 100.0;
            details.exp_torsion_angles.push((signs, force_constants));
        }
    }
}

#[path = "etk/gaussian_v4_terms.rs"]
mod gaussian_v4_terms;
pub(super) use gaussian_v4_terms::{prepare_gaussian_v4_aio_terms, prepare_gaussian_v4_terms};

/// An experimental torsion parameter table is unavailable in this port.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct UnsupportedTorsionVersion(pub u32);

impl std::fmt::Display for UnsupportedTorsionVersion {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "ETversion {} is not supported; use 1 or 2", self.0)
    }
}

impl std::error::Error for UnsupportedTorsionVersion {}

/// Return experimental torsions only when the requested table is implemented.
///
/// RDKit version 4 uses Gaussian terms and is not implemented by this port.
pub fn try_get_experimental_torsions(
    v: &RdkitMolView,
    use_exp_torsions: bool,
    use_small_ring_torsions: bool,
    use_macrocycle_torsions: bool,
    use_basic_knowledge: bool,
    version: u32,
) -> Result<CrystalFfDetails, UnsupportedTorsionVersion> {
    if !matches!(version, 1 | 2) {
        return Err(UnsupportedTorsionVersion(version));
    }
    Ok(get_experimental_torsions(
        v,
        use_exp_torsions,
        use_small_ring_torsions,
        use_macrocycle_torsions,
        use_basic_knowledge,
        version,
    ))
}

/// `CrystalFF::getExperimentalTorsions` (no constrained atoms).
///
/// For backward compatibility this legacy helper maps every version except 1
/// to table 2. Use [`try_get_experimental_torsions`] to reject unsupported
/// versions; the molecule embedding APIs also reject them.
pub fn get_experimental_torsions(
    v: &RdkitMolView,
    use_exp_torsions: bool,
    use_small_ring_torsions: bool,
    use_macrocycle_torsions: bool,
    use_basic_knowledge: bool,
    version: u32,
) -> CrystalFfDetails {
    get_experimental_torsions_with_forced(
        v,
        use_exp_torsions,
        use_small_ring_torsions,
        use_macrocycle_torsions,
        use_basic_knowledge,
        version,
        &[],
        &[],
    )
}

pub(crate) fn get_experimental_torsions_with_forced(
    v: &RdkitMolView,
    use_exp_torsions: bool,
    use_small_ring_torsions: bool,
    use_macrocycle_torsions: bool,
    use_basic_knowledge: bool,
    version: u32,
    forced_torsions: &[ForcedTorsion],
    constrained: &[bool],
) -> CrystalFfDetails {
    let mut d = CrystalFfDetails {
        bounds_mat_force_scaling: 1.0,
        ..Default::default()
    };
    let excluded = excluded_fused_ring_bonds(v);
    let ring_counts = bond_ring_counts(v);
    let mut done_bonds = vec![false; v.num_bonds()];
    if use_basic_knowledge {
        add_forced_torsions(
            v,
            &mut d,
            &mut done_bonds,
            &excluded,
            &ring_counts,
            forced_torsions,
            constrained,
        );
    }
    if use_exp_torsions {
        add_experimental_torsions(
            v,
            &mut d,
            &mut done_bonds,
            &excluded,
            &ring_counts,
            use_small_ring_torsions,
            use_macrocycle_torsions,
            version,
            constrained,
        );
    }
    if use_basic_knowledge {
        add_basic_impropers(v, &mut d);
        add_basic_ring_torsions(v, &mut d, &mut done_bonds);
    }
    d
}

// ---- force-field terms ------------------------------------------------------

pub(super) type P3 = [f64; 3];

#[inline]
fn pt(pos: &[f64], i: usize) -> P3 {
    [pos[3 * i], pos[3 * i + 1], pos[3 * i + 2]]
}
#[inline]
fn len_sq(a: P3) -> f64 {
    // `Point3D::lengthSq` as clang contracts it on RDKit's arm64 wheels.
    fmadd(a[2], a[2], fmadd(a[0], a[0], a[1] * a[1]))
}
#[inline]
pub(super) fn length(a: P3) -> f64 {
    len_sq(a).sqrt()
}
#[inline]
pub(super) fn div(a: P3, s: f64) -> P3 {
    [a[0] / s, a[1] / s, a[2] / s]
}
#[inline]
fn is_double_zero(x: f64) -> bool {
    x < 1.0e-10 && x > -1.0e-10
}

struct Torsion {
    idx: [usize; 4],
    fc: [f64; 6],
    signs: [i32; 6],
}

struct Inversion {
    idx: [usize; 4],
    c0: f64,
    c1: f64,
    c2: f64,
    force_constant: f64,
}

struct DistC {
    i: usize,
    j: usize,
    min_len: f64,
    max_len: f64,
    fc: f64,
}

struct AngleC {
    idx: [usize; 3],
    min_angle: f64,
    max_angle: f64,
    fc: f64,
}

/// An MMFF `EleContrib` term as RDKit adds for `EmbedParameters::CPCI`:
/// `dielModel` 1, which is MMFF's CONSTANT dielectric (DISTANCE is 2).
struct EleC {
    i: usize,
    j: usize,
    charge_term: f64,
}

enum Contrib {
    Torsions(Vec<Torsion>),
    Inversions(Vec<Inversion>),
    Distances(Vec<DistC>),
    Angles(Vec<AngleC>),
    Electrostatics(Vec<EleC>),
}

/// A 3D `ForceFields::ForceField` with the ETKDG contribution kinds.
pub(crate) struct Etk3dField {
    contribs: Vec<Contrib>,
}

pub(super) fn torsion_cos_phi(i: P3, j: P3, k: P3, l: P3) -> f64 {
    let r1 = sub(i, j);
    let r2 = sub(k, j);
    let r3 = sub(j, k);
    let r4 = sub(l, k);
    let t1 = cross(r1, r2);
    let t2 = cross(r3, r4);
    let t1_len = length(t1);
    let t2_len = length(t2);
    if is_double_zero(t1_len) || is_double_zero(t2_len) {
        return 0.0;
    }
    (dot(t1, t2) / (t1_len * t2_len)).clamp(-1.0, 1.0)
}

fn torsion_energy_m6(fc: &[f64; 6], s: &[i32; 6], cos_phi: f64) -> f64 {
    let c2 = cos_phi * cos_phi;
    let c3 = cos_phi * c2;
    let c4 = cos_phi * c3;
    let c5 = cos_phi * c4;
    let c6 = cos_phi * c5;
    let cos2 = fmadd(2.0, c2, -1.0);
    let cos3 = fmadd(4.0, c3, -(3.0 * cos_phi));
    let cos4 = fmadd(8.0, c4, -(8.0 * c2)) + 1.0;
    let cos5 = fmadd(5.0, cos_phi, fmadd(16.0, c5, -(20.0 * c3)));
    let cos6 = fmadd(18.0, c2, fmadd(32.0, c6, -(48.0 * c4))) - 1.0;
    let term = |k: usize, cos_k: f64| fmadd(f64::from(s[k]), cos_k, 1.0);
    let mut e = fmadd(fc[0], term(0, cos_phi), fc[1] * term(1, cos2));
    e = fmadd(fc[2], term(2, cos3), e);
    e = fmadd(fc[3], term(3, cos4), e);
    e = fmadd(fc[4], term(4, cos5), e);
    fmadd(fc[5], term(5, cos6), e)
}

/// `UFF::Utils::calculateCosY`.
fn calculate_cos_y(i: P3, j: P3, k: P3, l: P3) -> f64 {
    const ZERO_TOL: f64 = 1.0e-16;
    let rji = sub(i, j);
    let rjk = sub(k, j);
    let rjl = sub(l, j);
    let l2ji = len_sq(rji);
    let l2jk = len_sq(rjk);
    let l2jl = len_sq(rjl);
    if l2ji < ZERO_TOL || l2jk < ZERO_TOL || l2jl < ZERO_TOL {
        return 0.0;
    }
    let n = div(cross(rji, rjk), l2ji.sqrt() * l2jk.sqrt());
    let l2n = len_sq(n);
    if l2n < ZERO_TOL {
        return 0.0;
    }
    dot(n, rjl) / (l2jl.sqrt() * l2n.sqrt())
}

fn normalize(a: P3) -> P3 {
    let l = length(a);
    // RDKit throws below 1e-16; callers guard against zero lengths.
    div(a, l)
}

const RAD2DEG: f64 = 180.0 / std::f64::consts::PI;

impl Etk3dField {
    pub(crate) fn energy(&self, pos: &[f64]) -> f64 {
        let mut res = 0.0;
        for c in &self.contribs {
            res += match c {
                Contrib::Torsions(v) => {
                    let mut acc = 0.0;
                    for t in v {
                        let [a, b, cc, dd] = t.idx.map(|i| pt(pos, i));
                        acc += torsion_energy_m6(&t.fc, &t.signs, torsion_cos_phi(a, b, cc, dd));
                    }
                    acc
                }
                Contrib::Inversions(v) => {
                    let mut acc = 0.0;
                    for t in v {
                        let [p1, p2, p3, p4] = t.idx.map(|i| pt(pos, i));
                        let cos_y = calculate_cos_y(p1, p2, p3, p4);
                        let sin_y_sq = fmadd(-cos_y, cos_y, 1.0);
                        let sin_y = if sin_y_sq > 0.0 { sin_y_sq.sqrt() } else { 0.0 };
                        let cos2w = fmadd(2.0 * sin_y, sin_y, -1.0);
                        acc += t.force_constant * fmadd(t.c2, cos2w, fmadd(t.c1, sin_y, t.c0));
                    }
                    acc
                }
                Contrib::Distances(v) => {
                    let mut acc = 0.0;
                    for c in v {
                        let d2 = ff_distance2(pos, c.i, c.j);
                        let diff = if d2 < c.min_len * c.min_len {
                            c.min_len - d2.sqrt()
                        } else if d2 > c.max_len * c.max_len {
                            d2.sqrt() - c.max_len
                        } else {
                            continue;
                        };
                        acc = fmadd(0.5 * c.fc * diff, diff, acc);
                    }
                    acc
                }
                Contrib::Angles(v) => {
                    let mut acc = 0.0;
                    for c in v {
                        let angle = angle_deg(pos, c.idx);
                        let term = angle_term(angle, c);
                        acc += c.fc * term * term;
                    }
                    acc
                }
                Contrib::Electrostatics(v) => {
                    let mut acc = 0.0;
                    for c in v {
                        let corr_dist = ff_distance(pos, c.i, c.j) + 0.05;
                        acc += 332.0716 * c.charge_term / corr_dist;
                    }
                    acc
                }
            };
        }
        res
    }

    #[cfg(test)]
    pub(crate) fn grad(&self, pos: &[f64], grad: &mut [f64]) {
        self.grad_with_torsion_mode(pos, grad, TorsionGradientMode::Rdkit2026_09);
    }

    #[cfg(test)]
    fn grad_corrected(&self, pos: &[f64], grad: &mut [f64]) {
        self.grad_with_torsion_mode(pos, grad, TorsionGradientMode::Corrected);
    }

    fn grad_with_torsion_mode(
        &self,
        pos: &[f64],
        grad: &mut [f64],
        torsion_mode: TorsionGradientMode,
    ) {
        for contribution in &self.contribs {
            match contribution {
                Contrib::Torsions(terms) => {
                    torsion_gradients_with_mode(terms, pos, grad, torsion_mode)
                }
                Contrib::Inversions(terms) => inversion_gradients(
                    terms,
                    pos,
                    grad,
                    matches!(torsion_mode, TorsionGradientMode::Corrected),
                ),
                Contrib::Distances(terms) => distance_gradients(terms, pos, grad),
                Contrib::Angles(terms) => angle_gradients(terms, pos, grad),
                Contrib::Electrostatics(terms) => electrostatic_gradients(terms, pos, grad),
            }
        }
    }

    pub(crate) fn minimize(&self, pos: &mut [f64], max_its: u32, force_tol: f64) -> i32 {
        self.minimize_with_torsion_mode(pos, max_its, force_tol, TorsionGradientMode::Rdkit2026_09)
    }

    fn minimize_corrected(&self, pos: &mut [f64], max_its: u32, force_tol: f64) -> i32 {
        self.minimize_with_torsion_mode(pos, max_its, force_tol, TorsionGradientMode::Corrected)
    }

    fn minimize_with_torsion_mode(
        &self,
        pos: &mut [f64],
        max_its: u32,
        force_tol: f64,
        torsion_mode: TorsionGradientMode,
    ) -> i32 {
        if self.contribs.is_empty() {
            return 0;
        }
        chematic_ff::rdkit_bfgs::bfgs_minimize(
            pos,
            force_tol,
            max_its,
            |p| self.energy(p),
            |p, g| {
                g.fill(0.0);
                self.grad_with_torsion_mode(p, g, torsion_mode);
                chematic_ff::rdkit_bfgs::scale_gradient(g)
            },
        )
    }
}

#[derive(Clone, Copy)]
enum TorsionGradientMode {
    /// Follow the gradient expression and operation order in RDKit 2026.09.3.
    /// Cross-build bitwise equality is not guaranteed (RDKit fixed the sixth
    /// Fourier term of 2026.09.1, issue #8715, in 2026.09.2).
    Rdkit2026_09,
    /// Differentiate the sixth Fourier term in [`torsion_energy_m6`] exactly.
    Corrected,
}

#[cfg(test)]
fn torsion_gradients(terms: &[Torsion], pos: &[f64], grad: &mut [f64]) {
    torsion_gradients_with_mode(terms, pos, grad, TorsionGradientMode::Rdkit2026_09);
}

fn torsion_gradients_with_mode(
    terms: &[Torsion],
    pos: &[f64],
    grad: &mut [f64],
    mode: TorsionGradientMode,
) {
    for term in terms {
        let [ip, jp, kp, lp] = term.idx.map(|i| pt(pos, i));
        let r = [sub(ip, jp), sub(kp, jp), sub(jp, kp), sub(lp, kp)];
        let mut tt = [cross(r[0], r[1]), cross(r[2], r[3])];
        let d = [length(tt[0]), length(tt[1])];
        if is_double_zero(d[0]) || is_double_zero(d[1]) {
            continue;
        }
        tt[0] = div(tt[0], d[0]);
        tt[1] = div(tt[1], d[1]);
        let cos_phi = dot(tt[0], tt[1]).clamp(-1.0, 1.0);
        let sin_phi = fmadd(-cos_phi, cos_phi, 1.0).max(0.0).sqrt();
        let c2 = cos_phi * cos_phi;
        let c3 = cos_phi * c2;
        let c4 = cos_phi * c3;
        let c5 = cos_phi * c4;
        let fc = &term.fc;
        let signs = term.signs.map(f64::from);
        // The products and differences as clang contracts them on RDKit's
        // arm64 wheels (`fmadd` is a plain multiply-add elsewhere).
        let mut common = fmadd(
            -fc[0] * signs[0],
            sin_phi,
            -(2.0 * fc[1] * signs[1] * (2.0 * cos_phi * sin_phi)),
        );
        common = fmadd(
            -(3.0 * fc[2] * signs[2]),
            fmadd(4.0 * c2, sin_phi, -sin_phi),
            common,
        );
        common = fmadd(
            -(4.0 * fc[3] * signs[3]),
            fmadd(8.0 * c3, sin_phi, -(4.0 * cos_phi * sin_phi)),
            common,
        );
        common = fmadd(
            -(5.0 * fc[4] * signs[4]),
            fmadd(16.0 * c4, sin_phi, -(12.0 * c2 * sin_phi)) + sin_phi,
            common,
        );
        let sin_term = match mode {
            TorsionGradientMode::Rdkit2026_09 => {
                // RDKit 2026.09.3 `TorsionAngleContribs::getGrad`, in its
                // evaluation order: the sixfold term multiplies sin(phi)
                // inside the bracket and the result is scaled by the
                // reciprocal of sin(phi) (or cos(phi)).
                let de_dphi = fmadd(
                    -(6.0 * fc[5] * signs[5]),
                    fmadd(
                        6.0 * cos_phi,
                        sin_phi,
                        fmadd(32.0 * c5, sin_phi, -(32.0 * c3 * sin_phi)),
                    ),
                    common,
                );
                -de_dphi
                    * (if is_double_zero(sin_phi) {
                        1.0 / cos_phi
                    } else {
                        1.0 / sin_phi
                    })
            }
            TorsionGradientMode::Corrected => {
                let sixth = fc[5] * signs[5] * (32.0 * c5 - 32.0 * c3 + 6.0 * cos_phi);
                let de_dphi = common - 6.0 * sixth * sin_phi;
                let divisor = if is_double_zero(sin_phi) {
                    cos_phi
                } else {
                    sin_phi
                };
                -de_dphi / divisor
            }
        };
        torsion_grad(&r, &tt, &d, term.idx, grad, sin_term, cos_phi);
    }
}

// Differentiate the plane normal using an orthogonal projection. Unlike the
// generic angular formula, this avoids subtracting nearly equal 1/sin(theta)^2
// terms when the first two bonds are almost collinear.
fn near_linear_inversion_gradient(term: &Inversion, a: P3, b: P3, w: P3, grad: &mut [f64]) -> bool {
    let normal = cross(a, b);
    let normal_sq = len_sq(normal);
    let w_sq = len_sq(w);
    if normal_sq <= 1e-24 || w_sq <= 1e-20 {
        return false;
    }
    let denominator = (normal_sq * w_sq).sqrt();
    let projection = dot(normal, w) / normal_sq;
    let cosine = (dot(normal, w) / denominator).clamp(-1.0, 1.0);
    let sin_y = length(cross(normal, w)) / denominator;
    if sin_y < 1e-8 || !sin_y.is_finite() {
        return false;
    }
    let perpendicular = std::array::from_fn(|i| w[i] - projection * normal[i]);
    let first = div(cross(b, perpendicular), denominator);
    let third = div(cross(perpendicular, a), denominator);
    let fourth = std::array::from_fn(|i| normal[i] / denominator - cosine * w[i] / w_sq);
    let factor = -term.force_constant * (term.c1 + 4.0 * term.c2 * sin_y) * cosine / sin_y;
    apply_inversion_gradient(term.idx, grad, factor, first, third, fourth);
    true
}

fn inversion_gradients(terms: &[Inversion], pos: &[f64], grad: &mut [f64], corrected: bool) {
    for term in terms {
        let [p1, p2, p3, p4] = term.idx.map(|i| pt(pos, i));
        let mut rji = sub(p1, p2);
        let mut rjk = sub(p3, p2);
        let mut rjl = sub(p4, p2);
        if corrected {
            let normal_sq = len_sq(cross(rji, rjk));
            let product_sq = len_sq(rji) * len_sq(rjk);
            if product_sq > 0.0
                && normal_sq >= 1e-16 * product_sq
                && normal_sq < 1e-4 * product_sq
                && near_linear_inversion_gradient(term, rji, rjk, rjl, grad)
            {
                continue;
            }
        }
        let dji = length(rji);
        let djk = length(rjk);
        let djl = length(rjl);
        if is_double_zero(dji) || is_double_zero(djk) || is_double_zero(djl) {
            continue;
        }
        rji = normalize(rji);
        rjk = normalize(rjk);
        rjl = normalize(rjl);
        let normal = normalize(cross([-rji[0], -rji[1], -rji[2]], rjk));
        let cos_y = dot(normal, rjl).clamp(-1.0, 1.0);
        let sin_y = f64::max(fmadd(-cos_y, cos_y, 1.0).sqrt(), 1.0e-8);
        let cos_theta = dot(rji, rjk).clamp(-1.0, 1.0);
        let sin_theta_sq = fmadd(-cos_theta, cos_theta, 1.0);
        let sin_theta = f64::max(sin_theta_sq.sqrt(), 1.0e-8);
        // RDKit 2026.09.3 adds the C2 term; every ETKDG inversion has C2 = 0.
        let de_dw = -term.force_constant * fmadd(term.c1, cos_y, 4.0 * term.c2 * cos_y * sin_y);
        let vectors = [cross(rjl, rjk), cross(rji, rjl), cross(rjk, rji)];
        let term1 = sin_y * sin_theta;
        let term2 = cos_y / (sin_y * sin_theta_sq);
        let tg1 = std::array::from_fn(|k| {
            fmadd(
                -fmadd(-rjk[k], cos_theta, rji[k]),
                term2,
                vectors[0][k] / term1,
            ) / dji
        });
        let tg3 = std::array::from_fn(|k| {
            fmadd(
                -fmadd(-rji[k], cos_theta, rjk[k]),
                term2,
                vectors[1][k] / term1,
            ) / djk
        });
        let tg4 = std::array::from_fn(|k| (vectors[2][k] / term1 - rjl[k] * cos_y / sin_y) / djl);
        apply_inversion_gradient(term.idx, grad, de_dw, tg1, tg3, tg4);
    }
}

fn apply_inversion_gradient(
    idx: [usize; 4],
    grad: &mut [f64],
    factor: f64,
    first: P3,
    third: P3,
    fourth: P3,
) {
    for k in 0..3 {
        let g = |a: usize| 3 * idx[a] + k;
        grad[g(0)] = fmadd(factor, first[k], grad[g(0)]);
        grad[g(1)] = fmadd(-factor, first[k] + third[k] + fourth[k], grad[g(1)]);
        grad[g(2)] = fmadd(factor, third[k], grad[g(2)]);
        grad[g(3)] = fmadd(factor, fourth[k], grad[g(3)]);
    }
}

fn distance_gradients(terms: &[DistC], pos: &[f64], grad: &mut [f64]) {
    for term in terms {
        let squared_distance = ff_distance2(pos, term.i, term.j);
        let (distance, target) = if squared_distance < term.min_len * term.min_len {
            (squared_distance.sqrt(), term.min_len)
        } else if squared_distance > term.max_len * term.max_len {
            (squared_distance.sqrt(), term.max_len)
        } else {
            continue;
        };
        let prefactor = (distance - target) * term.fc / f64::max(1.0e-8, distance);
        for k in 0..3 {
            let value = prefactor * (pos[3 * term.i + k] - pos[3 * term.j + k]);
            grad[3 * term.i + k] += value;
            grad[3 * term.j + k] -= value;
        }
    }
}

/// `ForceField::distance2`: the pair in ascending index order, summed
/// coordinate by coordinate (`res += d * d`, fused on RDKit's arm64 wheels).
fn ff_distance2(pos: &[f64], i: usize, j: usize) -> f64 {
    let d = sub(pt(pos, i.min(j)), pt(pos, i.max(j)));
    fmadd(d[2], d[2], fmadd(d[1], d[1], d[0] * d[0]))
}

/// `ForceField::distance`.
fn ff_distance(pos: &[f64], i: usize, j: usize) -> f64 {
    ff_distance2(pos, i, j).sqrt()
}

/// `MMFF::EleContrib::getGrad` with `dielModel` 1 (CONSTANT) and no 1-4
/// scaling.
fn electrostatic_gradients(terms: &[EleC], pos: &[f64], grad: &mut [f64]) {
    for term in terms {
        let dist = ff_distance(pos, term.i, term.j);
        let mut corr_dist = dist + 0.05;
        corr_dist *= corr_dist;
        let de_dr = -332.0716 * 1.0 * term.charge_term / corr_dist * 1.0;
        for k in 0..3 {
            let value = if dist > 0.0 {
                de_dr * (pos[3 * term.i + k] - pos[3 * term.j + k]) / dist
            } else {
                0.02
            };
            grad[3 * term.i + k] += value;
            grad[3 * term.j + k] -= value;
        }
    }
}

pub(super) fn linear_angle_value(points: [[f64; 3]; 3], force_constant: f64) -> (f64, [f64; 9]) {
    let pos: [f64; 9] = std::array::from_fn(|i| points[i / 3][i % 3]);
    let term = AngleC {
        idx: [0, 1, 2],
        min_angle: 179.0,
        max_angle: 180.0,
        fc: force_constant,
    };
    let deviation = angle_term(angle_deg(&pos, term.idx), &term);
    let energy = term.fc * deviation * deviation;
    let mut grad = [0.0; 9];
    angle_gradients(&[term], &pos, &mut grad);
    (energy, grad)
}

fn angle_gradients(terms: &[AngleC], pos: &[f64], grad: &mut [f64]) {
    for term in terms {
        let [p1, p2, p3] = term.idx.map(|i| pt(pos, i));
        let r = [sub(p1, p2), sub(p3, p2)];
        let lengths = [
            f64::max(1.0e-5, len_sq(r[0])),
            f64::max(1.0e-5, len_sq(r[1])),
        ];
        let cosine = (dot(r[0], r[1]) / (lengths[0] * lengths[1]).sqrt()).clamp(-1.0, 1.0);
        let de_dtheta = 2.0 * RAD2DEG * term.fc * angle_term(RAD2DEG * cosine.acos(), term);
        let normal = cross(r[1], r[0]);
        let prefactor = de_dtheta / f64::max(1.0e-5, length(normal));
        let scales = [-prefactor / lengths[0], prefactor / lengths[1]];
        let d0 = cross(r[0], normal).map(|value| value * scales[0]);
        let d2 = cross(r[1], normal).map(|value| value * scales[1]);
        let d1 = [-d0[0] - d2[0], -d0[1] - d2[1], -d0[2] - d2[2]];
        for (atom, delta) in term.idx.iter().zip([d0, d1, d2]) {
            grad[3 * atom] += delta[0];
            grad[3 * atom + 1] += delta[1];
            grad[3 * atom + 2] += delta[2];
        }
    }
}

fn angle_deg(pos: &[f64], idx: [usize; 3]) -> f64 {
    let [p1, p2, p3] = idx.map(|i| pt(pos, i));
    let r = [sub(p1, p2), sub(p3, p2)];
    let rl = [
        f64::max(1.0e-5, len_sq(r[0])),
        f64::max(1.0e-5, len_sq(r[1])),
    ];
    let cos_t = (dot(r[0], r[1]) / (rl[0] * rl[1]).sqrt()).clamp(-1.0, 1.0);
    RAD2DEG * cos_t.acos()
}

fn angle_term(angle: f64, c: &AngleC) -> f64 {
    if angle < c.min_angle {
        angle - c.min_angle
    } else if angle > c.max_angle {
        angle - c.max_angle
    } else {
        0.0
    }
}

/// `MMFF::Utils::calcTorsionGrad`.
pub(super) fn torsion_grad(
    r: &[P3; 4],
    t: &[P3; 2],
    d: &[f64; 2],
    idx: [usize; 4],
    grad: &mut [f64],
    sin_term: f64,
    cos_phi: f64,
) {
    let (x, y, z) = (0, 1, 2);
    // As clang contracts RDKit's expressions on its arm64 wheels:
    // `p - c * q` is `fma(-c, q, p)`, `a * b - c * d` is `fma(a, b, -(c * d))`,
    // a sum of products fuses each later product into the running sum, and
    // `g += s * v` is `fma(s, v, g)`. `fmadd` is a plain multiply-add elsewhere.
    let dc = [
        1.0 / d[0] * fmadd(-cos_phi, t[0][x], t[1][x]),
        1.0 / d[0] * fmadd(-cos_phi, t[0][y], t[1][y]),
        1.0 / d[0] * fmadd(-cos_phi, t[0][z], t[1][z]),
        1.0 / d[1] * fmadd(-cos_phi, t[1][x], t[0][x]),
        1.0 / d[1] * fmadd(-cos_phi, t[1][y], t[0][y]),
        1.0 / d[1] * fmadd(-cos_phi, t[1][z], t[0][z]),
    ];
    let two = |a: f64, b: f64, c: f64, e: f64| fmadd(a, b, -(c * e));
    let four = |p: [f64; 8]| {
        let s = fmadd(p[0], p[1], p[2] * p[3]);
        fmadd(p[6], p[7], fmadd(p[4], p[5], s))
    };
    let g = |k: usize, c: usize| 3 * idx[k] + c;
    let mut add = |k: usize, c: usize, v: f64| {
        let gi = g(k, c);
        grad[gi] = fmadd(sin_term, v, grad[gi]);
    };
    add(0, 0, two(dc[2], r[1][y], dc[1], r[1][z]));
    add(0, 1, two(dc[0], r[1][z], dc[2], r[1][x]));
    add(0, 2, two(dc[1], r[1][x], dc[0], r[1][y]));

    add(
        1,
        0,
        four([
            dc[1],
            r[1][z] - r[0][z],
            dc[2],
            r[0][y] - r[1][y],
            dc[4],
            -r[3][z],
            dc[5],
            r[3][y],
        ]),
    );
    add(
        1,
        1,
        four([
            dc[0],
            r[0][z] - r[1][z],
            dc[2],
            r[1][x] - r[0][x],
            dc[3],
            r[3][z],
            dc[5],
            -r[3][x],
        ]),
    );
    add(
        1,
        2,
        four([
            dc[0],
            r[1][y] - r[0][y],
            dc[1],
            r[0][x] - r[1][x],
            dc[3],
            -r[3][y],
            dc[4],
            r[3][x],
        ]),
    );

    add(
        2,
        0,
        four([
            dc[1],
            r[0][z],
            dc[2],
            -r[0][y],
            dc[4],
            r[3][z] - r[2][z],
            dc[5],
            r[2][y] - r[3][y],
        ]),
    );
    add(
        2,
        1,
        four([
            dc[0],
            -r[0][z],
            dc[2],
            r[0][x],
            dc[3],
            r[2][z] - r[3][z],
            dc[5],
            r[3][x] - r[2][x],
        ]),
    );
    add(
        2,
        2,
        four([
            dc[0],
            r[0][y],
            dc[1],
            -r[0][x],
            dc[3],
            r[3][y] - r[2][y],
            dc[4],
            r[2][x] - r[3][x],
        ]),
    );

    add(3, 0, two(dc[4], r[2][z], dc[5], r[2][y]));
    add(3, 1, two(dc[5], r[2][x], dc[3], r[2][z]));
    add(3, 2, two(dc[3], r[2][y], dc[4], r[2][x]));
}

/// UFF `calcInversionCoefficientsAndForceConstant` for C/N/O centres.
fn inversion(idx: [usize; 4], z: usize, c_bound_to_o: bool, scale: f64) -> Inversion {
    debug_assert!(matches!(z, 6..=8));
    let res = (if c_bound_to_o { 50.0 } else { 6.0 }) / 3.0;
    Inversion {
        idx,
        c0: 1.0,
        c1: -1.0,
        c2: 0.0,
        force_constant: res * scale,
    }
}

/// `addImproperTorsionTerms`.
fn improper_terms(improper: &[[usize; 6]], scale: f64, constrained: &mut [bool]) -> Vec<Inversion> {
    let mut out = Vec::new();
    for ia in improper {
        for i in 0..3 {
            let n = match i {
                0 => [0, 1, 2, 3],
                1 => [0, 1, 3, 2],
                _ => [2, 1, 3, 0],
            };
            out.push(inversion(
                [ia[n[0]], ia[n[1]], ia[n[2]], ia[n[3]]],
                ia[4],
                ia[5] != 0,
                scale,
            ));
            constrained[ia[n[1]]] = true;
        }
    }
    out
}

/// `DistGeom::construct3DForceField` (no CPCI). `constrained` is
/// `CrystalFFDetails::constrainedAtoms` (coordMap atoms; empty for none).
pub(crate) fn construct_3d_force_field(
    m: &BoundsMatrix,
    pos: &[f64],
    d: &CrystalFfDetails,
    constrained: &[bool],
    use_basic_knowledge: bool,
) -> Etk3dField {
    construct_3d_force_field_with_exclusions(m, pos, d, constrained, use_basic_knowledge, &[], &[])
}

fn construct_3d_force_field_with_exclusions(
    m: &BoundsMatrix,
    pos: &[f64],
    d: &CrystalFfDetails,
    constrained: &[bool],
    use_basic_knowledge: bool,
    torsion_exclusions: &[[usize; 4]],
    internal_pairs: &[(usize, usize)],
) -> Etk3dField {
    let n = m.num_rows();
    let mut atom_pairs = vec![false; n * n];
    let mut improper_constrained = vec![false; n];
    let mut contribs = Vec::new();
    let mut internal_handled = vec![false; internal_pairs.len()];

    let mut tors = Vec::new();
    for (t, a) in d.exp_torsion_atoms.iter().enumerate() {
        let (i, l) = (a[0], a[3]);
        atom_pairs[i.min(l) * n + i.max(l)] = true;
        let (signs, fc) = d.exp_torsion_angles[t];
        tors.push(Torsion { idx: *a, fc, signs });
    }
    for atoms in torsion_exclusions {
        let (i, l) = (atoms[0], atoms[3]);
        atom_pairs[i.min(l) * n + i.max(l)] = true;
    }
    if !tors.is_empty() {
        contribs.push(Contrib::Torsions(tors));
    }
    if use_basic_knowledge {
        let inv = improper_terms(&d.improper_atoms, 10.0, &mut improper_constrained);
        if !inv.is_empty() {
            contribs.push(Contrib::Inversions(inv));
        }
    }
    let mut d12 = Vec::new();
    for &(i, j) in &d.bonds_angles.bonds {
        atom_pairs[i.min(j) * n + i.max(j)] = true;
        let internal = internal_pairs.binary_search(&(i.min(j), i.max(j))).ok();
        if let Some(index) = internal {
            internal_handled[index] = true;
        }
        let dd = length(sub(pt(pos, i), pt(pos, j)));
        d12.push(DistC {
            i,
            j,
            min_len: internal.map_or(dd - KNOWN_DIST_TOL, |_| m.lower(i, j)),
            max_len: internal.map_or(dd + KNOWN_DIST_TOL, |_| m.upper(i, j)),
            fc: KNOWN_DIST_FORCE_CONSTANT,
        });
    }
    if !d12.is_empty() {
        contribs.push(Contrib::Distances(d12));
    }
    let mut d13 = Vec::new();
    let mut a13 = Vec::new();
    for a in &d.bonds_angles.angles {
        let (i, j, k) = (a[0], a[1], a[2]);
        atom_pairs[i.min(k) * n + i.max(k)] = true;
        let internal = internal_pairs.binary_search(&(i.min(k), i.max(k))).ok();
        if let Some(index) = internal {
            internal_handled[index] = true;
        }
        if internal.is_some() {
            d13.push(DistC {
                i,
                j: k,
                min_len: m.lower(i, k),
                max_len: m.upper(i, k),
                fc: KNOWN_DIST_FORCE_CONSTANT,
            });
        } else if use_basic_knowledge && a[3] != 0 {
            a13.push(AngleC {
                idx: [i, j, k],
                min_angle: 179.0,
                max_angle: 180.0,
                fc: 1.0,
            });
        } else if improper_constrained[j] {
            d13.push(DistC {
                i,
                j: k,
                min_len: m.lower(i, k),
                max_len: m.upper(i, k),
                fc: KNOWN_DIST_FORCE_CONSTANT,
            });
        } else {
            let dd = length(sub(pt(pos, i), pt(pos, k)));
            d13.push(DistC {
                i,
                j: k,
                min_len: dd - KNOWN_DIST_TOL,
                max_len: dd + KNOWN_DIST_TOL,
                fc: KNOWN_DIST_FORCE_CONSTANT,
            });
        }
    }
    if !a13.is_empty() {
        contribs.push(Contrib::Angles(a13));
    }
    if !d13.is_empty() {
        contribs.push(Contrib::Distances(d13));
    }
    add_remaining_distance_terms(
        m,
        pos,
        d,
        constrained,
        internal_pairs,
        &internal_handled,
        &mut atom_pairs,
        &mut contribs,
    );
    Etk3dField { contribs }
}

// Add user-supplied terminal-pair restraints and the remaining distance terms.
fn add_remaining_distance_terms(
    m: &BoundsMatrix,
    pos: &[f64],
    d: &CrystalFfDetails,
    constrained: &[bool],
    internal_pairs: &[(usize, usize)],
    internal_handled: &[bool],
    atom_pairs: &mut [bool],
    contribs: &mut Vec<Contrib>,
) {
    let n = m.num_rows();
    let mut internal_extra = Vec::new();
    for (&(i, j), &handled) in internal_pairs.iter().zip(internal_handled) {
        if !handled {
            atom_pairs[i * n + j] = true;
            internal_extra.push(DistC {
                i,
                j,
                min_len: m.lower(i, j),
                max_len: m.upper(i, j),
                fc: KNOWN_DIST_FORCE_CONSTANT,
            });
        }
    }
    if !internal_extra.is_empty() {
        contribs.push(Contrib::Distances(internal_extra));
    }
    let mut lr = Vec::new();
    for i in 1..n {
        for j in 0..i {
            if !atom_pairs[j * n + i] {
                let mut c = DistC {
                    i,
                    j,
                    min_len: m.lower(i, j),
                    max_len: m.upper(i, j),
                    fc: d.bounds_mat_force_scaling * 10.0,
                };
                if !constrained.is_empty() && constrained[i] && constrained[j] {
                    // Constrained pair: hold the current distance tightly.
                    let dd = length(sub(pt(pos, i), pt(pos, j)));
                    c.min_len = dd - KNOWN_DIST_TOL;
                    c.max_len = dd + KNOWN_DIST_TOL;
                    c.fc = KNOWN_DIST_FORCE_CONSTANT;
                }
                lr.push(c);
            }
        }
    }
    if !lr.is_empty() {
        contribs.push(Contrib::Distances(lr));
    }
}

/// Sequential ETDG minimization of Gaussian, distance and optional basic
/// knowledge terms. Explicit internal-coordinate distance bounds remain soft
/// restraints during this stage; coordinate maps are not supported.
pub(crate) fn minimize_gaussian_etdg(
    pos3: &mut [f64],
    bounds: &BoundsMatrix,
    details: &CrystalFfDetails,
    exclusions: &[[usize; 4]],
    internal_pairs: &[(usize, usize)],
    gaussian: &super::gaussian_torsion_field::GaussianTorsionField,
    force_tol: f64,
    use_basic_knowledge: bool,
    corrected_gradient: bool,
) -> Option<bool> {
    use std::cell::Cell;
    let field = construct_3d_force_field_with_exclusions(
        bounds,
        pos3,
        details,
        &[],
        use_basic_knowledge,
        exclusions,
        internal_pairs,
    );
    let failed = Cell::new(false);
    let evaluate = |pos: &[f64]| {
        let (coords, remainder) = pos.as_chunks::<3>();
        if !remainder.is_empty() {
            return Err(
                super::gaussian_torsion_field::GaussianTorsionFieldError::CoordinateCount {
                    expected: bounds.num_rows(),
                    actual: coords.len() + 1,
                },
            );
        }
        gaussian.evaluate(coords)
    };
    let initial = field.energy(pos3) + evaluate(pos3).ok()?.energy;
    if !initial.is_finite() {
        return None;
    }
    if initial > ERROR_TOL {
        let status = chematic_ff::rdkit_bfgs::bfgs_minimize(
            pos3,
            force_tol,
            300,
            |pos| match evaluate(pos) {
                Ok(gaussian) => {
                    let value = field.energy(pos) + gaussian.energy;
                    if value.is_finite() {
                        value
                    } else {
                        failed.set(true);
                        1e100
                    }
                }
                Err(_) => {
                    failed.set(true);
                    1e100
                }
            },
            |pos, gradient| {
                gradient.fill(0.0);
                field.grad_with_torsion_mode(
                    pos,
                    gradient,
                    if corrected_gradient {
                        TorsionGradientMode::Corrected
                    } else {
                        TorsionGradientMode::Rdkit2026_09
                    },
                );
                match evaluate(pos) {
                    Ok(gaussian) => {
                        for (dst, src) in
                            gradient.iter_mut().zip(gaussian.gradient.iter().flatten())
                        {
                            *dst += src;
                        }
                        if !gradient.iter().all(|v| v.is_finite()) {
                            failed.set(true);
                            gradient.fill(0.0);
                        }
                    }
                    Err(_) => {
                        failed.set(true);
                        gradient.fill(0.0);
                    }
                }
                chematic_ff::rdkit_bfgs::scale_gradient(gradient)
            },
        );
        if failed.get() || status < 0 || !pos3.iter().all(|v| v.is_finite()) {
            return None;
        }
    }
    if use_basic_knowledge {
        let improper = construct_3d_improper_force_field(bounds.num_rows(), details);
        Some(improper.energy(pos3) <= details.improper_atoms.len() as f64 * 0.7)
    } else {
        Some(true)
    }
}

/// `DistGeom::construct3DImproperForceField`.
pub(crate) fn construct_3d_improper_force_field(n: usize, d: &CrystalFfDetails) -> Etk3dField {
    let mut constrained = vec![false; n];
    let mut contribs = Vec::new();
    let inv = improper_terms(&d.improper_atoms, 10.0, &mut constrained);
    if !inv.is_empty() {
        contribs.push(Contrib::Inversions(inv));
    }
    let mut ang = Vec::new();
    for a in &d.bonds_angles.angles {
        if a[3] != 0 {
            ang.push(AngleC {
                idx: [a[0], a[1], a[2]],
                min_angle: 179.0,
                max_angle: 180.0,
                fc: 10.0,
            });
        }
    }
    if !ang.is_empty() {
        contribs.push(Contrib::Angles(ang));
    }
    Etk3dField { contribs }
}

/// `EmbeddingOps::minimizeWithExpTorsions` (ETKDG: useBasicKnowledge).
/// Returns RDKit's planarity verdict, or `None` when RDKit's minimizer throws.
pub(crate) fn minimize_with_exp_torsions(
    pos3: &mut [f64],
    m: &BoundsMatrix,
    d: &CrystalFfDetails,
    force_tol: f64,
    use_basic_knowledge: bool,
    constrained: &[bool],
) -> Option<bool> {
    minimize_with_exp_torsions_mode(
        pos3,
        m,
        d,
        force_tol,
        use_basic_knowledge,
        constrained,
        TorsionGradientMode::Rdkit2026_09,
    )
}

/// ETKDG minimization with the mathematically exact sixth-order torsion
/// gradient. RDKit issue #8715 tracks the legacy expression retained by
/// [`minimize_with_exp_torsions`] for compatibility.
pub(crate) fn minimize_with_exp_torsions_corrected(
    pos3: &mut [f64],
    m: &BoundsMatrix,
    d: &CrystalFfDetails,
    force_tol: f64,
    use_basic_knowledge: bool,
    constrained: &[bool],
) -> Option<bool> {
    minimize_with_exp_torsions_mode(
        pos3,
        m,
        d,
        force_tol,
        use_basic_knowledge,
        constrained,
        TorsionGradientMode::Corrected,
    )
}

/// [`minimize_with_exp_torsions`] with RDKit's `EmbedParameters::CPCI`
/// pairwise charge interactions (`(i, j, charge product)`, sorted by pair as
/// RDKit's `std::map` iterates them). Like RDKit, the charges only enter the
/// ETKDG/KDG stage (`useBasicKnowledge`).
pub(crate) fn minimize_with_exp_torsions_cpci(
    pos3: &mut [f64],
    m: &BoundsMatrix,
    d: &CrystalFfDetails,
    force_tol: f64,
    use_basic_knowledge: bool,
    constrained: &[bool],
    cpci: &[(usize, usize, f64)],
    corrected: bool,
) -> Option<bool> {
    minimize_with_exp_torsions_full(
        pos3,
        m,
        d,
        force_tol,
        use_basic_knowledge,
        constrained,
        if corrected {
            TorsionGradientMode::Corrected
        } else {
            TorsionGradientMode::Rdkit2026_09
        },
        cpci,
    )
}

fn minimize_with_exp_torsions_mode(
    pos3: &mut [f64],
    m: &BoundsMatrix,
    d: &CrystalFfDetails,
    force_tol: f64,
    use_basic_knowledge: bool,
    constrained: &[bool],
    mode: TorsionGradientMode,
) -> Option<bool> {
    minimize_with_exp_torsions_full(
        pos3,
        m,
        d,
        force_tol,
        use_basic_knowledge,
        constrained,
        mode,
        &[],
    )
}

#[allow(clippy::too_many_arguments)]
fn minimize_with_exp_torsions_full(
    pos3: &mut [f64],
    m: &BoundsMatrix,
    d: &CrystalFfDetails,
    force_tol: f64,
    use_basic_knowledge: bool,
    constrained: &[bool],
    mode: TorsionGradientMode,
    cpci: &[(usize, usize, f64)],
) -> Option<bool> {
    let mut field = construct_3d_force_field(m, pos3, d, constrained, use_basic_knowledge);
    // Plain ETDG (`constructPlain3DForceField`) ignores CPCI, as in RDKit.
    if use_basic_knowledge && !cpci.is_empty() {
        field.contribs.push(Contrib::Electrostatics(
            cpci.iter()
                .map(|&(i, j, charge_term)| EleC { i, j, charge_term })
                .collect(),
        ));
    }
    if field.energy(pos3) > ERROR_TOL {
        let status = match mode {
            TorsionGradientMode::Rdkit2026_09 => field.minimize(pos3, 300, force_tol),
            TorsionGradientMode::Corrected => field.minimize_corrected(pos3, 300, force_tol),
        };
        if status < 0 {
            return None;
        }
    }
    if !use_basic_knowledge {
        return Some(true);
    }
    let field2 = construct_3d_improper_force_field(m.num_rows(), d);
    let planarity_tolerance = 0.7;
    Some(field2.energy(pos3) <= d.improper_atoms.len() as f64 * planarity_tolerance)
}

#[cfg(test)]
#[path = "etk/numerical_contract_tests.rs"]
mod numerical_contract_tests;

#[cfg(test)]
#[path = "etk/wheel_torsion_probe.rs"]
mod wheel_torsion_probe;
