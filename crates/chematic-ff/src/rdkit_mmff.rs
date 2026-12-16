//! RDKit's MMFF94 force field and minimizer, operation for operation.
//!
//! [`RdkitMmffField`] holds the terms RDKit 2026.03's
//! `MMFF::constructForceField` builds (bond stretch, angle bend,
//! stretch-bend, out-of-plane, torsion and a combined non-bonded
//! contribution), in RDKit's order and with RDKit's energy and gradient
//! expressions (`Code/ForceField/MMFF/*.cpp`), so energies and gradients
//! reproduce RDKit within platform floating-point tolerance (and are
//! bit-identical on the recorded Linux comparison lane).
//! [`RdkitMmffField::minimize`] is
//! `ForceField::minimize` (`BFGSOpt::minimize` with its line search and
//! RDKit's gradient scaling), so `MMFFOptimizeMolecule` lands on the same
//! coordinates. The MMFF parameters come from chematic's MMFF94 typing.
//! The opt-in [`RdkitMmffField::with_terms_and_partial_charges`] constructor
//! substitutes external electrostatic charges and defines a hybrid model
//! outside the standard-MMFF/default-constructor parity contract.

// RDKit's spelling (`x * -1.0`, `-1. * k`) is kept: those are exact
// negations, so rewriting them would not change any result.
#![allow(clippy::neg_multiply, clippy::type_complexity)]

use crate::rdkit_fp::fmadd;
use crate::rdkit_restraints::ForceFieldRestraints;
use chematic_core::{AtomIdx, BondOrder, Molecule};
use rustc_hash::{FxHashMap, FxHashSet};
use std::cell::RefCell;

mod consistent_optimization;
mod dielectric;
mod nonbonded;
mod pair_terms;
mod partial_charges;
pub use dielectric::MmffDielectricError;
use nonbonded::mmff_nonbonded_terms;
pub use pair_terms::FormalNonbondedTerm;
pub use partial_charges::MmffPartialChargeError;

use crate::mmff94_minimizer::{MinimizerError, rdkit_prepared_parts_typed};
use crate::mmff94_numeric::{
    assign_mmff94_numeric_types_with_view, mmff94_charges_rdkit_order_typed,
};

const MDYNE_A_TO_KCAL_MOL: f64 = 143.9325;
const DEG2RAD: f64 = std::f64::consts::PI / 180.0;
const RAD2DEG: f64 = 180.0 / std::f64::consts::PI;

pub(crate) fn clip_to_one(x: f64) -> f64 {
    x.clamp(-1.0, 1.0)
}

/// `std::max(a, b)`: `b` only when `a < b` (keeps a NaN `a`).
pub(crate) fn smax(a: f64, b: f64) -> f64 {
    if a < b { b } else { a }
}

pub(crate) fn is_double_zero(x: f64) -> bool {
    x < 1.0e-10 && x > -1.0e-10
}

/// Bonded parameters of chematic's prepared MMFF94 model.
pub(crate) struct PreparedParts {
    /// (i, j, r0, kb)
    pub bonds: Vec<(usize, usize, f64, f64)>,
    /// (central atom, koop), one entry per out-of-plane term
    pub oops: Vec<(usize, f64)>,
    /// (i, j, k, l, v1, v2, v3)
    pub torsions: Vec<(usize, usize, usize, usize, f64, f64, f64)>,
}

// ─── Point3D arithmetic as RDKit's `RDGeom::Point3D` ─────────────────────────

#[derive(Clone, Copy, Debug, Default)]
pub(crate) struct P3 {
    pub(crate) x: f64,
    pub(crate) y: f64,
    pub(crate) z: f64,
}

impl P3 {
    pub(crate) fn at(pos: &[f64], i: usize) -> P3 {
        P3 {
            x: pos[3 * i],
            y: pos[3 * i + 1],
            z: pos[3 * i + 2],
        }
    }
    pub(crate) fn sub(self, o: P3) -> P3 {
        P3 {
            x: self.x - o.x,
            y: self.y - o.y,
            z: self.z - o.z,
        }
    }
    pub(crate) fn div(self, v: f64) -> P3 {
        P3 {
            x: self.x / v,
            y: self.y / v,
            z: self.z / v,
        }
    }
    pub(crate) fn neg(self) -> P3 {
        P3 {
            x: self.x * -1.0,
            y: self.y * -1.0,
            z: self.z * -1.0,
        }
    }
    // `dotProduct`, `length` and `crossProduct` as clang contracts them on
    // RDKit's arm64 wheels (`fmadd` is a plain multiply-add elsewhere).
    pub(crate) fn dot(self, o: P3) -> f64 {
        fmadd(self.z, o.z, fmadd(self.x, o.x, self.y * o.y))
    }
    pub(crate) fn length(self) -> f64 {
        self.dot(self).sqrt()
    }
    pub(crate) fn cross(self, o: P3) -> P3 {
        P3 {
            x: fmadd(self.y, o.z, -(self.z * o.y)),
            y: fmadd(-self.x, o.z, self.z * o.x),
            z: fmadd(self.x, o.y, -(self.y * o.x)),
        }
    }
}

/// `ForceField::distance` on a flat position array.
pub(crate) fn distance(pos: &[f64], i: usize, j: usize) -> f64 {
    let (i, j) = if j < i { (j, i) } else { (i, j) };
    let mut res = 0.0;
    for d in 0..3 {
        let t = pos[3 * i + d] - pos[3 * j + d];
        res = fmadd(t, t, res);
    }
    res.sqrt()
}

/// Interatomic distances for the most recently evaluated position in one
/// minimization. RDKit's `ForceField` shares this cache between an energy
/// evaluation and the gradient evaluated immediately afterwards.
struct DistanceCache {
    n: usize,
    point: Vec<f64>,
    values: Vec<f64>,
    generations: Vec<u32>,
    generation: u32,
}

impl DistanceCache {
    fn new(n: usize) -> Self {
        Self {
            n,
            point: Vec::new(),
            values: vec![0.0; n * n],
            generations: vec![0; n * n],
            generation: 1,
        }
    }

    fn prepare(&mut self, pos: &[f64]) {
        let same_point = self.point.len() == pos.len()
            && self
                .point
                .iter()
                .zip(pos)
                .all(|(a, b)| a.to_bits() == b.to_bits());
        if !same_point {
            self.point.clear();
            self.point.extend_from_slice(pos);
            self.generation = self.generation.wrapping_add(1);
            if self.generation == 0 {
                self.generations.fill(0);
                self.generation = 1;
            }
        }
    }

    fn get(&mut self, pos: &[f64], i: usize, j: usize) -> f64 {
        let (i, j) = if j < i { (j, i) } else { (i, j) };
        let index = i * self.n + j;
        if self.generations[index] != self.generation {
            let computed = distance(pos, i, j);
            self.values[index] = computed;
            self.generations[index] = self.generation;
            computed
        } else {
            self.values[index]
        }
    }
}

#[derive(Clone, Copy, Debug)]
struct NonbondedTerm {
    i: usize,
    j: usize,
    /// (R_ij_star, epsilon)
    vdw: Option<(f64, f64)>,
    /// (unscreened charge product, screened chargeTerm, is1_4)
    ele: Option<(f64, f64, bool)>,
}

/// RDKit's MMFF94 force field for one molecule (all atoms, RDKit order).
#[derive(Clone, Debug)]
pub struct RdkitMmffField {
    n: usize,
    bonds: Vec<(usize, usize, f64, f64)>,
    angles: Vec<(usize, usize, usize, f64, f64, bool)>,
    stretch_bends: Vec<(usize, usize, usize, f64, f64, f64, f64, f64)>,
    oops: Vec<(usize, usize, usize, usize, f64)>,
    torsions: Vec<(usize, usize, usize, usize, f64, f64, f64)>,
    nonbonded: Vec<NonbondedTerm>,
    /// Which term classes are included (bond, angle, stbn, oop, torsion,
    /// vdW, electrostatic), as `MMFFMolProperties::SetMMFF*Term`.
    terms: [bool; 7],
    dielectric_constant: f64,
    /// RDKit `MMFFDielectricModel::DISTANCE` (Coulomb term over r², not r).
    distance_dielectric: bool,
    /// Caller-added restraints and fixed points (RDKit constraint contribs).
    restraints: ForceFieldRestraints,
}

/// MMFF parameter set (RDKit `mmffVariant`).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum MmffVariant {
    /// `"MMFF94"`.
    Mmff94,
    /// `"MMFF94s"`: MMFF94 with the MMFF94s out-of-plane and torsion tables.
    Mmff94s,
}

/// Term classes of [`RdkitMmffField`], in RDKit's contribution order.
pub const RDKIT_MMFF_TERMS: [&str; 7] = [
    "bond",
    "angle",
    "stretch_bend",
    "oop",
    "torsion",
    "vdw",
    "ele",
];

/// Diagnostics from one RDKit-compatible MMFF94 minimization.
///
/// [`RdkitMmffField::optimize`] remains the compact compatibility API. Use
/// [`RdkitMmffField::optimize_detailed`] when a caller needs a deterministic
/// convergence signal without evaluating the gradient again.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct RdkitMmffOptimization {
    /// RDKit status: 0 converged, 1 iteration limit, negative on failure.
    pub status: i32,
    /// Energy reported with RDKit's post-minimization distance-cache semantics.
    pub energy: f64,
    /// Completed optimizer iterations; consistent-plane optimization also
    /// counts each accepted gradient repair step.
    pub iterations: u32,
    /// RDKit's normalized gradient convergence test at the returned point.
    ///
    /// This is `None` only when RDKit declares convergence from a tiny
    /// position step before evaluating the gradient at that new point.
    pub final_gradient_test: Option<f64>,
}

/// Result of a cooperatively cancellable MMFF94 optimization.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum RdkitMmffInterruptibleOptimization {
    /// The ordinary optimizer completed, reached its iteration limit or failed.
    Finished(RdkitMmffOptimization),
    /// Cancellation was observed. Coordinates remain at the last accepted point.
    Interrupted {
        completed_iterations: u32,
        /// Energy at the returned coordinates, if already evaluated.
        energy_at_position: Option<f64>,
    },
}

type BondAdjacency = Vec<Vec<(usize, usize)>>;

fn rdkit_adjacency(mol: &Molecule) -> (Vec<chematic_core::BondIdx>, BondAdjacency) {
    let order = rdkit_bond_order_with_added_hs(mol);
    let mut adjacency = vec![Vec::new(); mol.atom_count()];
    for &bond_index in &order {
        let bond = mol.bond(bond_index);
        let (first, second) = (bond.atom1.0 as usize, bond.atom2.0 as usize);
        adjacency[first].push((second, bond_index.0 as usize));
        adjacency[second].push((first, bond_index.0 as usize));
    }
    (order, adjacency)
}

fn mmff_bond_terms(
    mol: &Molecule,
    order: &[chematic_core::BondIdx],
    parts: &PreparedParts,
) -> Vec<(usize, usize, f64, f64)> {
    let parameters: FxHashMap<(usize, usize), (f64, f64)> = parts
        .bonds
        .iter()
        .map(|&(i, j, r0, kb)| ((i.min(j), i.max(j)), (r0, kb)))
        .collect();
    order
        .iter()
        .filter_map(|&bond_index| {
            let bond = mol.bond(bond_index);
            let (i, j) = (bond.atom1.0 as usize, bond.atom2.0 as usize);
            parameters
                .get(&(i.min(j), i.max(j)))
                .map(|&(r0, kb)| (i, j, r0, kb))
        })
        .collect()
}

fn mmff_oop_terms(
    adjacency: &BondAdjacency,
    parts: &PreparedParts,
    types: &[u8],
    mmffs: bool,
) -> Vec<(usize, usize, usize, usize, f64)> {
    let parameters: FxHashMap<usize, f64> = parts.oops.iter().copied().collect();
    let mut terms = Vec::new();
    for center in 0..adjacency.len() {
        if adjacency[center].len() != 3 {
            continue;
        }
        let Some(&base_koop) = parameters.get(&center) else {
            continue;
        };
        let koop = if mmffs {
            let Some(value) = crate::mmff94_energy::mmff94s_oop(
                types[center],
                types[adjacency[center][0].0],
                types[adjacency[center][1].0],
                types[adjacency[center][2].0],
            ) else {
                continue;
            };
            value
        } else {
            base_koop
        };
        let idx = [
            adjacency[center][0].0,
            center,
            adjacency[center][1].0,
            adjacency[center][2].0,
        ];
        for permutation in [[0, 1, 2, 3], [0, 1, 3, 2], [2, 1, 3, 0]] {
            terms.push((
                idx[permutation[0]],
                idx[permutation[1]],
                idx[permutation[2]],
                idx[permutation[3]],
                koop,
            ));
        }
    }
    terms
}

fn mmff_torsion_terms(
    mol: &Molecule,
    view: &Molecule,
    adjacency: &BondAdjacency,
    parts: &PreparedParts,
    types: &[u8],
    mmffs: bool,
) -> Vec<(usize, usize, usize, usize, f64, f64, f64)> {
    let parameters: FxHashMap<(usize, usize, usize, usize), (f64, f64, f64)> = parts
        .torsions
        .iter()
        .flat_map(|&(i, j, k, l, v1, v2, v3)| {
            [((i, j, k, l), (v1, v2, v3)), ((l, k, j, i), (v1, v2, v3))]
        })
        .collect();
    let torsion_end = |atom: usize| {
        adjacency[atom].len() > 1
            && !adjacency[atom].iter().any(|&(_, bond)| {
                mol.bond(chematic_core::BondIdx(bond as u32)).order == BondOrder::Triple
            })
    };
    let sp2_or_sp3 = |atom: usize| {
        let idx = AtomIdx(atom as u32);
        // RDKit treats these stereo-tagged atoms as SP2D, SP3D or SP3D2,
        // none of which is eligible as a central MMFF torsion atom.
        !matches!(
            view.atom(idx).chirality,
            chematic_core::Chirality::SquarePlanar(_)
                | chematic_core::Chirality::SquarePlanarUnnumbered
                | chematic_core::Chirality::TrigonalBipyramidal(_)
                | chematic_core::Chirality::Octahedral(_)
        ) && matches!(
            chematic_smarts::rdkit_hybridization(view, idx),
            Some(2) | Some(3)
        )
    };
    let mut terms = Vec::new();
    let mut seen = FxHashSet::default();
    for j in 0..adjacency.len() {
        if !torsion_end(j) {
            continue;
        }
        for &(k, central_bond) in &adjacency[j] {
            if !torsion_end(k)
                || !seen.insert((j.min(k), j.max(k)))
                || !(sp2_or_sp3(j) && sp2_or_sp3(k))
            {
                continue;
            }
            add_mmff_torsions_for_bond(
                &mut terms,
                view,
                adjacency,
                &parameters,
                types,
                mmffs,
                j,
                k,
                central_bond,
            );
        }
    }
    terms
}

#[allow(clippy::too_many_arguments)]
fn add_mmff_torsions_for_bond(
    terms: &mut Vec<(usize, usize, usize, usize, f64, f64, f64)>,
    view: &Molecule,
    adjacency: &BondAdjacency,
    parameters: &FxHashMap<(usize, usize, usize, usize), (f64, f64, f64)>,
    types: &[u8],
    mmffs: bool,
    j: usize,
    k: usize,
    central_bond: usize,
) {
    for &(i, first_bond) in &adjacency[j] {
        if first_bond == central_bond {
            continue;
        }
        for &(l, second_bond) in &adjacency[k] {
            if second_bond == central_bond || second_bond == first_bond || l == i {
                continue;
            }
            if mmffs {
                if let Some(parameter) = crate::mmff94_minimizer::mmff_torsion_term_params_variant(
                    view, i, j, k, l, types, true,
                ) {
                    terms.push((i, j, k, l, parameter.v1, parameter.v2, parameter.v3));
                }
            } else if let Some(&(v1, v2, v3)) = parameters.get(&(i, j, k, l)) {
                terms.push((i, j, k, l, v1, v2, v3));
            }
        }
    }
}

impl RdkitMmffField {
    /// `MMFFGetMoleculeForceField(mol, MMFFGetMoleculeProperties(mol),
    /// nonBondedThresh, confId, ignoreInterfragInteractions)` with the
    /// conformer `coords` (all atoms of `mol`, which must carry explicit
    /// hydrogens in RDKit `AddHs` order).
    pub fn new(
        mol: &Molecule,
        coords: &[[f64; 3]],
        non_bonded_thresh: f64,
        ignore_interfrag: bool,
    ) -> Result<Self, MinimizerError> {
        Self::with_terms(
            mol,
            coords,
            MmffVariant::Mmff94,
            non_bonded_thresh,
            ignore_interfrag,
            [true; 7],
        )
    }

    /// [`Self::new`] for the given MMFF variant and only the selected term
    /// classes (see [`RDKIT_MMFF_TERMS`]).
    pub fn with_terms(
        mol: &Molecule,
        coords: &[[f64; 3]],
        variant: MmffVariant,
        non_bonded_thresh: f64,
        ignore_interfrag: bool,
        terms: [bool; 7],
    ) -> Result<Self, MinimizerError> {
        Self::prepare(
            mol,
            coords,
            variant,
            non_bonded_thresh,
            ignore_interfrag,
            terms,
            None,
        )
    }

    fn prepare(
        mol: &Molecule,
        coords: &[[f64; 3]],
        variant: MmffVariant,
        non_bonded_thresh: f64,
        ignore_interfrag: bool,
        terms: [bool; 7],
        supplied_charges: Option<&[f64]>,
    ) -> Result<Self, MinimizerError> {
        let mmffs = variant == MmffVariant::Mmff94s;
        let n = mol.atom_count();
        // Type once: the bond/torsion/oop parts, the charges and the angle
        // parts all read the same `assign_mmff94_numeric_types_with_view`.
        let (typed, typed_view) = assign_mmff94_numeric_types_with_view(mol)?;
        let (parts, types, view) = rdkit_prepared_parts_typed(typed, typed_view);
        let (order, adj) = rdkit_adjacency(mol);
        let nbrs: Vec<Vec<usize>> = adj
            .iter()
            .map(|v| v.iter().map(|&(a, _)| a).collect())
            .collect();
        let assigned_charges;
        let charges = match supplied_charges {
            Some(charges) => charges,
            None => {
                assigned_charges = mmff94_charges_rdkit_order_typed(mol, &nbrs, &types, &view);
                &assigned_charges
            }
        };

        let (angles, stretch_bends) =
            crate::mmff94_minimizer::rdkit_angle_parts_typed(&types, &view, &nbrs);
        Ok(RdkitMmffField {
            n,
            bonds: mmff_bond_terms(mol, &order, &parts),
            angles,
            stretch_bends,
            oops: mmff_oop_terms(&adj, &parts, &types, mmffs),
            torsions: mmff_torsion_terms(mol, &view, &adj, &parts, &types, mmffs),
            nonbonded: mmff_nonbonded_terms(
                coords,
                &adj,
                &types,
                charges,
                non_bonded_thresh,
                ignore_interfrag,
                terms,
                supplied_charges.is_some(),
            ),
            terms,
            dielectric_constant: 1.0,
            distance_dielectric: false,
            restraints: ForceFieldRestraints::new(n),
        })
    }

    /// Number of atoms.
    pub fn num_atoms(&self) -> usize {
        self.n
    }

    /// Restraints and fixed points added to this field.
    pub fn restraints(&self) -> &ForceFieldRestraints {
        &self.restraints
    }

    /// Add or clear restraints and fixed points (RDKit `fixedPoints()` and
    /// `MMFFAdd*Constraint`). They apply to every later energy, gradient and
    /// minimization call.
    pub fn restraints_mut(&mut self) -> &mut ForceFieldRestraints {
        &mut self.restraints
    }

    /// `ForceField::calcEnergy(pos)` on a flat `3 * n` position array.
    pub fn energy(&self, pos: &[f64]) -> f64 {
        self.energy_with_distances(pos, pos)
    }

    /// The energy at `pos` with every interatomic distance RDKit takes from
    /// its `ForceField::distance` cache taken at `dpos` instead (see
    /// [`crate::rdkit_bfgs::BfgsOutcome::stale_distance_point`]).
    pub fn energy_with_distances(&self, pos: &[f64], dpos: &[f64]) -> f64 {
        self.energy_with_distance_fn(pos, |i, j| distance(dpos, i, j))
    }

    fn energy_with_distance_fn(
        &self,
        pos: &[f64],
        mut pair_distance: impl FnMut(usize, usize) -> f64,
    ) -> f64 {
        let mut res = 0.0;
        if self.terms[0] && !self.bonds.is_empty() {
            res += self.bond_energy(&mut pair_distance);
        }
        if self.terms[1] && !self.angles.is_empty() {
            res += self.angle_energy(pos, &mut pair_distance);
        }
        if self.terms[2] && !self.stretch_bends.is_empty() {
            res += self.stbn_energy(pos, &mut pair_distance);
        }
        if self.terms[3] && !self.oops.is_empty() {
            res += self.oop_energy(pos);
        }
        if self.terms[4] && !self.torsions.is_empty() {
            res += self.torsion_energy(pos);
        }
        if (self.terms[5] || self.terms[6]) && !self.nonbonded.is_empty() {
            res += self.nonbonded_energy(&mut pair_distance);
        }
        if self.restraints.has_contributions() {
            res += self.restraints.energy(pos);
        }
        res
    }

    /// `ForceField::calcGrad(pos, grad)`: adds every contribution's gradient
    /// to `grad` (unscaled).
    pub fn gradient(&self, pos: &[f64], grad: &mut [f64]) {
        self.gradient_with_distance_fn(pos, grad, false, false, |i, j| distance(pos, i, j));
    }

    /// Evaluate MMFF gradients with a torsion derivative consistent with the
    /// torsion energy away from its zero-plane cutoff. Other terms retain
    /// their RDKit-compatible gradients. Inside that cutoff the torsion
    /// energy is constant and its gradient contribution is zero.
    pub fn gradient_with_consistent_torsions(&self, pos: &[f64], grad: &mut [f64]) {
        self.gradient_with_distance_fn(pos, grad, true, false, |i, j| distance(pos, i, j));
    }

    /// Evaluate torsion and out-of-plane gradients without the compatibility
    /// floors on their plane normals. Other terms keep their existing behavior.
    pub fn gradient_with_consistent_planes(&self, pos: &[f64], grad: &mut [f64]) {
        self.gradient_with_distance_fn(pos, grad, true, true, |i, j| distance(pos, i, j));
    }

    fn gradient_with_distance_fn(
        &self,
        pos: &[f64],
        grad: &mut [f64],
        consistent_torsions: bool,
        consistent_oop: bool,
        mut pair_distance: impl FnMut(usize, usize) -> f64,
    ) {
        if self.terms[0] {
            self.bond_grad(pos, grad, &mut pair_distance);
        }
        if self.terms[1] {
            self.angle_grad(pos, grad, &mut pair_distance);
        }
        if self.terms[2] {
            self.stbn_grad(pos, grad, &mut pair_distance);
        }
        if self.terms[3] {
            self.oop_grad(pos, grad, consistent_oop);
        }
        if self.terms[4] {
            self.torsion_grad(pos, grad, consistent_torsions);
        }
        if self.terms[5] || self.terms[6] {
            self.nonbonded_grad(pos, grad, &mut pair_distance);
        }
        if !self.restraints.is_empty() {
            self.restraints.add_gradient(pos, grad, &mut pair_distance);
            self.restraints.zero_fixed_points(grad);
        }
    }

    // ─── Bond stretch ────────────────────────────────────────────────────────

    fn bond_energy(&self, pair_distance: &mut impl FnMut(usize, usize) -> f64) -> f64 {
        let c1 = MDYNE_A_TO_KCAL_MOL;
        let cs = -2.0;
        let c3 = 7.0 / 12.0;
        let mut sum = 0.0;
        for &(i, j, r0, kb) in &self.bonds {
            let dist_term = pair_distance(i, j) - r0;
            let dist_term2 = dist_term * dist_term;
            sum += 0.5
                * c1
                * kb
                * dist_term2
                * fmadd(c3 * cs * cs, dist_term2, fmadd(cs, dist_term, 1.0));
        }
        sum
    }

    fn bond_grad(
        &self,
        pos: &[f64],
        grad: &mut [f64],
        pair_distance: &mut impl FnMut(usize, usize) -> f64,
    ) {
        let cs = -2.0;
        let c1 = MDYNE_A_TO_KCAL_MOL;
        let c3 = 7.0 / 12.0;
        for &(i, j, r0, kb) in &self.bonds {
            let dist = pair_distance(i, j);
            let dist_term = dist - r0;
            let de_dr = c1
                * kb
                * dist_term
                * fmadd(
                    2.0 * c3 * cs * cs * dist_term,
                    dist_term,
                    fmadd(1.5 * cs, dist_term, 1.0),
                );
            for d in 0..3 {
                let dgrad = if dist > 0.0 {
                    de_dr * (pos[3 * i + d] - pos[3 * j + d]) / dist
                } else {
                    kb * 0.01
                };
                grad[3 * i + d] += dgrad;
                grad[3 * j + d] -= dgrad;
            }
        }
    }

    // ─── Angle bend ──────────────────────────────────────────────────────────

    fn angle_energy(
        &self,
        pos: &[f64],
        pair_distance: &mut impl FnMut(usize, usize) -> f64,
    ) -> f64 {
        let mut res = 0.0;
        for &(i, j, k, theta0, ka, linear) in &self.angles {
            let dist1 = pair_distance(i, j);
            let dist2 = pair_distance(j, k);
            let (p1, p2, p3) = (P3::at(pos, i), P3::at(pos, j), P3::at(pos, k));
            let cos_theta = clip_to_one(p1.sub(p2).dot(p3.sub(p2)) / (dist1 * dist2));
            res += angle_bend_energy(theta0, ka, linear, cos_theta);
        }
        res
    }

    fn angle_grad(
        &self,
        pos: &[f64],
        grad: &mut [f64],
        pair_distance: &mut impl FnMut(usize, usize) -> f64,
    ) {
        for &(i, j, k, theta0, ka, linear) in &self.angles {
            let dist = [pair_distance(i, j), pair_distance(j, k)];
            let (p1, p2, p3) = (P3::at(pos, i), P3::at(pos, j), P3::at(pos, k));
            let r = [p1.sub(p2).div(dist[0]), p3.sub(p2).div(dist[1])];
            let cos_theta = clip_to_one(r[0].dot(r[1]));
            let sin_theta_sq = fmadd(-cos_theta, cos_theta, 1.0);
            let sin_theta = smax(
                if sin_theta_sq > 0.0 {
                    sin_theta_sq.sqrt()
                } else {
                    0.0
                },
                1.0e-8,
            );
            let angle_term = fmadd(RAD2DEG, cos_theta.acos(), -theta0);
            let cb = -0.006981317;
            let c2 = MDYNE_A_TO_KCAL_MOL * DEG2RAD * DEG2RAD;
            let de_dtheta = if linear {
                -MDYNE_A_TO_KCAL_MOL * ka * sin_theta
            } else {
                RAD2DEG * c2 * ka * angle_term * fmadd(1.5 * cb, angle_term, 1.0)
            };
            let dcos = [
                1.0 / dist[0] * fmadd(-cos_theta, r[0].x, r[1].x),
                1.0 / dist[0] * fmadd(-cos_theta, r[0].y, r[1].y),
                1.0 / dist[0] * fmadd(-cos_theta, r[0].z, r[1].z),
                1.0 / dist[1] * fmadd(-cos_theta, r[1].x, r[0].x),
                1.0 / dist[1] * fmadd(-cos_theta, r[1].y, r[0].y),
                1.0 / dist[1] * fmadd(-cos_theta, r[1].z, r[0].z),
            ];
            for d in 0..3 {
                grad[3 * i + d] += de_dtheta * dcos[d] / (-sin_theta);
            }
            for d in 0..3 {
                grad[3 * j + d] += de_dtheta * (-dcos[d] - dcos[d + 3]) / (-sin_theta);
            }
            for d in 0..3 {
                grad[3 * k + d] += de_dtheta * dcos[d + 3] / (-sin_theta);
            }
        }
    }

    // ─── Stretch-bend ────────────────────────────────────────────────────────

    fn stbn_energy(&self, pos: &[f64], pair_distance: &mut impl FnMut(usize, usize) -> f64) -> f64 {
        let mut total = 0.0;
        for &(i, j, k, r1, r2, theta0, k1, k2) in &self.stretch_bends {
            let dist1 = pair_distance(i, j);
            let dist2 = pair_distance(j, k);
            let (p1, p2, p3) = (P3::at(pos, i), P3::at(pos, j), P3::at(pos, k));
            let cos_theta = clip_to_one(p1.sub(p2).dot(p3.sub(p2)) / (dist1 * dist2));
            let delta_theta = fmadd(RAD2DEG, cos_theta.acos(), -theta0);
            let factor = MDYNE_A_TO_KCAL_MOL * DEG2RAD * delta_theta;
            let e1 = factor * k1 * (dist1 - r1);
            let e2 = factor * k2 * (dist2 - r2);
            total += e1 + e2;
        }
        total
    }

    fn stbn_grad(
        &self,
        pos: &[f64],
        grad: &mut [f64],
        pair_distance: &mut impl FnMut(usize, usize) -> f64,
    ) {
        for &(i, j, k, rest1, rest2, theta0, fc1, fc2) in &self.stretch_bends {
            let dist1 = pair_distance(i, j);
            let dist2 = pair_distance(j, k);
            let (p1, p2, p3) = (P3::at(pos, i), P3::at(pos, j), P3::at(pos, k));
            let p12 = p1.sub(p2).div(dist1);
            let p32 = p3.sub(p2).div(dist2);
            let c5 = MDYNE_A_TO_KCAL_MOL * DEG2RAD;
            let cos_theta = clip_to_one(p12.dot(p32));
            let sin_theta_sq = fmadd(-cos_theta, cos_theta, 1.0);
            let sin_theta = smax(sin_theta_sq.sqrt(), 1.0e-8);
            let angle_term = fmadd(RAD2DEG, cos_theta.acos(), -theta0);
            let dist_term = RAD2DEG * fmadd(fc1, dist1 - rest1, fc2 * (dist2 - rest2));
            let p12 = [p12.x, p12.y, p12.z];
            let p32 = [p32.x, p32.y, p32.z];
            let dcos1: [f64; 3] =
                std::array::from_fn(|c| 1.0 / dist1 * fmadd(-cos_theta, p12[c], p32[c]));
            let dcos2: [f64; 3] =
                std::array::from_fn(|c| 1.0 / dist2 * fmadd(-cos_theta, p32[c], p12[c]));
            // As clang contracts RDKit's expressions on its arm64 wheels
            // (`fmadd` is a plain multiply-add elsewhere).
            for c in 0..3 {
                let first = fmadd(
                    p12[c] * fc1,
                    angle_term,
                    dcos1[c] / (-sin_theta) * dist_term,
                );
                grad[3 * i + c] = fmadd(c5, first, grad[3 * i + c]);
                let middle = fmadd(
                    fmadd(-p12[c], fc1, -(p32[c] * fc2)),
                    angle_term,
                    (-dcos1[c] - dcos2[c]) / (-sin_theta) * dist_term,
                );
                grad[3 * j + c] = fmadd(c5, middle, grad[3 * j + c]);
                let last = fmadd(
                    p32[c] * fc2,
                    angle_term,
                    dcos2[c] / (-sin_theta) * dist_term,
                );
                grad[3 * k + c] = fmadd(c5, last, grad[3 * k + c]);
            }
        }
    }

    // ─── Out-of-plane bend ───────────────────────────────────────────────────

    fn oop_energy(&self, pos: &[f64]) -> f64 {
        let mut total = 0.0;
        let c2 = MDYNE_A_TO_KCAL_MOL * DEG2RAD * DEG2RAD;
        for &(i, j, k, l, koop) in &self.oops {
            let (ip, jp, kp, lp) = (
                P3::at(pos, i),
                P3::at(pos, j),
                P3::at(pos, k),
                P3::at(pos, l),
            );
            let mut rji = ip.sub(jp);
            let mut rjk = kp.sub(jp);
            let mut rjl = lp.sub(jp);
            rji = rji.div(rji.length());
            rjk = rjk.div(rjk.length());
            rjl = rjl.div(rjl.length());
            let mut nv = rji.cross(rjk);
            nv = nv.div(nv.length());
            let sin_chi = clip_to_one(nv.dot(rjl));
            let chi = RAD2DEG * sin_chi.asin();
            total += 0.5 * c2 * koop * chi * chi;
        }
        total
    }

    fn oop_grad(&self, pos: &[f64], grad: &mut [f64], consistent: bool) {
        let c2 = MDYNE_A_TO_KCAL_MOL * DEG2RAD * DEG2RAD;
        for &(i, j, k, l, koop) in &self.oops {
            let (ip, jp, kp, lp) = (
                P3::at(pos, i),
                P3::at(pos, j),
                P3::at(pos, k),
                P3::at(pos, l),
            );
            let mut rji = ip.sub(jp);
            let mut rjk = kp.sub(jp);
            let mut rjl = lp.sub(jp);
            let dji = rji.length();
            let djk = rjk.length();
            let djl = rjl.length();
            if is_double_zero(dji) || is_double_zero(djk) || is_double_zero(djl) {
                continue;
            }
            rji = rji.div(dji);
            rjk = rjk.div(djk);
            rjl = rjl.div(djl);
            let mut nv = rji.neg().cross(rjk);
            nv = nv.div(nv.length());
            let sin_chi = clip_to_one(rjl.dot(nv));
            let cos_chi_sq = fmadd(-sin_chi, sin_chi, 1.0);
            let cos_chi = smax(
                if cos_chi_sq > 0.0 {
                    cos_chi_sq.sqrt()
                } else {
                    0.0
                },
                1.0e-8,
            );
            let chi = RAD2DEG * sin_chi.asin();
            let cos_theta = clip_to_one(rji.dot(rjk));
            let sin_theta_sq = if consistent {
                let cross = rji.cross(rjk);
                cross.dot(cross)
            } else {
                smax(fmadd(-cos_theta, cos_theta, 1.0), 1.0e-8)
            };
            let sin_theta = if consistent {
                sin_theta_sq.sqrt()
            } else {
                smax(
                    if sin_theta_sq > 0.0 {
                        sin_theta_sq.sqrt()
                    } else {
                        0.0
                    },
                    1.0e-8,
                )
            };
            let de_dchi = RAD2DEG * c2 * koop * chi;
            let t1 = rjl.cross(rjk);
            let t2 = rji.cross(rjl);
            let t3 = rjk.cross(rji);
            let term1 = cos_chi * sin_theta;
            let term2 = sin_chi / (cos_chi * sin_theta_sq);
            // `a / t1 - (b - c * cos) * t2` as clang contracts it on RDKit's
            // arm64 wheels (`fmadd` is a plain multiply-add elsewhere).
            let tg = |a: f64, b: f64, c: f64, d: f64| {
                fmadd(-fmadd(-c, cos_theta, b), term2, a / term1) / d
            };
            let tg1 = [
                tg(t1.x, rji.x, rjk.x, dji),
                tg(t1.y, rji.y, rjk.y, dji),
                tg(t1.z, rji.z, rjk.z, dji),
            ];
            let tg3 = [
                tg(t2.x, rjk.x, rji.x, djk),
                tg(t2.y, rjk.y, rji.y, djk),
                tg(t2.z, rjk.z, rji.z, djk),
            ];
            let tg4 = [
                (t3.x / term1 - rjl.x * sin_chi / cos_chi) / djl,
                (t3.y / term1 - rjl.y * sin_chi / cos_chi) / djl,
                (t3.z / term1 - rjl.z * sin_chi / cos_chi) / djl,
            ];
            for d in 0..3 {
                grad[3 * i + d] = fmadd(de_dchi, tg1[d], grad[3 * i + d]);
                grad[3 * j + d] = fmadd(-de_dchi, tg1[d] + tg3[d] + tg4[d], grad[3 * j + d]);
                grad[3 * k + d] = fmadd(de_dchi, tg3[d], grad[3 * k + d]);
                grad[3 * l + d] = fmadd(de_dchi, tg4[d], grad[3 * l + d]);
            }
        }
    }

    // ─── Torsion ─────────────────────────────────────────────────────────────

    fn torsion_energy(&self, pos: &[f64]) -> f64 {
        let mut total = 0.0;
        for &(i, j, k, l, v1, v2, v3) in &self.torsions {
            let (ip, jp, kp, lp) = (
                P3::at(pos, i),
                P3::at(pos, j),
                P3::at(pos, k),
                P3::at(pos, l),
            );
            let r1 = ip.sub(jp);
            let r2 = kp.sub(jp);
            let r3 = jp.sub(kp);
            let r4 = lp.sub(kp);
            let t1 = r1.cross(r2);
            let t2 = r3.cross(r4);
            let t1_len = t1.length();
            let t2_len = t2.length();
            let cos_phi = if is_double_zero(t1_len) || is_double_zero(t2_len) {
                0.0
            } else {
                clip_to_one(t1.dot(t2) / (t1_len * t2_len))
            };
            let cos2 = fmadd(2.0 * cos_phi, cos_phi, -1.0);
            let cos3 = cos_phi * fmadd(2.0, cos2, -1.0);
            total += 0.5 * fmadd(v3, 1.0 + cos3, fmadd(v1, 1.0 + cos_phi, v2 * (1.0 - cos2)));
        }
        total
    }

    fn torsion_grad(&self, pos: &[f64], grad: &mut [f64], consistent: bool) {
        for &(i, j, k, l, v1, v2, v3) in &self.torsions {
            let (p1, p2, p3, p4) = (
                P3::at(pos, i),
                P3::at(pos, j),
                P3::at(pos, k),
                P3::at(pos, l),
            );
            // ForceFieldsHelper::computeDihedral
            let r0 = p1.sub(p2);
            let r1 = p3.sub(p2);
            let r2 = r1.neg();
            let r3 = p4.sub(p3);
            let mut t0 = r0.cross(r1);
            let mut t1 = r2.cross(r3);
            if consistent && (is_double_zero(t0.length()) || is_double_zero(t1.length())) {
                continue;
            }
            let d0 = if consistent {
                t0.length()
            } else {
                smax(t0.length(), 1.0e-5)
            };
            t0 = t0.div(d0);
            let d1 = if consistent {
                t1.length()
            } else {
                smax(t1.length(), 1.0e-5)
            };
            t1 = t1.div(d1);
            let dp = t0.dot(t1);
            let cos_phi = smax(-1.0, if 1.0 < dp { 1.0 } else { dp });
            let sin_phi_sq = fmadd(-cos_phi, cos_phi, 1.0);
            let sin_phi = if sin_phi_sq > 0.0 {
                sin_phi_sq.sqrt()
            } else {
                0.0
            };
            let sin2 = 2.0 * sin_phi * cos_phi;
            let sin3 = fmadd(3.0, sin_phi, -(4.0 * sin_phi * sin_phi_sq));
            let de_dphi = 0.5 * fmadd(-(3.0 * v3), sin3, fmadd(-v1, sin_phi, 2.0 * v2 * sin2));
            let sin_term = if consistent {
                0.5 * (v1 - 4.0 * v2 * cos_phi + v3 * (12.0 * cos_phi * cos_phi - 3.0))
            } else {
                -de_dphi
                    * (if is_double_zero(sin_phi) {
                        1.0 / cos_phi
                    } else {
                        1.0 / sin_phi
                    })
            };
            // `MMFF::Utils::calcTorsionGrad` as clang contracts it on RDKit's
            // arm64 wheels (`fmadd` is a plain multiply-add elsewhere).
            let dc = [
                1.0 / d0 * fmadd(-cos_phi, t0.x, t1.x),
                1.0 / d0 * fmadd(-cos_phi, t0.y, t1.y),
                1.0 / d0 * fmadd(-cos_phi, t0.z, t1.z),
                1.0 / d1 * fmadd(-cos_phi, t1.x, t0.x),
                1.0 / d1 * fmadd(-cos_phi, t1.y, t0.y),
                1.0 / d1 * fmadd(-cos_phi, t1.z, t0.z),
            ];
            let r = [r0, r1, r2, r3];
            let two = |a: f64, b: f64, c: f64, e: f64| fmadd(a, b, -(c * e));
            let four = |p: [f64; 8]| {
                let s = fmadd(p[0], p[1], p[2] * p[3]);
                fmadd(p[6], p[7], fmadd(p[4], p[5], s))
            };
            let mut add = |at: usize, v: f64| grad[at] = fmadd(sin_term, v, grad[at]);
            add(3 * i, two(dc[2], r[1].y, dc[1], r[1].z));
            add(3 * i + 1, two(dc[0], r[1].z, dc[2], r[1].x));
            add(3 * i + 2, two(dc[1], r[1].x, dc[0], r[1].y));
            add(
                3 * j,
                four([
                    dc[1],
                    r[1].z - r[0].z,
                    dc[2],
                    r[0].y - r[1].y,
                    dc[4],
                    -r[3].z,
                    dc[5],
                    r[3].y,
                ]),
            );
            add(
                3 * j + 1,
                four([
                    dc[0],
                    r[0].z - r[1].z,
                    dc[2],
                    r[1].x - r[0].x,
                    dc[3],
                    r[3].z,
                    dc[5],
                    -r[3].x,
                ]),
            );
            add(
                3 * j + 2,
                four([
                    dc[0],
                    r[1].y - r[0].y,
                    dc[1],
                    r[0].x - r[1].x,
                    dc[3],
                    -r[3].y,
                    dc[4],
                    r[3].x,
                ]),
            );
            add(
                3 * k,
                four([
                    dc[1],
                    r[0].z,
                    dc[2],
                    -r[0].y,
                    dc[4],
                    r[3].z - r[2].z,
                    dc[5],
                    r[2].y - r[3].y,
                ]),
            );
            add(
                3 * k + 1,
                four([
                    dc[0],
                    -r[0].z,
                    dc[2],
                    r[0].x,
                    dc[3],
                    r[2].z - r[3].z,
                    dc[5],
                    r[3].x - r[2].x,
                ]),
            );
            add(
                3 * k + 2,
                four([
                    dc[0],
                    r[0].y,
                    dc[1],
                    -r[0].x,
                    dc[3],
                    r[3].y - r[2].y,
                    dc[4],
                    r[2].x - r[3].x,
                ]),
            );
            add(3 * l, two(dc[4], r[2].z, dc[5], r[2].y));
            add(3 * l + 1, two(dc[5], r[2].x, dc[3], r[2].z));
            add(3 * l + 2, two(dc[3], r[2].y, dc[4], r[2].x));
        }
    }

    // ─── Non-bonded (van der Waals + electrostatics) ─────────────────────────

    fn nonbonded_energy(&self, pair_distance: &mut impl FnMut(usize, usize) -> f64) -> f64 {
        let mut sum = 0.0;
        for t in &self.nonbonded {
            let dist = pair_distance(t.i, t.j);
            if let Some((r_star, well)) = t.vdw {
                sum += vdw_energy(dist, r_star, well);
            }
            if let Some((_, charge_term, is14)) = t.ele {
                let mut corr_dist = dist + 0.05;
                if self.distance_dielectric {
                    corr_dist *= corr_dist;
                }
                sum += 332.0716 * charge_term / corr_dist * (if is14 { 0.75 } else { 1.0 });
            }
        }
        sum
    }

    fn nonbonded_grad(
        &self,
        pos: &[f64],
        grad: &mut [f64],
        pair_distance: &mut impl FnMut(usize, usize) -> f64,
    ) {
        let vdw1 = 1.07;
        let vdw1m1 = vdw1 - 1.0;
        let vdw2 = 1.12;
        let vdw2m1 = vdw2 - 1.0;
        let vdw2t7 = vdw2 * 7.0;
        for t in &self.nonbonded {
            let dist = pair_distance(t.i, t.j);
            if dist <= 0.0 {
                // RDKit returns from the whole gradient here.
                if let Some((r_star, _)) = t.vdw {
                    for d in 0..3 {
                        grad[3 * t.i + d] += r_star * 0.01;
                        grad[3 * t.j + d] -= r_star * 0.01;
                    }
                }
                if t.ele.is_some() {
                    for d in 0..3 {
                        grad[3 * t.i + d] += 0.02;
                        grad[3 * t.j + d] -= 0.02;
                    }
                }
                return;
            }
            let mut vdw_grad = 0.0;
            let mut ele_grad = 0.0;
            if let Some((r_star, well)) = t.vdw {
                let q = dist / r_star;
                let q2 = q * q;
                let q6 = q2 * q2 * q2;
                let q7 = q6 * q;
                let q7pvdw2m1 = q7 + vdw2m1;
                let tt = vdw1 / (q + vdw1 - 1.0);
                let t2 = tt * tt;
                let t7 = t2 * t2 * t2 * tt;
                let de_dr = well / r_star
                    * t7
                    * (-vdw2t7 * q6 / (q7pvdw2m1 * q7pvdw2m1)
                        + ((-vdw2t7 / q7pvdw2m1 + 14.0) / (q + vdw1m1)));
                vdw_grad = de_dr / dist;
            }
            if let Some((_, charge_term, is14)) = t.ele {
                let mut corr_dist = dist + 0.05;
                let model = if self.distance_dielectric {
                    corr_dist = corr_dist * (corr_dist * corr_dist);
                    2.0
                } else {
                    corr_dist *= corr_dist;
                    1.0
                };
                let de_dr =
                    -332.0716 * model * charge_term / corr_dist * (if is14 { 0.75 } else { 1.0 });
                ele_grad = de_dr / dist;
            }
            let de_dr = vdw_grad + ele_grad;
            for d in 0..3 {
                let dgrad = de_dr * (pos[3 * t.i + d] - pos[3 * t.j + d]);
                grad[3 * t.i + d] += dgrad;
                grad[3 * t.j + d] -= dgrad;
            }
        }
    }

    // ─── Minimizer ───────────────────────────────────────────────────────────

    fn cached_energy(&self, pos: &[f64], cache: &RefCell<DistanceCache>) -> f64 {
        let mut cache = cache.borrow_mut();
        cache.prepare(pos);
        self.energy_with_distance_fn(pos, |i, j| cache.get(pos, i, j))
    }

    fn cached_scaled_gradient(
        &self,
        pos: &[f64],
        grad: &mut [f64],
        cache: &RefCell<DistanceCache>,
    ) -> f64 {
        for g in grad.iter_mut() {
            *g = 0.0;
        }
        let mut cache = cache.borrow_mut();
        cache.prepare(pos);
        self.gradient_with_distance_fn(pos, grad, false, false, |i, j| cache.get(pos, i, j));
        crate::rdkit_bfgs::scale_gradient(grad)
    }

    /// `ForceField::minimize(maxIts, forceTol, energyTol)` from the flat
    /// positions `pos` (updated in place): `BFGSOpt::minimize`. Returns
    /// RDKit's status (0 converged, 1 more iterations needed).
    pub fn minimize(&self, pos: &mut [f64], max_its: u32, force_tol: f64) -> i32 {
        if self.is_empty() {
            return 0;
        }
        let cache = RefCell::new(DistanceCache::new(self.n));
        crate::rdkit_bfgs::bfgs_minimize(
            pos,
            force_tol,
            max_its,
            |p| self.cached_energy(p, &cache),
            |p, g| self.cached_scaled_gradient(p, g, &cache),
        )
    }

    fn is_empty(&self) -> bool {
        let any_nb = (self.terms[5] || self.terms[6]) && !self.nonbonded.is_empty();
        !((self.terms[0] && !self.bonds.is_empty())
            || (self.terms[1] && !self.angles.is_empty())
            || (self.terms[2] && !self.stretch_bends.is_empty())
            || (self.terms[3] && !self.oops.is_empty())
            || (self.terms[4] && !self.torsions.is_empty())
            || any_nb
            || self.restraints.has_contributions())
    }

    /// RDKit `MMFFOptimizeMolecule(mol, maxIters)` (forceTol 1e-4) on the
    /// flat positions: (status, final energy).
    pub fn optimize(&self, pos: &mut [f64], max_iters: u32) -> (i32, f64) {
        let result = self.optimize_detailed(pos, max_iters);
        (result.status, result.energy)
    }

    /// RDKit-compatible MMFF94 optimization plus the already-computed final
    /// convergence diagnostic. This does not add an energy or gradient pass.
    pub fn optimize_detailed(&self, pos: &mut [f64], max_iters: u32) -> RdkitMmffOptimization {
        if self.is_empty() {
            return RdkitMmffOptimization {
                status: 0,
                energy: 0.0,
                iterations: 0,
                final_gradient_test: Some(0.0),
            };
        }
        let cache = RefCell::new(DistanceCache::new(self.n));
        let cached = crate::rdkit_bfgs::bfgs_minimize_detailed_with_cached_energy(
            pos,
            1e-4,
            max_iters,
            |p| self.cached_energy(p, &cache),
            |p, g| self.cached_scaled_gradient(p, g, &cache),
        );
        self.optimization_from_cached(pos, cached)
    }

    /// Run MMFF94 with a cooperative cancellation callback. The callback is
    /// polled between energy/gradient evaluations and during BFGS updates;
    /// a single evaluation, allocation or force-field setup cannot be stopped
    /// in the middle. Interrupted coordinates are not certified as converged
    /// or stereochemically valid.
    pub fn optimize_interruptible(
        &self,
        pos: &mut [f64],
        max_iters: u32,
        mut should_cancel: impl FnMut() -> bool,
    ) -> RdkitMmffInterruptibleOptimization {
        if self.is_empty() {
            return if should_cancel() {
                RdkitMmffInterruptibleOptimization::Interrupted {
                    completed_iterations: 0,
                    energy_at_position: None,
                }
            } else {
                RdkitMmffInterruptibleOptimization::Finished(RdkitMmffOptimization {
                    status: 0,
                    energy: 0.0,
                    iterations: 0,
                    final_gradient_test: Some(0.0),
                })
            };
        }
        let cache = RefCell::new(DistanceCache::new(self.n));
        match crate::rdkit_bfgs::bfgs_minimize_controlled(
            pos,
            1e-4,
            max_iters,
            |p| self.cached_energy(p, &cache),
            |p, g| self.cached_scaled_gradient(p, g, &cache),
            &mut should_cancel,
        ) {
            crate::rdkit_bfgs::BfgsExecution::Complete(cached) => {
                RdkitMmffInterruptibleOptimization::Finished(
                    self.optimization_from_cached(pos, cached),
                )
            }
            crate::rdkit_bfgs::BfgsExecution::Interrupted {
                completed_iterations,
                energy_at_position,
            } => RdkitMmffInterruptibleOptimization::Interrupted {
                completed_iterations,
                energy_at_position,
            },
        }
    }

    fn optimization_from_cached(
        &self,
        pos: &[f64],
        cached: crate::rdkit_bfgs::BfgsCachedOutcome,
    ) -> RdkitMmffOptimization {
        let energy = match &cached.outcome.stale_distance_point {
            Some(d) => self.energy_with_distances(pos, d),
            None => cached
                .energy_at_returned_position
                .unwrap_or_else(|| self.energy(pos)),
        };
        RdkitMmffOptimization {
            status: cached.outcome.status,
            energy,
            iterations: cached.iterations,
            final_gradient_test: cached.final_gradient_test,
        }
    }
}

fn angle_bend_energy(theta0: f64, ka: f64, linear: bool, cos_theta: f64) -> f64 {
    let angle = fmadd(RAD2DEG, cos_theta.acos(), -theta0);
    let cb = -0.006981317;
    let c2 = MDYNE_A_TO_KCAL_MOL * DEG2RAD * DEG2RAD;
    if linear {
        MDYNE_A_TO_KCAL_MOL * ka * (1.0 + cos_theta)
    } else {
        0.5 * c2 * ka * angle * angle * fmadd(cb, angle, 1.0)
    }
}

fn vdw_energy(dist: f64, r_star_ij: f64, well_depth: f64) -> f64 {
    let vdw1 = 1.07;
    let vdw1m1 = vdw1 - 1.0;
    let vdw2 = 1.12;
    let vdw2m1 = vdw2 - 1.0;
    let dist2 = dist * dist;
    let dist7 = dist2 * dist2 * dist2 * dist;
    let a_term = vdw1 * r_star_ij / fmadd(vdw1m1, r_star_ij, dist);
    let a_term2 = a_term * a_term;
    let a_term7 = a_term2 * a_term2 * a_term2 * a_term;
    let r2 = r_star_ij * r_star_ij;
    let r7 = r2 * r2 * r2 * r_star_ij;
    let b_term = vdw2 * r7 / fmadd(vdw2m1, r7, dist7) - 2.0;
    well_depth * a_term7 * b_term
}

/// `MMFFMolProperties::getMMFFVdWParams`: (R_ij_star, epsilon), RDKit's
/// combination rules on the MMFFVDW.PAR per-type values.
fn vdw_params(ti: u8, tj: u8) -> Option<(f64, f64)> {
    const POWER: f64 = 0.25;
    const B: f64 = 0.2;
    const BETA: f64 = 12.0;
    const DARAD: f64 = 0.8;
    const DAEPS: f64 = 0.5;
    let pi = crate::mmff94_energy::mmff94_vdw_energy(ti)?;
    let pj = crate::mmff94_energy::mmff94_vdw_energy(tj)?;
    let ri = pi.a_i * pi.alpha_i.powf(POWER);
    let rj = pj.a_i * pj.alpha_i.powf(POWER);
    // DA codes: 1 = donor, 2 = acceptor.
    let gamma = (ri - rj) / (ri + rj);
    let r_ij = 0.5
        * (ri + rj)
        * (1.0
            + if pi.da == 1 || pj.da == 1 {
                0.0
            } else {
                B * (1.0 - (-BETA * gamma * gamma).exp())
            });
    let r2 = r_ij * r_ij;
    let c4 = 181.16;
    let mut eps = c4 * pi.g_i * pj.g_i * pi.alpha_i * pj.alpha_i
        / (((pi.alpha_i / pi.n_i).sqrt() + (pj.alpha_i / pj.n_i).sqrt()) * r2 * r2 * r2);
    let mut r = r_ij;
    if (pi.da == 1 && pj.da == 2) || (pi.da == 2 && pj.da == 1) {
        r *= DARAD;
        eps *= DAEPS;
    }
    Some((r, eps))
}

/// RDKit's bond numbering for a molecule whose trailing hydrogens were
/// added by `add_hydrogens` (RDKit's `AddHs`): the parent's bonds in RDKit
/// order (SMILES ring closures after the chain bonds), then the added
/// hydrogen bonds in creation order.
pub(crate) fn rdkit_bond_order_with_added_hs(mol: &Molecule) -> Vec<chematic_core::BondIdx> {
    let n = mol.atom_count();
    let mut h0 = n;
    while h0 > 0 {
        let a = mol.atom(AtomIdx((h0 - 1) as u32));
        if a.element.atomic_number() == 1
            && !a.wildcard
            && mol.degree(AtomIdx((h0 - 1) as u32)) == 1
        {
            h0 -= 1;
        } else {
            break;
        }
    }
    let added = |b: &chematic_core::BondIdx| {
        let bond = mol.bond(*b);
        bond.atom1.0 as usize >= h0 || bond.atom2.0 as usize >= h0
    };
    let mut order: Vec<chematic_core::BondIdx> = mol
        .rdkit_bond_order()
        .into_iter()
        .filter(|b| !added(b))
        .collect();
    let mut hs: Vec<chematic_core::BondIdx> = (0..mol.bond_count() as u32)
        .map(chematic_core::BondIdx)
        .filter(added)
        .collect();
    hs.sort_unstable_by_key(|b| b.0);
    order.extend(hs);
    order
}

/// Topological distances up to three bonds (`n * n`, 0 on the diagonal,
/// `u32::MAX` for pairs more than three bonds apart or in other fragments).
pub(crate) fn topological_distances(n: usize, adj: &[Vec<(usize, usize)>]) -> Vec<u32> {
    // Callers only distinguish 1-2, 1-3 and 1-4 pairs, so the breadth-first
    // search stops at depth 3; farther (or disconnected) pairs stay
    // `u32::MAX`.
    const MAX_DEPTH: u32 = 3;
    let mut d = vec![u32::MAX; n * n];
    let mut frontier = Vec::new();
    let mut next = Vec::new();
    for s in 0..n {
        let row = &mut d[s * n..(s + 1) * n];
        row[s] = 0;
        frontier.clear();
        frontier.push(s);
        for depth in 1..=MAX_DEPTH {
            next.clear();
            for &a in &frontier {
                for &(b, _) in &adj[a] {
                    if row[b] == u32::MAX {
                        row[b] = depth;
                        next.push(b);
                    }
                }
            }
            if next.is_empty() {
                break;
            }
            std::mem::swap(&mut frontier, &mut next);
        }
    }
    d
}

pub(crate) fn fragments(n: usize, adj: &[Vec<(usize, usize)>]) -> Vec<usize> {
    let mut id = vec![usize::MAX; n];
    let mut next = 0;
    for s in 0..n {
        if id[s] != usize::MAX {
            continue;
        }
        id[s] = next;
        let mut stack = vec![s];
        while let Some(a) = stack.pop() {
            for &(b, _) in &adj[a] {
                if id[b] == usize::MAX {
                    id[b] = next;
                    stack.push(b);
                }
            }
        }
        next += 1;
    }
    id
}

#[cfg(test)]
pub(crate) mod tests;

#[cfg(test)]
mod nonbonded_collision_boundary_tests;
