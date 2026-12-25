//! RDKit's UFF force field, operation for operation.
//!
//! [`RdkitUffField`] holds the contributions RDKit 2026.03's
//! `UFF::constructForceField` builds (bond stretch, angle bend including the
//! trigonal-bipyramidal special case, van der Waals, torsion and inversion),
//! in RDKit's order and with RDKit's energy and gradient expressions
//! (`Code/ForceField/UFF/*.cpp`), so `UFFGetMoleculeForceField(...)
//! .CalcEnergy()` / `CalcGrad()` and `UFFOptimizeMolecule` are reproduced
//! within platform floating-point tolerance (and bit for bit on the recorded
//! Linux comparison lane). Atom typing is RDKit's `UFF::Tools::getAtomLabel` on chematic's
//! RDKit-compatible hybridization, aromaticity and conjugation perception.
//!
//! The molecule must carry explicit hydrogens in RDKit `AddHs` order
//! (chematic's `add_hydrogens`), as RDKit's own UFF expects.

// RDKit's spelling (`x * -1.0`, `-1. * k`) is kept: those are exact
// negations, so rewriting them would not change any result.
#![allow(clippy::neg_multiply, clippy::type_complexity)]

use crate::rdkit_restraints::ForceFieldRestraints;
use chematic_core::{AtomIdx, BondIdx, BondOrder, Molecule};

use crate::rdkit_mmff::{
    P3, clip_to_one, distance, fragments, is_double_zero, rdkit_bond_order_with_added_hs, smax,
    topological_distances,
};
use crate::rdkit_uff_params::{
    RDKIT_DEFAULT_VALENCE, RDKIT_SYMBOL, RDKIT_VALENCE_LIST, UFF_NEEDS_HYBRID, UFF_PARAMS,
};

mod terms;
use terms::*;

mod builder;

/// `UFF::Params::G`, the bond force constant prefactor.
const G: f64 = 332.06;
/// `UFF::Params::lambda`, the bond-order correction scale.
const LAMBDA: f64 = 0.1332;
const ANGLE_CORRECTION_THRESHOLD: f64 = 0.8660;

/// RDKit `UFF::AtomicParams` (`theta0` in radians).
#[derive(Clone, Copy, Debug)]
struct AtomicParams {
    r1: f64,
    theta0: f64,
    x1: f64,
    d1: f64,
    z1: f64,
    v1: f64,
    u1: f64,
    xi: f64,
}

fn params_for(label: &str) -> Option<AtomicParams> {
    let i = UFF_PARAMS.binary_search_by(|(l, _)| l.cmp(&label)).ok()?;
    let v = UFF_PARAMS[i].1;
    Some(AtomicParams {
        r1: v[0],
        theta0: v[1] * std::f64::consts::PI / 180.0,
        x1: v[2],
        d1: v[3],
        z1: v[5],
        v1: v[6],
        u1: v[7],
        xi: v[8],
    })
}

/// RDKit hybridization (`Atom::HybridizationType`) as chematic's SMARTS
/// `^n` code: 0 S, 1 SP, 2 SP2, 3 SP3, 4 SP3D, 5 SP3D2;
/// 6 represents SP2D, which has no SMARTS `^n` code; `None` is unspecified.
fn hybridization(mol: &Molecule) -> Vec<Option<u8>> {
    (0..mol.atom_count())
        .map(|i| {
            let idx = AtomIdx(i as u32);
            // RDKit assigns non-tetrahedral hybridization from the stereo tag.
            match mol.atom(idx).chirality {
                chematic_core::Chirality::SquarePlanar(_)
                | chematic_core::Chirality::SquarePlanarUnnumbered => Some(6),
                chematic_core::Chirality::TrigonalBipyramidal(_) => Some(4),
                chematic_core::Chirality::Octahedral(_) => Some(5),
                _ => chematic_smarts::rdkit_hybridization(mol, idx),
            }
        })
        .collect()
}

fn atomic_number(mol: &Molecule, i: usize) -> usize {
    let a = mol.atom(AtomIdx(i as u32));
    if a.wildcard {
        0
    } else {
        a.element.atomic_number() as usize
    }
}

/// `Bond::getBondTypeAsDouble`.
fn bond_as_double(order: BondOrder) -> f64 {
    match order {
        BondOrder::Single | BondOrder::Up | BondOrder::Down | BondOrder::Dative => 1.0,
        BondOrder::Double => 2.0,
        BondOrder::Triple => 3.0,
        BondOrder::Quadruple => 4.0,
        BondOrder::Aromatic => 1.5,
        _ => 0.0,
    }
}

/// RDKit `getTotalValence` of an atom of an explicit-H molecule (no implicit
/// or bracket hydrogens left): `calculateExplicitValence`.
fn total_valence(mol: &Molecule, i: usize) -> i32 {
    let idx = AtomIdx(i as u32);
    let mut accum = 0.0f64;
    for (_, b) in mol.neighbors(idx) {
        let bond = mol.bond(b);
        accum += match bond.order {
            BondOrder::Dative if bond.atom2 != idx => 0.0,
            o => bond_as_double(o),
        };
    }
    let z = atomic_number(mol, i);
    let atom = mol.atom(idx);
    let mut eff = z;
    let ovalens = RDKIT_VALENCE_LIST[z.min(118)];
    if ovalens[1] != -1 || ovalens[0] != -1 {
        let e = z as i32 - atom.charge as i32;
        if (0..=118).contains(&e) {
            eff = e as usize;
        }
    }
    let dv = RDKIT_DEFAULT_VALENCE[eff] as f64;
    if accum > dv && atom.aromatic {
        let mut pval = dv;
        for &v in &RDKIT_VALENCE_LIST[eff] {
            if v == -1 {
                break;
            }
            if v as f64 > accum {
                break;
            }
            pval = v as f64;
        }
        if accum - pval <= 1.5 {
            accum = pval;
        }
    }
    accum += 0.1;
    accum.round() as i32
}

/// RDKit `UFF::Tools::getAtomLabel` (with `addAtomChargeFlags`'s default
/// `tolerateChargeMismatch = true`).
fn atom_label(mol: &Molecule, i: usize, hyb: Option<u8>, conjugated: bool) -> String {
    let z = atomic_number(mol, i);
    let atom = mol.atom(AtomIdx(i as u32));
    let mut key = RDKIT_SYMBOL[z.min(118)].to_string();
    if key.len() == 1 {
        key.push('_');
    }
    if z != 0 && UFF_NEEDS_HYBRID[z.min(118)] {
        match z {
            12..=15 | 50..=52 | 81..=84 => key.push('3'),
            80 => key.push('1'),
            _ => match hyb {
                Some(1) => key.push('1'),
                Some(2) => {
                    if (atom.aromatic || conjugated) && matches!(z, 6 | 7 | 8 | 16) {
                        key.push('R');
                    } else {
                        key.push('2');
                    }
                }
                Some(3) => key.push('3'),
                Some(4) => key.push('5'),
                Some(5) => key.push('6'),
                Some(6) => key.push('4'),
                _ => {}
            },
        }
    }
    // addAtomChargeFlags
    let suffix = match z {
        29 | 47 => "+1",
        4 | 20 | 25 | 26 | 28 | 46 | 78 => "+2",
        21 | 24 | 27 | 79 | 89 | 96..=103 => "+3",
        2 | 18 | 22 | 36 | 54 | 90..=95 => "+4",
        23 | 41 | 43 | 73 => "+5",
        42 => "+6",
        12 | 30 | 34 | 48 | 52 | 80 | 84 => "+2",
        31 | 33 | 49 | 51 | 81 | 82 | 83 => "+3",
        15 => {
            if total_valence(mol, i) == 3 {
                "+3"
            } else {
                "+5"
            }
        }
        16 if hyb != Some(2) => match total_valence(mol, i) {
            2 => "+2",
            4 => "+4",
            _ => "+6",
        },
        75 => {
            if key == "Re6" {
                key = "Re6+5".to_string();
            } else if key == "Re3" {
                key = "Re3+7".to_string();
            }
            ""
        }
        _ => "",
    };
    key.push_str(suffix);
    if (57..=71).contains(&z) {
        key.push_str("+3");
    }
    key
}

fn conjugated_atoms(mol: &Molecule) -> Vec<bool> {
    let mut conj = vec![false; mol.atom_count()];
    for b in 0..mol.bond_count() {
        if chematic_smarts::rdkit_bond_is_conjugated(mol, BondIdx(b as u32)) {
            let bond = mol.bond(BondIdx(b as u32));
            conj[bond.atom1.0 as usize] = true;
            conj[bond.atom2.0 as usize] = true;
        }
    }
    conj
}

/// RDKit's UFF atom labels (`UFF::Tools::getAtomLabel`) of every atom of an
/// explicit-hydrogen molecule.
pub fn rdkit_uff_atom_labels(mol: &Molecule) -> Vec<String> {
    let view = rdkit_view(mol);
    let mol = &view;
    let hyb = hybridization(mol);
    let conj = conjugated_atoms(mol);
    (0..mol.atom_count())
        .map(|i| atom_label(mol, i, hyb[i], conj[i]))
        .collect()
}

/// RDKit `UFFHasAllMoleculeParams`: every atom's UFF label has parameters.
pub fn rdkit_uff_has_all_params(mol: &Molecule) -> bool {
    rdkit_uff_atom_labels(mol)
        .iter()
        .all(|l| params_for(l).is_some())
}

/// The molecule as RDKit's sanitization perceives it (RDKit aromaticity,
/// cleaned-up functional groups), index for index; `mol` itself when that
/// view cannot be built.
fn rdkit_view(mol: &Molecule) -> Molecule {
    chematic_perception::with_rdkit_parity_view(mol, |v| match v {
        Ok(view)
            if view.atom_count() == mol.atom_count() && view.bond_count() == mol.bond_count() =>
        {
            view.clone()
        }
        _ => mol.clone(),
    })
}

/// RDKit `UFF::Utils::calcBondRestLength(bondOrder, params(label_i),
/// params(label_j))`; `None` when either label has no UFF parameters (RDKit's
/// `getAtomTypes` then yields a null parameter pointer).
pub fn rdkit_uff_bond_rest_length(bond_order: f64, label_i: &str, label_j: &str) -> Option<f64> {
    let pi = params_for(label_i)?;
    let pj = params_for(label_j)?;
    Some(calc_bond_rest_length(bond_order, &pi, &pj))
}

// ─── Parameter formulas (`Code/ForceField/UFF/*.cpp` `Utils`) ───────────────

fn calc_bond_rest_length(bond_order: f64, p1: &AtomicParams, p2: &AtomicParams) -> f64 {
    let ri = p1.r1;
    let rj = p2.r1;
    let r_bo = -LAMBDA * (ri + rj) * bond_order.ln();
    let xi = p1.xi;
    let xj = p2.xi;
    let r_en = ri * rj * (xi.sqrt() - xj.sqrt()) * (xi.sqrt() - xj.sqrt()) / (xi * ri + xj * rj);
    ri + rj + r_bo - r_en
}

fn calc_bond_force_constant(rest_length: f64, p1: &AtomicParams, p2: &AtomicParams) -> f64 {
    2.0 * G * p1.z1 * p2.z1 / (rest_length * rest_length * rest_length)
}

/// RDKit `int_pow<n>`: recursive halving. Written as the equivalent
/// most-significant-bit-first loop (`v = v * v`, then `v = v * x` for a set
/// bit) so constant exponents inline to the same multiplications.
#[inline(always)]
fn int_pow(x: f64, n: u32) -> f64 {
    if n == 0 {
        return 1.0;
    }
    let mut v = x;
    let mut bit = (u32::BITS - 1 - n.leading_zeros()) as i32 - 1;
    while bit >= 0 {
        v *= v;
        if n & (1 << bit) != 0 {
            v *= x;
        }
        bit -= 1;
    }
    v
}

fn calc_angle_force_constant(
    theta0: f64,
    bo12: f64,
    bo23: f64,
    p1: &AtomicParams,
    p2: &AtomicParams,
    p3: &AtomicParams,
) -> f64 {
    let cos_theta0 = theta0.cos();
    let r12 = calc_bond_rest_length(bo12, p1, p2);
    let r23 = calc_bond_rest_length(bo23, p2, p3);
    let r13 = (r12 * r12 + r23 * r23 - 2. * r12 * r23 * cos_theta0).sqrt();
    let beta = 2. * G / (r12 * r23);
    let pre_factor = beta * p1.z1 * p3.z1 / int_pow(r13, 5);
    let r_term = r12 * r23;
    let inner_bit = 3. * r_term * (1. - cos_theta0 * cos_theta0) - r13 * r13 * cos_theta0;
    pre_factor * r_term * inner_bit
}

fn is_in_group6(num: usize) -> bool {
    matches!(num, 8 | 16 | 34 | 52 | 84)
}

fn equation17(bo23: f64, p2: &AtomicParams, p3: &AtomicParams) -> f64 {
    5. * (p2.u1 * p3.u1).sqrt() * (1. + 4.18 * bo23.ln())
}

/// `calcInversionCoefficientsAndForceConstant`: (K, C0, C1, C2).
fn inversion_coefficients(at2: usize, is_c_bound_to_o: bool) -> (f64, f64, f64, f64) {
    let (mut res, c0, c1, c2);
    if matches!(at2, 6..=8) {
        c0 = 1.0;
        c1 = -1.0;
        c2 = 0.0;
        res = if is_c_bound_to_o { 50.0 } else { 6.0 };
    } else {
        let mut w0 = std::f64::consts::PI / 180.0;
        match at2 {
            15 => w0 *= 84.4339,
            33 => w0 *= 86.9735,
            51 => w0 *= 87.7047,
            83 => w0 *= 90.0,
            _ => {}
        }
        c2 = 1.0;
        c1 = -4.0 * w0.cos();
        c0 = -(c1 * w0.cos() + c2 * (2.0 * w0).cos());
        res = 22.0 / (c0 + c1 + c2);
    }
    res /= 3.0;
    (res, c0, c1, c2)
}

/// RDKit's UFF force field for one molecule (all atoms, RDKit order).
#[derive(Clone, Debug)]
pub struct RdkitUffField {
    n: usize,
    /// (i, j, r0, kb)
    bonds: Vec<(usize, usize, f64, f64)>,
    angles: Vec<AngleTerm>,
    /// (i, j, x_ij, well_depth, thresh)
    vdw: Vec<(usize, usize, f64, f64, f64)>,
    torsions: Vec<TorsionTerm>,
    inversions: Vec<InversionTerm>,
    /// Caller-added restraints and fixed points (RDKit constraint contribs).
    restraints: ForceFieldRestraints,
}

/// UFF optimizer status and quantities evaluated at the returned coordinates.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct RdkitUffOptimizationReport {
    /// RDKit-compatible optimizer status: 0, 1, or -1.
    pub status: i32,
    /// Energy returned by the compatibility optimizer, which may use its last trial cache.
    pub cached_energy: f64,
    /// Energy freshly evaluated at the returned position using this same field.
    pub energy_at_position: f64,
    /// Maximum absolute unscaled Cartesian gradient component at the returned position.
    pub max_abs_gradient: f64,
}

/// Outcome of cooperatively cancellable UFF minimization.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum RdkitUffInterruptibleOptimization {
    /// RDKit-compatible status, energy and completed BFGS iterations.
    Finished {
        status: i32,
        energy: f64,
        iterations: u32,
    },
    /// Coordinates remain at the last accepted point, not necessarily converged.
    Interrupted {
        completed_iterations: u32,
        energy_at_position: Option<f64>,
    },
}

type UffAdjacency = Vec<Vec<(usize, usize)>>;

fn uff_adjacency(mol: &Molecule, order: &[BondIdx]) -> UffAdjacency {
    let mut adjacency = vec![Vec::new(); mol.atom_count()];
    for &bond_index in order {
        let bond = mol.bond(bond_index);
        let (first, second) = (bond.atom1.0 as usize, bond.atom2.0 as usize);
        adjacency[first].push((second, bond_index.0 as usize));
        adjacency[second].push((first, bond_index.0 as usize));
    }
    adjacency
}

fn add_uff_bonds(
    field: &mut RdkitUffField,
    input: &Molecule,
    mol: &Molecule,
    order: &[BondIdx],
    params: &[Option<AtomicParams>],
) {
    for &bond_index in order {
        let bond = mol.bond(bond_index);
        let (i, j) = if input.is_smiles_ring_closure(bond_index) {
            (bond.atom2.0 as usize, bond.atom1.0 as usize)
        } else {
            (bond.atom1.0 as usize, bond.atom2.0 as usize)
        };
        if let (Some(first), Some(second)) = (&params[i], &params[j]) {
            let r0 = calc_bond_rest_length(bond_as_double(bond.order), first, second);
            field
                .bonds
                .push((i, j, r0, calc_bond_force_constant(r0, first, second)));
        }
    }
}

fn uff_ring_sizes(mol: &Molecule) -> Vec<Vec<usize>> {
    let mut sizes = vec![Vec::new(); mol.atom_count()];
    for ring in chematic_perception::find_symmetrized_sssr(mol).rings() {
        for atom in ring {
            sizes[atom.0 as usize].push(ring.len());
        }
    }
    sizes
}

#[allow(clippy::too_many_arguments)]
fn add_uff_angles(
    field: &mut RdkitUffField,
    mol: &Molecule,
    adjacency: &UffAdjacency,
    hybridization: &[Option<u8>],
    params: &[Option<AtomicParams>],
    rdkit_bond_idx: &[usize],
    coords: &[[f64; 3]],
) {
    let ring_sizes = uff_ring_sizes(mol);
    let in_ring = |atom: usize, size: usize| ring_sizes[atom].contains(&size);
    let bond_order = |bond: usize| bond_as_double(mol.bond(BondIdx(bond as u32)).order);
    for center in 0..adjacency.len() {
        let Some(center_params) = &params[center] else {
            continue;
        };
        if adjacency[center].len() == 1
            || hybridization[center] == Some(4) && adjacency[center].len() == 5
        {
            continue;
        }
        for (position, &(first, first_bond)) in adjacency[center].iter().enumerate() {
            let Some(first_params) = &params[first] else {
                continue;
            };
            for &(second, second_bond) in &adjacency[center][position + 1..] {
                let Some(second_params) = &params[second] else {
                    continue;
                };
                let order = uff_angle_order(center, first, second, hybridization, &in_ring);
                field.angles.push(AngleTerm::new(
                    first,
                    center,
                    second,
                    bond_order(first_bond),
                    bond_order(second_bond),
                    first_params,
                    center_params,
                    second_params,
                    order,
                ));
            }
        }
    }
    for center in 0..adjacency.len() {
        if hybridization[center] == Some(4) && adjacency[center].len() == 5 {
            field.add_trigonal_bipyramid_angles(
                center,
                adjacency,
                rdkit_bond_idx,
                coords,
                params,
                &bond_order,
            );
        }
    }
}

fn uff_angle_order(
    center: usize,
    first: usize,
    second: usize,
    hybridization: &[Option<u8>],
    in_ring: &dyn Fn(usize, usize) -> bool,
) -> u32 {
    match hybridization[center] {
        Some(1) => 1,
        Some(2) if in_ring(center, 3) => match (in_ring(first, 3), in_ring(second, 3)) {
            (true, true) => 35,
            (true, false) | (false, true) => 30,
            _ => 3,
        },
        Some(2) if in_ring(center, 4) => match (in_ring(first, 4), in_ring(second, 4)) {
            (true, true) => 45,
            (true, false) | (false, true) => 40,
            _ => 3,
        },
        Some(2) => 3,
        Some(5) => 4,
        _ => 0,
    }
}

#[allow(clippy::too_many_arguments)]
fn add_uff_nonbonded(
    field: &mut RdkitUffField,
    adjacency: &UffAdjacency,
    params: &[Option<AtomicParams>],
    coords: &[[f64; 3]],
    threshold: f64,
    ignore_interfrag: bool,
) {
    let n = adjacency.len();
    let topology = topological_distances(n, adjacency);
    let component = fragments(n, adjacency);
    for i in 0..n {
        let Some(first) = &params[i] else { continue };
        for j in (i + 1)..n {
            let Some(second) = &params[j] else { continue };
            if ignore_interfrag && component[i] != component[j] {
                continue;
            }
            if matches!(topology[i * n + j], 1 | 2) {
                continue;
            }
            let distance = P3 {
                x: coords[i][0] - coords[j][0],
                y: coords[i][1] - coords[j][1],
                z: coords[i][2] - coords[j][2],
            }
            .length();
            let x_ij = (first.x1 * second.x1).sqrt();
            if distance < threshold * x_ij {
                field
                    .vdw
                    .push((i, j, x_ij, (first.d1 * second.d1).sqrt(), 10.0 * x_ij));
            }
        }
    }
}

fn add_uff_inversions(
    field: &mut RdkitUffField,
    adjacency: &UffAdjacency,
    atomic_numbers: &[usize],
    hybridization: &[Option<u8>],
) {
    for center in 0..adjacency.len() {
        let atomic_number = atomic_numbers[center];
        if !matches!(atomic_number, 6 | 7 | 8 | 15 | 33 | 51 | 83)
            || adjacency[center].len() != 3
            || matches!(atomic_number, 6..=8) && hybridization[center] != Some(2)
        {
            continue;
        }
        let neighbors = [
            adjacency[center][0].0,
            adjacency[center][1].0,
            adjacency[center][2].0,
        ];
        let bound_to_sp2_o = atomic_number == 6
            && neighbors
                .iter()
                .any(|&atom| atomic_numbers[atom] == 8 && hybridization[atom] == Some(2));
        let idx = [neighbors[0], center, neighbors[1], neighbors[2]];
        let (force_constant, c0, c1, c2) = inversion_coefficients(atomic_number, bound_to_sp2_o);
        for permutation in [[0, 1, 2, 3], [0, 1, 3, 2], [2, 1, 3, 0]] {
            field.inversions.push(InversionTerm {
                i: idx[permutation[0]],
                j: idx[permutation[1]],
                k: idx[permutation[2]],
                l: idx[permutation[3]],
                force_constant,
                c0,
                c1,
                c2,
            });
        }
    }
}

impl RdkitUffField {
    /// `UFFGetMoleculeForceField(mol, vdwThresh, confId,
    /// ignoreInterfragInteractions)` with the conformer `coords` (all atoms
    /// of `mol`, explicit hydrogens in RDKit `AddHs` order). Atoms without
    /// UFF parameters are left out of the terms, as RDKit does.
    pub fn new(
        mol: &Molecule,
        coords: &[[f64; 3]],
        vdw_thresh: f64,
        ignore_interfrag: bool,
    ) -> Self {
        let input = mol;
        let view = rdkit_view(input);
        let mol = &view;
        let n = mol.atom_count();
        let hyb = hybridization(mol);
        let conj = conjugated_atoms(mol);
        let params: Vec<Option<AtomicParams>> = (0..n)
            .map(|i| params_for(&atom_label(mol, i, hyb[i], conj[i])))
            .collect();
        let z: Vec<usize> = (0..n).map(|i| atomic_number(mol, i)).collect();

        let order = rdkit_bond_order_with_added_hs(input);
        let mut rdkit_bond_idx = vec![0usize; mol.bond_count()];
        for (pos, b) in order.iter().enumerate() {
            rdkit_bond_idx[b.0 as usize] = pos;
        }
        let adj = uff_adjacency(mol, &order);
        let mut field = RdkitUffField {
            n,
            bonds: Vec::new(),
            angles: Vec::new(),
            vdw: Vec::new(),
            torsions: Vec::new(),
            inversions: Vec::new(),
            restraints: ForceFieldRestraints::new(n),
        };
        add_uff_bonds(&mut field, input, mol, &order, &params);

        add_uff_angles(
            &mut field,
            mol,
            &adj,
            &hyb,
            &params,
            &rdkit_bond_idx,
            coords,
        );

        add_uff_nonbonded(
            &mut field,
            &adj,
            &params,
            coords,
            vdw_thresh,
            ignore_interfrag,
        );

        builder::add_torsions(&mut field, mol, &adj, &params, &z, &hyb);

        add_uff_inversions(&mut field, &adj, &z, &hyb);
        field
    }

    /// `Tools::addTrigonalBipyramidAngles` for centre `a`.
    fn add_trigonal_bipyramid_angles(
        &mut self,
        a: usize,
        adj: &[Vec<(usize, usize)>],
        rdkit_bond_idx: &[usize],
        coords: &[[f64; 3]],
        params: &[Option<AtomicParams>],
        bo: &dyn Fn(usize) -> f64,
    ) {
        let Some(pa) = params[a] else {
            return;
        };
        // Bonds of `a` in adjacency order: (bond index, other atom).
        let bonds: Vec<(usize, usize)> = adj[a].iter().map(|&(o, b)| (b, o)).collect();
        let dir = |o: usize| {
            // Point3D::directionVector: (other - self) normalized.
            let p = coords[a];
            let q = coords[o];
            let v = P3 {
                x: q[0] - p[0],
                y: q[1] - p[1],
                z: q[2] - p[2],
            };
            let l = v.length();
            if l == 0.0 { v } else { v.div(l) }
        };
        let mut most_neg = 100.0;
        let mut ax: Option<(usize, usize)> = None;
        for &(b1, o1) in &bonds {
            let v1 = dir(o1);
            for &(b2, o2) in &bonds {
                if rdkit_bond_idx[b2] > rdkit_bond_idx[b1] {
                    let v2 = dir(o2);
                    let dot = v1.dot(v2);
                    if dot < most_neg {
                        most_neg = dot;
                        ax = Some((b1, b2));
                    }
                }
            }
        }
        let Some((ax1, ax2)) = ax else {
            return;
        };
        let eq: Vec<usize> = bonds
            .iter()
            .map(|&(b, _)| b)
            .filter(|&b| b != ax1 && b != ax2)
            .collect();
        if eq.len() < 3 {
            return;
        }
        let other = |b: usize| bonds.iter().find(|&&(x, _)| x == b).unwrap().1;
        let pairs: [(usize, usize, u32); 10] = [
            (ax1, ax2, 2),
            (eq[0], eq[1], 3),
            (eq[0], eq[2], 3),
            (eq[1], eq[2], 3),
            (ax1, eq[0], 0),
            (ax1, eq[1], 0),
            (ax1, eq[2], 0),
            (ax2, eq[0], 0),
            (ax2, eq[1], 0),
            (ax2, eq[2], 0),
        ];
        for (b1, b2, order) in pairs {
            let (i, j) = (other(b1), other(b2));
            if let (Some(pi), Some(pj)) = (&params[i], &params[j]) {
                self.angles
                    .push(AngleTerm::new(i, a, j, bo(b1), bo(b2), pi, &pa, pj, order));
            }
        }
    }

    /// Diagnostic: every term as `(kind, atoms, parameters)` in RDKit's
    /// contribution order (`bond` r0 kb; `angle` theta0 ka order; `vdw` x_ij
    /// D_ij; `torsion` V order cosTerm; `inversion` K C0 C1 C2).
    #[doc(hidden)]
    pub fn debug_terms(&self) -> Vec<(&'static str, Vec<usize>, Vec<f64>)> {
        let mut out = Vec::new();
        for &(i, j, r0, kb) in &self.bonds {
            out.push(("bond", vec![i, j], vec![r0, kb]));
        }
        for a in &self.angles {
            out.push((
                "angle",
                vec![a.i, a.j, a.k],
                vec![a.theta0, a.ka, a.order as f64],
            ));
        }
        for &(i, j, x, d, _) in &self.vdw {
            out.push(("vdw", vec![i, j], vec![x, d]));
        }
        for t in &self.torsions {
            out.push((
                "torsion",
                vec![t.i, t.j, t.k, t.l],
                vec![t.force_constant, t.order as f64, t.cos_term],
            ));
        }
        for t in &self.inversions {
            out.push((
                "inversion",
                vec![t.i, t.j, t.k, t.l],
                vec![t.force_constant, t.c0, t.c1, t.c2],
            ));
        }
        out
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
    /// `UFFAdd*Constraint`). They apply to every later energy, gradient and
    /// minimization call.
    pub fn restraints_mut(&mut self) -> &mut ForceFieldRestraints {
        &mut self.restraints
    }

    /// `ForceField::calcEnergy(pos)` on flat coordinates.
    pub fn energy(&self, pos: &[f64]) -> f64 {
        self.energy_with_distances(pos, pos)
    }

    /// The energy at `pos` with every interatomic distance RDKit takes from
    /// its `ForceField::distance` cache taken at `dpos` instead (see
    /// [`crate::rdkit_bfgs::BfgsOutcome::stale_distance_point`]).
    pub fn energy_with_distances(&self, pos: &[f64], dpos: &[f64]) -> f64 {
        let mut res = 0.0;
        for &(i, j, r0, kb) in &self.bonds {
            let dist_term = distance(dpos, i, j) - r0;
            res += 0.5 * kb * dist_term * dist_term;
        }
        for a in &self.angles {
            res += a.energy(pos, dpos);
        }
        for &(i, j, x_ij, well, thresh) in &self.vdw {
            let dist = distance(dpos, i, j);
            if dist > thresh || dist <= 0.0 {
                continue;
            }
            let r = x_ij / dist;
            let r6 = int_pow(r, 6);
            let r12 = r6 * r6;
            res += well * (r12 - 2.0 * r6);
        }
        for t in &self.torsions {
            res += t.energy(pos);
        }
        for inv in &self.inversions {
            res += inv.energy(pos);
        }
        if self.restraints.has_contributions() {
            res += self.restraints.energy(pos);
        }
        res
    }

    /// `ForceField::calcGrad(pos, grad)`: adds the gradient into `grad`.
    pub fn gradient(&self, pos: &[f64], grad: &mut [f64]) {
        for &(i, j, r0, kb) in &self.bonds {
            let dist = distance(pos, i, j);
            let pre_factor = kb * (dist - r0);
            for d in 0..3 {
                let dgrad = if dist > 0.0 {
                    pre_factor * (pos[3 * i + d] - pos[3 * j + d]) / dist
                } else {
                    kb * 0.01
                };
                grad[3 * i + d] += dgrad;
                grad[3 * j + d] -= dgrad;
            }
        }
        for a in &self.angles {
            a.grad(pos, grad);
        }
        for &(i, j, x_ij, well, thresh) in &self.vdw {
            let dist = distance(pos, i, j);
            if dist > thresh {
                continue;
            }
            if dist <= 0.0 {
                for d in 0..3 {
                    grad[3 * i + d] += 100.0;
                    grad[3 * j + d] -= 100.0;
                }
                continue;
            }
            let r = x_ij / dist;
            let r7 = int_pow(r, 7);
            let r13 = int_pow(r, 13);
            let pre_factor = 12. * well / x_ij * (r7 - r13);
            for d in 0..3 {
                let dgrad = pre_factor * (pos[3 * i + d] - pos[3 * j + d]) / dist;
                grad[3 * i + d] += dgrad;
                grad[3 * j + d] -= dgrad;
            }
        }
        for t in &self.torsions {
            t.grad(pos, grad);
        }
        for inv in &self.inversions {
            inv.grad(pos, grad);
        }
        if !self.restraints.is_empty() {
            self.restraints
                .add_gradient(pos, grad, &mut |i, j| distance(pos, i, j));
            self.restraints.zero_fixed_points(grad);
        }
    }

    fn is_empty(&self) -> bool {
        self.bonds.is_empty()
            && self.angles.is_empty()
            && self.vdw.is_empty()
            && self.torsions.is_empty()
            && self.inversions.is_empty()
            && !self.restraints.has_contributions()
    }

    /// `ForceField::minimize(maxIts, forceTol)` on flat coordinates (updated
    /// in place). Returns RDKit's status (0 converged, 1 more iterations
    /// needed, -1 line-search failure).
    pub fn minimize(&self, pos: &mut [f64], max_its: u32, force_tol: f64) -> i32 {
        if self.is_empty() {
            return 0;
        }
        crate::rdkit_bfgs::bfgs_minimize(
            pos,
            force_tol,
            max_its,
            |p| self.energy(p),
            |p, g| {
                for x in g.iter_mut() {
                    *x = 0.0;
                }
                self.gradient(p, g);
                crate::rdkit_bfgs::scale_gradient(g)
            },
        )
    }

    /// RDKit `UFFOptimizeMolecule(mol, maxIters)` (forceTol 1e-4) on flat
    /// coordinates: (status, final energy).
    pub fn optimize(&self, pos: &mut [f64], max_iters: u32) -> (i32, f64) {
        if self.is_empty() {
            return (0, 0.0);
        }
        let cached = crate::rdkit_bfgs::bfgs_minimize_detailed_with_cached_energy(
            pos,
            1e-4,
            max_iters,
            |p| self.energy(p),
            |p, g| {
                for x in g.iter_mut() {
                    *x = 0.0;
                }
                self.gradient(p, g);
                crate::rdkit_bfgs::scale_gradient(g)
            },
        );
        (cached.outcome.status, self.energy_from_cached(pos, &cached))
    }

    /// Optimize with RDKit-compatible status and separately evaluate the returned point.
    ///
    /// The field must have been built for these initial coordinates and all atoms
    /// must have UFF parameters. `status == 0` alone does not certify a small
    /// final gradient or a local minimum. Non-finite inputs and results are refused.
    pub fn optimize_with_report(
        &self,
        pos: &mut [f64],
        max_iters: u32,
    ) -> Result<RdkitUffOptimizationReport, &'static str> {
        if pos.len() != self.n * 3 || pos.iter().any(|x| !x.is_finite()) {
            return Err("invalid UFF coordinates");
        }
        let mut gradient = vec![0.0; pos.len()];
        let initial_energy = self.energy(pos);
        self.gradient(pos, &mut gradient);
        if !initial_energy.is_finite() || gradient.iter().any(|x| !x.is_finite()) {
            return Err("non-finite initial UFF energy or gradient");
        }
        let (status, cached_energy) = self.optimize(pos, max_iters);
        if pos.iter().any(|x| !x.is_finite()) || !cached_energy.is_finite() {
            return Err("non-finite UFF optimization result");
        }
        let energy_at_position = self.energy(pos);
        gradient.fill(0.0);
        self.gradient(pos, &mut gradient);
        if !energy_at_position.is_finite() || gradient.iter().any(|x| !x.is_finite()) {
            return Err("non-finite final UFF energy or gradient");
        }
        let max_abs_gradient = gradient.iter().fold(0.0_f64, |m, x| m.max(x.abs()));
        Ok(RdkitUffOptimizationReport {
            status,
            cached_energy,
            energy_at_position,
            max_abs_gradient,
        })
    }

    /// Minimize UFF while polling for cancellation between evaluations and
    /// BFGS updates. A single evaluation or force-field setup cannot be
    /// interrupted, and returned intermediate coordinates are not certified.
    pub fn optimize_interruptible(
        &self,
        pos: &mut [f64],
        max_iters: u32,
        mut should_cancel: impl FnMut() -> bool,
    ) -> RdkitUffInterruptibleOptimization {
        if self.is_empty() {
            return if should_cancel() {
                RdkitUffInterruptibleOptimization::Interrupted {
                    completed_iterations: 0,
                    energy_at_position: None,
                }
            } else {
                RdkitUffInterruptibleOptimization::Finished {
                    status: 0,
                    energy: 0.0,
                    iterations: 0,
                }
            };
        }
        match crate::rdkit_bfgs::bfgs_minimize_controlled(
            pos,
            1e-4,
            max_iters,
            |p| self.energy(p),
            |p, g| {
                g.fill(0.0);
                self.gradient(p, g);
                crate::rdkit_bfgs::scale_gradient(g)
            },
            &mut should_cancel,
        ) {
            crate::rdkit_bfgs::BfgsExecution::Complete(cached) => {
                RdkitUffInterruptibleOptimization::Finished {
                    status: cached.outcome.status,
                    energy: self.energy_from_cached(pos, &cached),
                    iterations: cached.iterations,
                }
            }
            crate::rdkit_bfgs::BfgsExecution::Interrupted {
                completed_iterations,
                energy_at_position,
            } => RdkitUffInterruptibleOptimization::Interrupted {
                completed_iterations,
                energy_at_position,
            },
        }
    }

    fn energy_from_cached(
        &self,
        pos: &[f64],
        cached: &crate::rdkit_bfgs::BfgsCachedOutcome,
    ) -> f64 {
        match &cached.outcome.stale_distance_point {
            Some(d) => self.energy_with_distances(pos, d),
            None => cached
                .energy_at_returned_position
                .unwrap_or_else(|| self.energy(pos)),
        }
    }
}

/// `TorsionAngleContrib::calcTorsionParams`: (force constant, order,
/// cosTerm).
#[allow(clippy::too_many_arguments)]
fn torsion_params(
    bo23: f64,
    at2: usize,
    at3: usize,
    hyb2: Option<u8>,
    hyb3: Option<u8>,
    p2: &AtomicParams,
    p3: &AtomicParams,
    end_atom_is_sp2: bool,
) -> (f64, u32, f64) {
    if hyb2 == Some(3) && hyb3 == Some(3) {
        let mut fc = (p2.v1 * p3.v1).sqrt();
        let mut order = 3;
        if bo23 == 1.0 && is_in_group6(at2) && is_in_group6(at3) {
            let v2: f64 = if at2 == 8 { 2.0 } else { 6.8 };
            let v3 = if at3 == 8 { 2.0 } else { 6.8 };
            fc = (v2 * v3).sqrt();
            order = 2;
        }
        (fc, order, -1.0)
    } else if hyb2 == Some(2) && hyb3 == Some(2) {
        (equation17(bo23, p2, p3), 2, 1.0)
    } else {
        let mut res = (1.0, 6, 1.0);
        if bo23 == 1.0 {
            if (hyb2 == Some(3) && is_in_group6(at2) && !is_in_group6(at3))
                || (hyb3 == Some(3) && is_in_group6(at3) && !is_in_group6(at2))
            {
                res = (equation17(bo23, p2, p3), 2, -1.0);
            } else if end_atom_is_sp2 {
                res = (2.0, 3, -1.0);
            }
        }
        res
    }
}

#[cfg(test)]
mod tests;

#[cfg(test)]
mod geometry_boundary_contract_tests;
