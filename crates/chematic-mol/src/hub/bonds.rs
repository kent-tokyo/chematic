//! Bond perception from Cartesian coordinates, for coordinate-only formats
//! written to graph formats.
//!
//! 1. Connectivity: atoms `i`, `j` are bonded when
//!    `0.4 Å < d(i, j) <= r_i + r_j + tolerance` (covalent radii), found
//!    with a spatial grid, so any size works. An atom with more neighbors
//!    than its element allows loses its longest bonds.
//! 2. Bond orders: each atom's target valence is its smallest normal
//!    valence that is at least its degree. Atoms with valence left over are
//!    paired along bonds by maximum matching (Edmonds' blossom algorithm),
//!    raising the bond order once per round, so conjugated systems get a
//!    Kekulé structure and nitriles/alkynes reach triple bonds.
//! 3. Leftovers: a hypervalent neighbor (S, P, halogens, …) moves to its next
//!    normal valence; nitro-like N gets +1 with a −1 terminal O/S, and the
//!    centre N of an azide, diazo group or isonitrile +1 with a −1 terminal
//!    N/C; four-coordinate N gets +1 and four-coordinate B −1.
//! 4. A stated total charge (from the file, or given by the caller): a
//!    positive one makes onium centres (N, P, O, S) beside atoms still short
//!    and matches again (pyridinium, iminium); a negative one goes to atoms
//!    left one bond short, electronegative ones first. Atoms still short of
//!    valence keep no implicit hydrogens (radicals); hydrogens are never
//!    invented. Without a stated charge, an explicit ammonium can balance
//!    deprotonated carboxylates in the same connected component.
//!
//! When the structure has no hydrogen atom and either the format may omit
//! them (PDB) or reading it as complete is implausible, hydrogens are taken as
//! implicit instead: an atom or bond may only be multiple where the geometry
//! allows it (see `geometry`), and valence left over becomes implicit
//! hydrogens.

use crate::vector3::distance;
use std::collections::HashMap;

use chematic_core::{Atom, AtomIdx, BondOrder, Element, Molecule, MoleculeBuilder};

#[path = "bonds_geometry.rs"]
mod geometry;

const NONE: usize = usize::MAX;
pub(crate) const MIN_BOND: f64 = 0.4;

/// Largest number of bonds an element may form (Open Babel's element table
/// values for the common elements; 6 otherwise).
pub(crate) fn max_bonds(atomic_number: u8) -> usize {
    match atomic_number {
        1 => 1,
        2 | 10 | 18 | 36 | 54 | 86 => 0,
        9 => 1,
        17 | 35 | 53 => 4,
        5..=7 => 4,
        8 => 2,
        14 | 15 | 16 | 33 | 34 | 52 => 6,
        3 | 11 | 19 | 37 | 55 => 6,
        _ => 12,
    }
}

/// Perceive a molecular graph. `elements[i]` is `None` for a dummy atom,
/// which is kept unbonded as a wildcard.
pub(crate) fn perceive(
    elements: &[Option<Element>],
    positions: &[[f64; 3]],
    tolerance: f64,
    may_omit_hydrogens: bool,
    total_charge: Option<i32>,
    residues: Option<&[super::HubResidueAtom]>,
) -> Molecule {
    let mut neighbors = connectivity(elements, positions, tolerance);
    let cation = total_charge.is_some_and(|q| q > 0);
    trim_overbonded(elements, positions, &mut neighbors, cation);
    perceive_with(
        elements,
        positions,
        neighbors,
        may_omit_hydrogens,
        total_charge,
        residues,
    )
}

/// [`perceive`] without the bonds `allowed` rejects, such as those between
/// alternative disorder parts.
pub(crate) fn perceive_allowed(
    elements: &[Option<Element>],
    positions: &[[f64; 3]],
    tolerance: f64,
    allowed: impl Fn(usize, usize) -> bool,
) -> Molecule {
    let mut neighbors = connectivity(elements, positions, tolerance);
    for (i, list) in neighbors.iter_mut().enumerate() {
        list.retain(|&j| allowed(i, j));
    }
    trim_overbonded(elements, positions, &mut neighbors, false);
    perceive_with(elements, positions, neighbors, false, None, None)
}

/// [`perceive`] on a connectivity the caller already knows (sorted neighbor
/// lists, no bond to a dummy atom).
#[cfg(feature = "crystal")]
pub(crate) fn perceive_bonded(
    elements: &[Option<Element>],
    positions: &[[f64; 3]],
    neighbors: Vec<Vec<usize>>,
    may_omit_hydrogens: bool,
    total_charge: Option<i32>,
) -> Molecule {
    perceive_with(
        elements,
        positions,
        neighbors,
        may_omit_hydrogens,
        total_charge,
        None,
    )
}

fn perceive_with(
    elements: &[Option<Element>],
    positions: &[[f64; 3]],
    neighbors: Vec<Vec<usize>>,
    may_omit_hydrogens: bool,
    total_charge: Option<i32>,
    residues: Option<&[super::HubResidueAtom]>,
) -> Molecule {
    let no_hydrogen = !elements
        .iter()
        .any(|e| e.is_some_and(|e| e.atomic_number() == 1));
    let mut implicit_h = may_omit_hydrogens && no_hydrogen;
    // A file that should list its hydrogens but has none, and whose carbons
    // would all be radicals as written, left them out.
    if no_hydrogen && !may_omit_hydrogens && total_charge.is_none() {
        let mut p = Perception::new(elements, positions, neighbors.clone(), residues);
        p.assign();
        p.repair(None);
        implicit_h = p.lacks_hydrogens();
    }
    let mut p = Perception::new(elements, positions, neighbors, residues);
    if implicit_h {
        p.cap_by_geometry();
    }
    p.assign();
    p.repair(total_charge);
    if total_charge.is_none() && !implicit_h {
        p.infer_ammonium_carboxylates();
    }
    p.distribute_charge(total_charge);
    p.build(implicit_h)
}

/// Working state of one perception.
struct Perception<'a> {
    elements: &'a [Option<Element>],
    positions: &'a [[f64; 3]],
    neighbors: Vec<Vec<usize>>,
    edges: Vec<(usize, usize)>,
    degree: Vec<usize>,
    template: Vec<bool>,
    base: Vec<u8>,
    order: Vec<u8>,
    ratio: Vec<f64>,
    target: Vec<i32>,
    charge: Vec<i8>,
}

impl<'a> Perception<'a> {
    fn new(
        elements: &'a [Option<Element>],
        positions: &'a [[f64; 3]],
        neighbors: Vec<Vec<usize>>,
        residues: Option<&[super::HubResidueAtom]>,
    ) -> Self {
        let n = elements.len();
        let edges: Vec<(usize, usize)> = (0..n)
            .flat_map(|i| {
                neighbors[i]
                    .iter()
                    .filter(move |&&j| j > i)
                    .map(move |&j| (i, j))
            })
            .collect();
        // Standard residues take their bond orders from templates and are
        // left out of the matching.
        let template: Vec<bool> = (0..n)
            .map(|i| residues.is_some_and(|r| super::residues::is_standard(&r[i].residue_name)))
            .collect();
        let base: Vec<u8> = edges
            .iter()
            .map(|&(a, b)| template_order(residues, &template, a, b))
            .collect();
        // Bond length over the covalent radius sum: short bonds pair first.
        let ratio: Vec<f64> = edges
            .iter()
            .map(|&(a, b)| match (elements[a], elements[b]) {
                (Some(x), Some(y)) => {
                    distance(&positions[a], &positions[b])
                        / (x.covalent_radius() as f64 + y.covalent_radius() as f64)
                }
                _ => 1.0,
            })
            .collect();
        let mut charge = vec![0i8; n];
        let degree: Vec<usize> = neighbors.iter().map(Vec::len).collect();
        let mut target: Vec<i32> = (0..n)
            .map(|i| match elements[i] {
                Some(e) => initial_target(e, degree[i], &mut charge[i]),
                None => degree[i] as i32,
            })
            .collect();
        for i in (0..n).filter(|&i| template[i]) {
            target[i] = edges
                .iter()
                .zip(&base)
                .filter(|((a, b), _)| *a == i || *b == i)
                .map(|(_, &o)| o as i32)
                .sum();
        }
        Perception {
            elements,
            positions,
            neighbors,
            order: base.clone(),
            edges,
            degree,
            template,
            base,
            ratio,
            target,
            charge,
        }
    }

    /// Without hydrogen atoms, the geometry caps each atom and bond.
    fn cap_by_geometry(&mut self) {
        let cap = geometry::capacity(
            self.elements,
            self.positions,
            &self.neighbors,
            &self.edges,
            &self.ratio,
        );
        for (i, &extra) in cap.extra.iter().enumerate() {
            if self.elements[i].is_some() && !self.template[i] {
                self.target[i] = self.target[i].min(self.degree[i] as i32 + extra);
            }
        }
        for k in cap.fixed {
            let (a, b) = self.edges[k];
            if !self.template[a] && !self.template[b] {
                self.base[k] = 2;
                self.order[k] = 2;
            }
        }
        self.ratio = cap.ratio;
    }

    /// Some carbon is left short, or is made linear (a triple bond or two
    /// doubles) where the geometry is bent.
    fn lacks_hydrogens(&self) -> bool {
        let left = self.leftover();
        (0..self.elements.len()).any(|i| {
            if self.elements[i] != Some(Element::C) {
                return false;
            }
            let [a, b] = self.neighbors[i][..] else {
                return left[i] > 0;
            };
            let used: u8 = self
                .edges
                .iter()
                .zip(&self.order)
                .filter(|((x, y), _)| *x == i || *y == i)
                .map(|(_, &o)| o)
                .sum();
            let p = self.positions;
            left[i] > 0 || (used == 4 && angle(&p[a], &p[i], &p[b]) < 150.0)
        })
    }

    fn assign(&mut self) {
        let n = self.elements.len();
        assign_orders(
            &self.edges,
            &self.degree,
            &self.ratio,
            &self.base,
            &mut self.order,
            &self.target,
            n,
        );
    }

    fn leftover(&self) -> Vec<i32> {
        leftover(&self.edges, &self.order, &self.target, self.elements.len())
    }

    /// Leftover repair rounds (bounded): a terminal atom one bond short pulls
    /// a hypervalent neighbor up a valence, or makes a nitro-like N cationic.
    fn repair(&mut self, total_charge: Option<i32>) {
        // Terminal O of an oxoanion (nitrite, hypochlorite, sulfinate) that a stated negative charge keeps singly bonded.
        let mut anions = total_charge.map_or(0, |q| q.saturating_neg().max(0));
        let mut reserved = vec![false; self.elements.len()];
        let short = self.leftover();
        for i in 0..self.elements.len() {
            if anions > 0 && short[i] == 1 && self.oxoanion_oxygen(i) {
                reserved[i] = true;
                anions -= 1;
            }
        }
        for _ in 0..4 {
            let left = self.leftover();
            if !left.iter().any(|&r| r > 0) {
                break;
            }
            let mut changed = false;
            for i in 0..self.elements.len() {
                // Ring atoms never make a ring S or Se hypervalent.
                if left[i] > 0 && self.degree[i] == 1 && !reserved[i] {
                    changed |= self.raise_neighbor(i, &left);
                }
            }
            if !changed {
                break;
            }
            self.assign();
        }
    }

    /// A terminal O on an N or halogen whose neighbours are all O, or on a
    /// three-coordinate S or Se with a second terminal O.
    fn oxoanion_oxygen(&self, i: usize) -> bool {
        let is = |k: usize, z: u8| self.elements[k].is_some_and(|e| e.atomic_number() == z);
        if !is(i, 8) || self.degree[i] != 1 {
            return false;
        }
        let j = self.neighbors[i][0];
        if (is(j, 16) || is(j, 34)) && self.degree[j] == 3 {
            let oxygens = self.neighbors[j]
                .iter()
                .filter(|&&k| is(k, 8) && self.degree[k] == 1);
            return oxygens.count() > 1;
        }
        let centre = (is(j, 7) && self.degree[j] == 2) || [17, 35, 53].iter().any(|&z| is(j, z));
        centre && self.neighbors[j].iter().all(|&k| is(k, 8))
    }

    fn raise_neighbor(&mut self, i: usize, left: &[i32]) -> bool {
        for k in 0..self.neighbors[i].len() {
            let j = self.neighbors[i][k];
            let Some(e) = self.elements[j] else { continue };
            if left[j] != 0 || self.template[j] {
                continue;
            }
            // Only hypervalent main-group elements move up a valence; a
            // carbon capped by its geometry must stay capped.
            let hypervalent = matches!(e.atomic_number(), 15 | 16 | 17 | 33 | 34 | 35 | 52 | 53);
            if let Some(&next) = e
                .normal_valences()
                .iter()
                .find(|&&v| hypervalent && v as i32 > self.target[j])
            {
                self.target[j] = next as i32;
                return true;
            }
            // Nitro-like N (degree 3), or the centre of an azide, diazo
            // group or isonitrile (degree 2): +1, the terminal atom −1.
            if e.atomic_number() == 7 && self.charge[j] == 0 && matches!(self.degree[j], 2 | 3) {
                self.charge[j] = 1;
                self.target[j] += 1;
                if self.degree[j] == 3 && self.elements[i] == Some(Element::O) {
                    self.prefer_oxide_anion(i);
                }
                if self.degree[j] == 2
                    && self.charge[i] == 0
                    && matches!(self.elements[i].map(|e| e.atomic_number()), Some(6 | 7))
                {
                    // The terminal partner takes the −1 now, so the next
                    // matching makes N=N+=N- (or C-#N+) rather than a
                    // triple bond beside a radical.
                    self.charge[i] = -1;
                    self.target[i] -= 1;
                }
                return true;
            }
        }
        false
    }

    /// Make the terminal oxygen `i` of a cationic nitrogen O⁻ instead of
    /// =O when only that lets the rest of the molecule pair up, as in an
    /// aromatic N-oxide. A nitro group pairs equally well either way and
    /// keeps its =O.
    fn prefer_oxide_anion(&mut self, i: usize) {
        let double = self.unpaired_after_assigning();
        self.charge[i] -= 1;
        self.target[i] -= 1;
        if self.unpaired_after_assigning() >= double {
            self.charge[i] += 1;
            self.target[i] += 1;
        }
    }

    /// Unfilled valence of everything but terminal chalcogens (which can
    /// become anions), with bond orders assigned for the current targets.
    fn unpaired_after_assigning(&mut self) -> i32 {
        self.assign();
        let left = self.leftover();
        (0..self.elements.len())
            .filter(|&i| {
                self.degree[i] != 1 || !matches!(self.elements[i], Some(Element::O | Element::S))
            })
            .map(|i| left[i].max(0))
            .sum()
    }

    fn anion(&self, i: usize, left: &[i32]) -> bool {
        terminal_chalcogen_anion(
            i,
            self.elements,
            &self.degree,
            left,
            &self.neighbors,
            &self.charge,
        )
    }

    /// Total charge minus the charge the structure carries now (the
    /// terminal anions [`Self::build`] will add included).
    fn charge_deficit(&self, q: i32) -> i32 {
        let left = self.leftover();
        let anions = (0..self.elements.len())
            .filter(|&i| self.anion(i, &left))
            .count() as i32;
        q - self.charge.iter().map(|&c| c as i32).sum::<i32>() + anions
    }

    /// A stated positive total charge makes onium centres (N, P, O, S with
    /// their valence filled, next to an atom that can take a multiple bond)
    /// and assigns bond orders again: e.g. pyridinium and iminium N+. Each
    /// round tries the candidates and keeps the one that leaves the least
    /// valence unpaired; ties go to the centre with more heavy-atom
    /// neighbours (a ring N before an exocyclic NH2, whose iminium form is
    /// only another resonance structure).
    fn add_cations(&mut self, q: i32) {
        for _ in 0..self.elements.len() {
            if self.charge_deficit(q) <= 0 {
                return;
            }
            let unpaired = |left: &[i32]| left.iter().map(|&r| r.max(0)).sum::<i32>();
            let before = unpaired(&self.leftover());
            let mut candidates: Vec<usize> = (0..self.elements.len())
                .filter(|&j| self.onium_candidate(j))
                .collect();
            candidates.sort_by_key(|&j| (std::cmp::Reverse(self.heavy_degree(j)), j));
            candidates.truncate(MAX_ONIUM_TRIALS);
            let saved = self.order.clone();
            let mut best: Option<(i32, usize)> = None;
            for &j in &candidates {
                self.target[j] += 1;
                self.assign();
                let after = unpaired(&self.leftover());
                self.target[j] -= 1;
                if after < before && best.is_none_or(|(b, _)| after < b) {
                    best = Some((after, j));
                }
            }
            self.order = saved;
            let Some((_, j)) = best else { return };
            self.charge[j] = 1;
            self.target[j] += 1;
            self.assign();
        }
    }

    /// Positive charge still unplaced after [`Self::add_cations`]: a diazonium
    /// N, then an S, Se, P, halogen or O with one bond more than usual
    /// (sulfonium, phosphonium, iodonium, oxonium), then a multiply bonded O
    /// (acylium, nitrosonium), then a three-coordinate C one bond short.
    fn add_hypervalent_cations(&mut self, q: i32) {
        // The −1 beside an N+ in a diazo group is not there in a diazonium.
        for i in 0..self.elements.len() {
            // The deficit is a pass over the molecule: test the atom first.
            if self.charge[i] == -1
                && self.elements[i] == Some(Element::N)
                && self.degree[i] == 1
                && self.charge_deficit(q) > 0
            {
                self.charge[i] = 0;
                self.target[i] += 1;
                self.assign();
            }
        }
        for zs in [&[16u8, 34, 15, 17, 35, 53, 8][..], &[][..], &[6][..]] {
            for j in 0..self.elements.len() {
                let Some(e) = self.elements[j] else { continue };
                let z = e.atomic_number();
                // An empty list stands for the multiply bonded oxonium.
                let candidate = if zs.is_empty() {
                    z == 8 && self.degree[j] <= 2
                } else {
                    zs.contains(&z)
                };
                if !candidate || self.template[j] || self.charge[j] != 0 {
                    continue;
                }
                // The deficit is a pass over the molecule: test the atom first.
                if self.charge_deficit(q) <= 0 {
                    return;
                }
                if zs.is_empty() {
                    self.try_multiply_bonded_oxonium(j);
                    continue;
                }
                let left = self.leftover()[j];
                // (degree of the cation, valence left over as a neutral atom)
                let fits = match z {
                    16 | 34 => self.degree[j] == 3 && left == 1,
                    15 => self.degree[j] == 4 && left == 1,
                    17 | 35 | 53 => self.degree[j] == 2 && left == 1,
                    8 => self.degree[j] == 3 && left == 0,
                    _ => self.degree[j] == 3 && left == 1,
                };
                if fits {
                    self.charge[j] = 1;
                    if left == 1 {
                        self.target[j] -= 1;
                    }
                    self.assign();
                }
            }
        }
    }

    /// Make O `j` cationic with one more bond, if that pairs up a neighbour
    /// left short (C≡O+, N≡O+).
    fn try_multiply_bonded_oxonium(&mut self, j: usize) {
        if self.elements[j] != Some(Element::O) || self.degree[j] > 2 {
            return;
        }
        let unpaired = |left: Vec<i32>| left.into_iter().map(|r| r.max(0)).sum::<i32>();
        let before = unpaired(self.leftover());
        self.target[j] += 1;
        self.assign();
        if unpaired(self.leftover()) < before {
            self.charge[j] = 1;
        } else {
            self.target[j] -= 1;
            self.assign();
        }
    }

    fn heavy_degree(&self, j: usize) -> usize {
        self.neighbors[j]
            .iter()
            .filter(|&&k| self.elements[k].is_some_and(|e| e.atomic_number() != 1))
            .count()
    }

    fn onium_candidate(&self, j: usize) -> bool {
        let Some(e) = self.elements[j] else {
            return false;
        };
        let valence = match e.atomic_number() {
            7 | 15 => 3,
            8 | 16 => 2,
            _ => return false,
        };
        !self.template[j]
            && self.charge[j] == 0
            && self.degree[j] == valence
            && self.target[j] == valence as i32
            && self.neighbors[j]
                .iter()
                .any(|&k| self.target[k] > self.degree[k] as i32)
    }

    /// Infer carboxylate charges in a zwitterion with explicit ammonium H
    /// atoms. Keep separate components and ambiguous charge assignments out
    /// of this inference.
    fn infer_ammonium_carboxylates(&mut self) {
        let ammoniums: Vec<usize> = self
            .elements
            .iter()
            .enumerate()
            .filter_map(|(i, &e)| {
                (e == Some(Element::N)
                    && self.degree[i] == 4
                    && self.charge[i] == 1
                    && self.neighbors[i]
                        .iter()
                        .any(|&j| self.elements[j] == Some(Element::H)))
                .then_some(i)
            })
            .collect();
        if ammoniums.is_empty() {
            return;
        }

        let left = self.leftover();
        let candidates: Vec<bool> = self
            .neighbors
            .iter()
            .enumerate()
            .map(|(i, neighbors)| {
                let [carbon] = neighbors.as_slice() else {
                    return false;
                };
                let carbon = *carbon;
                self.elements[i] == Some(Element::O)
                    && self.charge[i] == 0
                    && left[i] == 1
                    && self.elements[carbon] == Some(Element::C)
                    && self.degree[carbon] == 3
                    && self.charge[carbon] == 0
                    && left[carbon] == 0
                    && self.neighbors[carbon].iter().any(|&j| {
                        self.elements[j] == Some(Element::O)
                            && self.degree[j] == 1
                            && self.charge[j] == 0
                            && left[j] == 0
                    })
            })
            .collect();

        let mut visited = vec![false; self.elements.len()];
        for seed in ammoniums {
            if visited[seed] {
                continue;
            }
            let mut stack = vec![seed];
            visited[seed] = true;
            let mut net_charge = 0;
            let mut carboxylates = Vec::new();
            while let Some(i) = stack.pop() {
                net_charge += i32::from(self.charge[i]) - i32::from(self.anion(i, &left));
                if candidates[i] {
                    carboxylates.push(i);
                }
                for &neighbor in &self.neighbors[i] {
                    if !visited[neighbor] {
                        visited[neighbor] = true;
                        stack.push(neighbor);
                    }
                }
            }
            if net_charge >= carboxylates.len() as i32 {
                for i in carboxylates {
                    self.charge[i] = -1;
                }
            }
        }
    }

    /// A stated total charge: a positive one makes onium centres first (see
    /// [`Self::add_cations`]); a negative one goes to atoms left one bond
    /// short, electronegative ones first.
    fn distribute_charge(&mut self, total_charge: Option<i32>) {
        let Some(q) = total_charge else { return };
        self.add_cations(q);
        self.add_hypervalent_cations(q);
        let n = self.elements.len();
        let left = self.leftover();
        let mut deficit = self.charge_deficit(q);
        // A four-coordinate Al takes a negative charge, as B does, and so
        // does the centre of a trihalide.
        for (i, &spare) in left.iter().enumerate() {
            let Some(e) = self.elements[i] else { continue };
            let takes = match e.atomic_number() {
                13 => self.degree[i] == 4,
                17 | 35 | 53 => self.degree[i] == 2 && spare == 1,
                _ => false,
            };
            if deficit < 0 && takes && self.charge[i] == 0 {
                self.charge[i] = -1;
                self.target[i] = if e.atomic_number() == 13 { 4 } else { 2 };
                deficit += 1;
            }
        }
        for z in [8u8, 16, 7, 6] {
            for i in 0..n {
                if deficit >= 0 {
                    return;
                }
                if left[i] == 1
                    && self.charge[i] == 0
                    && self.elements[i].is_some_and(|e| e.atomic_number() == z)
                    && !self.anion(i, &left)
                {
                    self.charge[i] = -1;
                    deficit += 1;
                }
            }
        }
    }

    fn build(mut self, implicit_h: bool) -> Molecule {
        let left = self.leftover();
        let mut builder = MoleculeBuilder::new();
        for i in 0..self.elements.len() {
            let mut atom = match self.elements[i] {
                Some(e) => Atom::new(e),
                None => {
                    let mut a = Atom::new(Element::C);
                    a.wildcard = true;
                    a
                }
            };
            if self.anion(i, &left) {
                self.charge[i] = -1;
            }
            atom.charge = self.charge[i];
            // Every hydrogen of a coordinate file is an atom: never add
            // implicit hydrogens, and leave unsatisfied valence as radicals.
            // Without any hydrogen atom, hydrogens are implicit.
            if !implicit_h {
                atom.hydrogen_count = Some(0);
            }
            builder.add_atom(atom);
        }
        for (k, &(a, b)) in self.edges.iter().enumerate() {
            let bond = match self.order[k] {
                1 => BondOrder::Single,
                2 => BondOrder::Double,
                _ => BondOrder::Triple,
            };
            builder
                .add_bond(AtomIdx(a as u32), AtomIdx(b as u32), bond)
                .expect("perceived bond endpoints are valid atoms");
        }
        builder.build()
    }
}

/// Template bond order of a bond inside one standard residue, else 1.
fn template_order(
    residues: Option<&[super::HubResidueAtom]>,
    template: &[bool],
    a: usize,
    b: usize,
) -> u8 {
    let Some(r) = residues else { return 1 };
    let (x, y) = (&r[a], &r[b]);
    let same = x.residue_name == y.residue_name
        && x.residue_number == y.residue_number
        && x.chain == y.chain;
    if template[a]
        && same
        && super::residues::is_double_bond(&x.residue_name, &x.atom_name, &y.atom_name)
    {
        2
    } else {
        1
    }
}

/// A terminal O/S one bond short next to a cation (nitro-like): −1.
fn terminal_chalcogen_anion(
    i: usize,
    elements: &[Option<Element>],
    degree: &[usize],
    left: &[i32],
    neighbors: &[Vec<usize>],
    charge: &[i8],
) -> bool {
    matches!(elements[i].map(|e| e.atomic_number()), Some(8 | 16))
        && degree[i] == 1
        && left[i] == 1
        && charge[i] == 0
        && neighbors[i].iter().any(|&j| charge[j] > 0)
}

fn initial_target(e: Element, degree: usize, charge: &mut i8) -> i32 {
    let z = e.atomic_number();
    if z == 7 && degree == 4 {
        *charge = 1;
        return 4;
    }
    if z == 5 && degree == 4 {
        *charge = -1;
        return 4;
    }
    let valences = e.normal_valences();
    if valences.is_empty() {
        return degree as i32;
    }
    valences
        .iter()
        .find(|&&v| v as usize >= degree)
        .map(|&v| v as i32)
        .unwrap_or(degree as i32)
}

fn angle(a: &[f64; 3], center: &[f64; 3], b: &[f64; 3]) -> f64 {
    let u = [a[0] - center[0], a[1] - center[1], a[2] - center[2]];
    let v = [b[0] - center[0], b[1] - center[1], b[2] - center[2]];
    let dot = u[0] * v[0] + u[1] * v[1] + u[2] * v[2];
    let norm = (u[0] * u[0] + u[1] * u[1] + u[2] * u[2]).sqrt()
        * (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt();
    if norm == 0.0 {
        return 0.0;
    }
    (dot / norm).clamp(-1.0, 1.0).acos().to_degrees()
}

fn leftover(edges: &[(usize, usize)], order: &[u8], target: &[i32], n: usize) -> Vec<i32> {
    let mut used = vec![0i32; n];
    for (k, &(a, b)) in edges.iter().enumerate() {
        used[a] += order[k] as i32;
        used[b] += order[k] as i32;
    }
    (0..n).map(|i| target[i] - used[i]).collect()
}

/// Onium centres tried per added positive charge.
const MAX_ONIUM_TRIALS: usize = 64;

/// Bonds at most this fraction of the covalent radius sum are matched before
/// longer ones.
const SHORT_BOND: f64 = 0.93;

/// Raise bond orders by repeated maximum matchings of atoms with valence
/// left over, starting again from single bonds. Each round first matches
/// short bonds only, then extends the matching over every candidate bond.
fn assign_orders(
    edges: &[(usize, usize)],
    degree: &[usize],
    ratio: &[f64],
    base: &[u8],
    order: &mut [u8],
    target: &[i32],
    n: usize,
) {
    order.copy_from_slice(base);
    for _round in 0..2 {
        let left = leftover(edges, order, target, n);
        let candidates: Vec<usize> = (0..edges.len())
            .filter(|&k| {
                let (a, b) = edges[k];
                order[k] < 3 && left[a] > 0 && left[b] > 0 && ratio[k].is_finite()
            })
            .collect();
        if candidates.is_empty() {
            return;
        }
        let mut candidates = candidates;
        // Bonds to terminal atoms (C=O, S=O, C#N) first, then by length.
        let terminal = |k: usize| degree[edges[k].0] == 1 || degree[edges[k].1] == 1;
        candidates.sort_by(|&a, &b| {
            terminal(b)
                .cmp(&terminal(a))
                .then(ratio[a].total_cmp(&ratio[b]))
        });
        let mut local: HashMap<usize, usize> = HashMap::new();
        let mut atoms: Vec<usize> = Vec::new();
        for &k in &candidates {
            for v in [edges[k].0, edges[k].1] {
                local.entry(v).or_insert_with(|| {
                    atoms.push(v);
                    atoms.len() - 1
                });
            }
        }
        let mut short: Vec<Vec<usize>> = vec![Vec::new(); atoms.len()];
        let mut adj: Vec<Vec<usize>> = vec![Vec::new(); atoms.len()];
        let mut edge_of: HashMap<(usize, usize), usize> = HashMap::new();
        for &k in &candidates {
            let (a, b) = (local[&edges[k].0], local[&edges[k].1]);
            adj[a].push(b);
            adj[b].push(a);
            if ratio[k] <= SHORT_BOND {
                short[a].push(b);
                short[b].push(a);
            }
            edge_of.insert((a.min(b), a.max(b)), k);
        }
        // Greedy start in bond-length order (shortest first), then augment:
        // augmenting paths only grow the matching, so a short bond stays
        // paired unless the larger matching needs otherwise.
        let mut mate = vec![NONE; atoms.len()];
        for &k in &candidates {
            let (a, b) = (local[&edges[k].0], local[&edges[k].1]);
            if ratio[k] <= SHORT_BOND && mate[a] == NONE && mate[b] == NONE {
                mate[a] = b;
                mate[b] = a;
            }
        }
        let mate = max_matching(&short, mate);
        let mate = max_matching(&adj, mate);
        for (v, &w) in mate.iter().enumerate() {
            if w != NONE && v < w {
                order[edge_of[&(v, w)]] += 1;
            }
        }
    }
}

fn connectivity(
    elements: &[Option<Element>],
    positions: &[[f64; 3]],
    tolerance: f64,
) -> Vec<Vec<usize>> {
    let n = elements.len();
    let radius: Vec<f64> = elements
        .iter()
        .map(|e| e.map_or(0.0, |e| e.covalent_radius() as f64))
        .collect();
    let max_r = radius.iter().copied().fold(0.0, f64::max);
    let cell = (2.0 * max_r + tolerance).max(1.0);
    let key = |p: &[f64; 3]| {
        [
            (p[0] / cell).floor() as i64,
            (p[1] / cell).floor() as i64,
            (p[2] / cell).floor() as i64,
        ]
    };
    let mut grid: HashMap<[i64; 3], Vec<usize>> = HashMap::new();
    for (i, p) in positions.iter().enumerate() {
        if elements[i].is_some() {
            grid.entry(key(p)).or_default().push(i);
        }
    }
    let mut neighbors = vec![Vec::new(); n];
    for i in 0..n {
        if elements[i].is_none() || max_bonds(elements[i].unwrap().atomic_number()) == 0 {
            continue;
        }
        let c = key(&positions[i]);
        for dx in -1..=1 {
            for dy in -1..=1 {
                for dz in -1..=1 {
                    let Some(bucket) = grid.get(&[
                        c[0].saturating_add(dx),
                        c[1].saturating_add(dy),
                        c[2].saturating_add(dz),
                    ]) else {
                        continue;
                    };
                    for &j in bucket {
                        if j <= i || max_bonds(elements[j].unwrap().atomic_number()) == 0 {
                            continue;
                        }
                        let d = distance(&positions[i], &positions[j]);
                        if d > MIN_BOND && d <= radius[i] + radius[j] + tolerance {
                            neighbors[i].push(j);
                            neighbors[j].push(i);
                        }
                    }
                }
            }
        }
    }
    for list in &mut neighbors {
        list.sort_unstable();
    }
    neighbors
}

/// Remove the longest bonds of atoms bonded beyond their element's maximum.
fn trim_overbonded(
    elements: &[Option<Element>],
    positions: &[[f64; 3]],
    neighbors: &mut [Vec<usize>],
    cation: bool,
) {
    let n = elements.len();
    for i in 0..n {
        let Some(e) = elements[i] else { continue };
        // A stated positive charge allows an oxonium O.
        let max = match e.atomic_number() {
            8 if cation => 3,
            z => max_bonds(z),
        };
        while neighbors[i].len() > max {
            let &far = neighbors[i]
                .iter()
                .max_by(|&&a, &&b| {
                    distance(&positions[i], &positions[a])
                        .total_cmp(&distance(&positions[i], &positions[b]))
                })
                .expect("non-empty neighbor list");
            neighbors[i].retain(|&j| j != far);
            neighbors[far].retain(|&j| j != i);
        }
    }
}

/// Maximum matching of a general graph (Edmonds' blossom algorithm),
/// extending `mate` (`mate[v]` is the partner of `v`, or `NONE`). Adjacency
/// lists are tried in order, so earlier neighbors are preferred.
fn max_matching(adj: &[Vec<usize>], mut mate: Vec<usize>) -> Vec<usize> {
    let n = adj.len();
    for v in 0..n {
        if mate[v] == NONE
            && let Some(&w) = adj[v].iter().find(|&&w| mate[w] == NONE)
        {
            mate[v] = w;
            mate[w] = v;
        }
    }
    let mut search = Search::new(n);
    for root in 0..n {
        if mate[root] == NONE {
            let end = search.find_path(root, adj, &mate);
            let mut v = end;
            while v != NONE {
                let pv = search.parent[v];
                let next = mate[pv];
                mate[v] = pv;
                mate[pv] = v;
                v = next;
            }
        }
    }
    mate
}

struct Search {
    used: Vec<bool>,
    parent: Vec<usize>,
    base: Vec<usize>,
    blossom: Vec<bool>,
    queue: std::collections::VecDeque<usize>,
}

impl Search {
    fn new(n: usize) -> Self {
        Self {
            used: vec![false; n],
            parent: vec![NONE; n],
            base: (0..n).collect(),
            blossom: vec![false; n],
            queue: std::collections::VecDeque::new(),
        }
    }

    fn lca(&self, mut a: usize, mut b: usize, mate: &[usize]) -> usize {
        let mut seen = vec![false; self.base.len()];
        loop {
            a = self.base[a];
            seen[a] = true;
            if mate[a] == NONE {
                break;
            }
            a = self.parent[mate[a]];
        }
        loop {
            b = self.base[b];
            if seen[b] {
                return b;
            }
            b = self.parent[mate[b]];
        }
    }

    fn mark_path(&mut self, mut v: usize, b: usize, mut child: usize, mate: &[usize]) {
        while self.base[v] != b {
            self.blossom[self.base[v]] = true;
            self.blossom[self.base[mate[v]]] = true;
            self.parent[v] = child;
            child = mate[v];
            v = self.parent[mate[v]];
        }
    }

    fn find_path(&mut self, root: usize, adj: &[Vec<usize>], mate: &[usize]) -> usize {
        let n = adj.len();
        self.used.iter_mut().for_each(|x| *x = false);
        self.parent.iter_mut().for_each(|x| *x = NONE);
        for (i, b) in self.base.iter_mut().enumerate() {
            *b = i;
        }
        self.queue.clear();
        self.used[root] = true;
        self.queue.push_back(root);
        while let Some(v) = self.queue.pop_front() {
            for &to in &adj[v] {
                if self.base[v] == self.base[to] || mate[v] == to {
                    continue;
                }
                if to == root || (mate[to] != NONE && self.parent[mate[to]] != NONE) {
                    let current = self.lca(v, to, mate);
                    self.blossom.iter_mut().for_each(|x| *x = false);
                    self.mark_path(v, current, to, mate);
                    self.mark_path(to, current, v, mate);
                    for i in 0..n {
                        if self.blossom[self.base[i]] {
                            self.base[i] = current;
                            if !self.used[i] {
                                self.used[i] = true;
                                self.queue.push_back(i);
                            }
                        }
                    }
                } else if self.parent[to] == NONE {
                    self.parent[to] = v;
                    if mate[to] == NONE {
                        return to;
                    }
                    let next = mate[to];
                    self.used[next] = true;
                    self.queue.push_back(next);
                }
            }
        }
        NONE
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn matching_on_odd_cycle_with_tail() {
        // Pentagon 0-1-2-3-4-0 plus pendant 5 on 0: perfect matching exists.
        let adj = vec![
            vec![1, 4, 5],
            vec![0, 2],
            vec![1, 3],
            vec![2, 4],
            vec![3, 0],
            vec![0],
        ];
        let mate = max_matching(&adj, vec![NONE; adj.len()]);
        assert!(mate.iter().all(|&m| m != NONE));
    }

    #[test]
    fn geometry_capacity_of_ring_bonds_and_crowded_atoms() {
        // A flat five-membered carbon ring with an NH2 (5) and an unknown
        // atom (6) outside it.
        let mut positions: Vec<[f64; 3]> = (0..5)
            .map(|i| {
                let angle = f64::from(i) * std::f64::consts::TAU / 5.0;
                [1.2 * angle.cos(), 1.2 * angle.sin(), 0.0]
            })
            .collect();
        positions.push([2.6, 0.0, 0.0]);
        positions.push([0.8, 2.5, 0.0]);
        let mut elements = vec![Some(Element::C); 5];
        elements.extend([Some(Element::N), None]);
        let edges = [(0, 1), (1, 2), (2, 3), (3, 4), (4, 0), (0, 5), (1, 6)];
        let mut neighbors = vec![Vec::new(); 7];
        for &(a, b) in &edges {
            neighbors[a].push(b);
            neighbors[b].push(a);
        }
        let ratio = [0.90, 0.95, 0.99, 0.95, 0.95, 0.90, 0.95];
        let capacity = geometry::capacity(&elements, &positions, &neighbors, &edges, &ratio);
        // In the flat ring: capped, and a bond too long to be multiple.
        assert_eq!(capacity.ratio[..3], [0.90, 0.92, f64::INFINITY]);
        // The NH2 donates into the ring, so its bond comes last.
        assert_eq!(capacity.ratio[5], 0.99);
        assert_eq!(capacity.ratio[6], f64::INFINITY);
        // An atom without an element has no bond length to judge.
        assert_eq!(capacity.extra[6], 0);

        // Four neighbours: only elements with a higher valence take more.
        let positions = [
            [0.0; 3],
            [1.0, 1.0, 1.0],
            [-1.0, -1.0, 1.0],
            [-1.0, 1.0, -1.0],
            [1.0, -1.0, -1.0],
        ];
        let edges = [(0, 1), (0, 2), (0, 3), (0, 4)];
        let neighbors = [vec![1, 2, 3, 4], vec![0], vec![0], vec![0], vec![0]];
        for (centre, extra) in [(Element::S, 2), (Element::C, 0)] {
            let mut elements = [Some(Element::C); 5];
            elements[0] = Some(centre);
            let capacity =
                geometry::capacity(&elements, &positions, &neighbors, &edges, &[0.98; 4]);
            assert_eq!(capacity.extra[0], extra);
        }
    }
}
