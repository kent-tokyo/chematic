//! Conformer ensemble: a molecule with multiple sets of 3D coordinates.

use std::fmt;

use chematic_core::{AtomIdx, BondOrder, Molecule};
use chematic_smarts::{
    AtomPrimitive, AtomQuery, BondPrimitive, BondQuery, MatchConfig, QueryMolecule,
    find_matches_with_config, find_matches_with_rings_and_config_checked,
};

use crate::align::align_coords;
use crate::coords::Coords3D;

#[path = "conformer/partial_alignment_bound.rs"]
mod partial_alignment_bound;
#[path = "conformer/partial_distance_bound.rs"]
mod partial_distance_bound;
#[path = "conformer/symmetry_witness.rs"]
mod symmetry_witness;

// ---------------------------------------------------------------------------
// Error type
// ---------------------------------------------------------------------------

#[derive(Debug, PartialEq)]
#[non_exhaustive]
pub enum ConformerError {
    AtomCountMismatch { expected: usize, got: usize },
}

impl fmt::Display for ConformerError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            ConformerError::AtomCountMismatch { expected, got } => {
                write!(f, "conformer has {got} atoms but molecule has {expected}")
            }
        }
    }
}

impl std::error::Error for ConformerError {}

// ---------------------------------------------------------------------------
// ConformerEnsemble
// ---------------------------------------------------------------------------

/// A molecule paired with zero or more sets of 3D coordinates.
///
/// Conformer indices are contiguous; `remove_conformer` shifts all subsequent
/// indices down by one (Vec::remove semantics).
pub struct ConformerEnsemble {
    mol: Molecule,
    conformers: Vec<Coords3D>,
}

impl ConformerEnsemble {
    /// Create an ensemble with no conformers.
    pub fn new(mol: Molecule) -> Self {
        Self {
            mol,
            conformers: Vec::new(),
        }
    }

    /// Create an ensemble pre-loaded with one conformer.
    ///
    /// Returns an error if `coords.atom_count() != mol.atom_count()`.
    pub fn with_conformer(mol: Molecule, coords: Coords3D) -> Result<Self, ConformerError> {
        let expected = mol.atom_count();
        let got = coords.atom_count();
        if got != expected {
            return Err(ConformerError::AtomCountMismatch { expected, got });
        }
        Ok(Self {
            mol,
            conformers: vec![coords],
        })
    }

    /// The molecule (topology only; no coordinates).
    pub fn mol(&self) -> &Molecule {
        &self.mol
    }

    /// Number of conformers currently stored.
    pub fn conformer_count(&self) -> usize {
        self.conformers.len()
    }

    /// Append a conformer.
    ///
    /// Returns the index of the newly added conformer, or an error if the
    /// atom count does not match.
    pub fn add_conformer(&mut self, coords: Coords3D) -> Result<usize, ConformerError> {
        let expected = self.mol.atom_count();
        let got = coords.atom_count();
        if got != expected {
            return Err(ConformerError::AtomCountMismatch { expected, got });
        }
        let idx = self.conformers.len();
        self.conformers.push(coords);
        Ok(idx)
    }

    /// Return a reference to the conformer at `idx`, or `None` if out of range.
    pub fn get_conformer(&self, idx: usize) -> Option<&Coords3D> {
        self.conformers.get(idx)
    }

    /// Return a mutable reference to the conformer at `idx`, or `None` if out of range.
    /// If its atom count is changed, comparison methods reject that conformer.
    pub fn get_conformer_mut(&mut self, idx: usize) -> Option<&mut Coords3D> {
        self.conformers.get_mut(idx)
    }

    /// Replace a conformer while preserving the molecule's atom count.
    ///
    /// Returns the previous conformer, `Ok(None)` for an out-of-range index,
    /// or an error without modifying the ensemble when the count differs.
    pub fn replace_conformer(
        &mut self,
        idx: usize,
        coords: Coords3D,
    ) -> Result<Option<Coords3D>, ConformerError> {
        let Some(existing) = self.conformers.get_mut(idx) else {
            return Ok(None);
        };
        let expected = self.mol.atom_count();
        let got = coords.atom_count();
        if expected != got {
            return Err(ConformerError::AtomCountMismatch { expected, got });
        }
        Ok(Some(std::mem::replace(existing, coords)))
    }

    /// Remove and return the conformer at `idx`.
    ///
    /// All conformers with index > `idx` shift down by one.
    /// Returns `None` if `idx` is out of range.
    pub fn remove_conformer(&mut self, idx: usize) -> Option<Coords3D> {
        if idx < self.conformers.len() {
            Some(self.conformers.remove(idx))
        } else {
            None
        }
    }

    /// RMSD between conformers `a` and `b` **without** superposition.
    ///
    /// Returns `None` if either index is out of range or a conformer has a different
    /// atom count from the molecule. Empty molecules return `Some(0.0)`.
    pub fn conformer_rmsd_no_align(&self, a: usize, b: usize) -> Option<f64> {
        let ca = self.conformers.get(a)?;
        let cb = self.conformers.get(b)?;
        let n = self.mol.atom_count();
        if ca.atom_count() != n || cb.atom_count() != n {
            return None;
        }
        if n == 0 {
            return Some(0.0);
        }
        let sum_sq: f64 = (0..n)
            .map(|i| {
                let idx = AtomIdx(i as u32);
                let pa = ca.get(idx);
                let pb = cb.get(idx);
                let dx = pa.x - pb.x;
                let dy = pa.y - pb.y;
                let dz = pa.z - pb.z;
                dx * dx + dy * dy + dz * dz
            })
            .sum();
        Some((sum_sq / n as f64).sqrt())
    }

    /// Kabsch-aligned RMSD between conformers `a` and `b`.
    ///
    /// Finds the rigid-body rotation (no scaling) that minimises RMSD, then
    /// returns that minimum RMSD.  Returns `None` if either index is out of
    /// range or a conformer has a different atom count from the molecule.
    pub fn conformer_rmsd(&self, a: usize, b: usize) -> Option<f64> {
        let ca = self.conformers.get(a)?;
        let cb = self.conformers.get(b)?;
        let n = self.mol.atom_count();
        if ca.atom_count() != n || cb.atom_count() != n {
            return None;
        }
        Some(kabsch_rmsd(ca, cb, n))
    }

    /// Symmetry-aware Kabsch RMSD between conformers `a` and `b`: the minimum
    /// [`conformer_rmsd`]-style RMSD over every way `b`'s atoms can be
    /// relabelled onto `a`'s that is consistent with the molecule's own graph
    /// symmetry (automorphisms), not just the identity relabelling.
    ///
    /// See [`rmsd_symmetric`] for the algorithm, including conjugated
    /// terminal-group symmetrization.
    ///
    /// Returns `None` if either index is out of range or a conformer has a
    /// different atom count from the molecule.
    pub fn conformer_rmsd_symmetric(&self, a: usize, b: usize) -> Option<f64> {
        let ca = self.conformers.get(a)?;
        let cb = self.conformers.get(b)?;
        if ca.atom_count() != self.mol.atom_count() || cb.atom_count() != self.mol.atom_count() {
            return None;
        }
        Some(rmsd_symmetric(&self.mol, ca, cb))
    }

    /// Compute the 12 USR shape descriptors for conformer `idx`.
    ///
    /// Returns `None` if `idx` is out of range or the conformer has a
    /// different atom count from the molecule.
    pub fn conformer_usr_descriptors(&self, idx: usize) -> Option<[f64; 12]> {
        let c = self.conformers.get(idx)?;
        if c.atom_count() != self.mol.atom_count() {
            return None;
        }
        let pts: Vec<[f64; 3]> = c.points.iter().map(|p| [p.x, p.y, p.z]).collect();
        Some(crate::usr::usr_descriptors(&pts))
    }

    /// Cluster conformers by Kabsch-aligned RMSD and return the indices of
    /// representative conformers to keep (one per cluster).
    ///
    /// Uses a **greedy leader-linkage** algorithm: conformers are visited in
    /// index order; each is compared against the representative (first member)
    /// of every existing cluster via [`conformer_rmsd`]. If the RMSD to any
    /// cluster leader is strictly less than `rms_threshold`, the conformer joins
    /// that cluster and is discarded. Otherwise it starts a new cluster and is kept.
    ///
    /// # Returns
    /// Indices of kept conformers in ascending order, at most one per cluster.
    /// - Empty ensemble → `[]`
    /// - Single conformer → `[0]`
    /// - `rms_threshold <= 0.0` → all indices kept
    ///
    /// # Example
    /// ```rust,ignore
    /// // Remove near-duplicate conformers within 0.5 Å RMSD
    /// let kept = ensemble.cluster_conformers_by_rms(0.5);
    /// ```
    pub fn cluster_conformers_by_rms(&self, rms_threshold: f64) -> Vec<usize> {
        let n = self.conformers.len();
        if n == 0 {
            return vec![];
        }
        if rms_threshold <= 0.0 {
            return (0..n).collect();
        }
        let mut leaders: Vec<usize> = Vec::new();
        'outer: for i in 0..n {
            for &leader in &leaders {
                let rmsd = self.conformer_rmsd(i, leader).unwrap_or(f64::INFINITY);
                if rmsd < rms_threshold {
                    continue 'outer; // duplicate — skip
                }
            }
            leaders.push(i); // new cluster representative
        }
        leaders
    }

    /// Cluster conformers by symmetry-aware, Kabsch-aligned RMSD.
    ///
    /// Uses the same greedy leader-linkage and strict threshold as
    /// [`cluster_conformers_by_rms`](Self::cluster_conformers_by_rms), but
    /// compares each conformer with [`rmsd_symmetric`]. Equivalent atom
    /// permutations (including conjugated terminal O/N groups) therefore do
    /// not create spurious clusters. Malformed conformers are kept as separate
    /// leaders. The molecule's automorphisms are computed
    /// once for the whole ensemble instead of once per pairwise comparison.
    /// This can be expensive for molecules with many automorphisms.
    pub fn cluster_conformers_by_rms_symmetric(&self, rms_threshold: f64) -> Vec<usize> {
        let n = self.conformers.len();
        if n == 0 {
            return Vec::new();
        }
        if rms_threshold <= 0.0 {
            return (0..n).collect();
        }
        let atom_count = self.mol.atom_count();
        if atom_count == 0 {
            let mut kept_empty = false;
            return self
                .conformers
                .iter()
                .enumerate()
                .filter_map(|(i, c)| {
                    if c.atom_count() != 0 || !kept_empty {
                        if c.atom_count() == 0 {
                            kept_empty = true;
                        }
                        Some(i)
                    } else {
                        None
                    }
                })
                .collect();
        }
        let mappings = symmetry_mappings(&self.mol);
        let mut leaders: Vec<usize> = Vec::new();
        'outer: for i in 0..n {
            for &leader in &leaders {
                if self.conformers[i].atom_count() != atom_count
                    || self.conformers[leader].atom_count() != atom_count
                {
                    continue;
                }
                let rmsd = min_rmsd_over_mappings(
                    &self.conformers[i],
                    &self.conformers[leader],
                    &mappings,
                    atom_count,
                    rms_threshold,
                );
                if rmsd < rms_threshold {
                    continue 'outer;
                }
            }
            leaders.push(i);
        }
        leaders
    }

    /// Return the `(index, rmsd)` of the first existing conformer within
    /// `rmsd_threshold` Å of `coords` after Kabsch superposition, or `None` if
    /// no existing conformer is within the threshold (including an empty
    /// ensemble, or `rmsd_threshold <= 0.0` — the "no pruning" convention this
    /// type's duplicate-checking methods all share). A candidate with an
    /// incompatible atom count never matches; malformed stored conformers are skipped.
    ///
    /// Used by ensemble generators to discard near-duplicate structures before
    /// adding them, while still reporting *which* existing conformer matched
    /// and at what RMSD (needed to record provenance for a discarded
    /// candidate, not just a yes/no). O(k) Kabsch operations where k is the
    /// current ensemble size.
    pub fn find_duplicate(&self, coords: &Coords3D, rmsd_threshold: f64) -> Option<(usize, f64)> {
        if rmsd_threshold <= 0.0 {
            return None;
        }
        let n = self.mol.atom_count();
        if coords.atom_count() != n {
            return None;
        }
        self.conformers
            .iter()
            .enumerate()
            .filter(|(_, existing)| existing.atom_count() == n)
            .map(|(i, existing)| (i, kabsch_rmsd(coords, existing, n)))
            .find(|(_, rmsd)| *rmsd < rmsd_threshold)
    }

    /// Return `true` if `coords` is within `rmsd_threshold` Å of any existing
    /// conformer after Kabsch superposition. Thin wrapper over
    /// [`find_duplicate`](Self::find_duplicate) for callers that only need the
    /// yes/no answer.
    pub fn is_duplicate(&self, coords: &Coords3D, rmsd_threshold: f64) -> bool {
        self.find_duplicate(coords, rmsd_threshold).is_some()
    }

    /// Symmetry-aware counterpart to [`find_duplicate`](Self::find_duplicate):
    /// the `(index, rmsd)` of the first existing conformer within
    /// `rmsd_threshold` Å under [`rmsd_symmetric`] (automorphism-aware) rather
    /// than plain fixed-index Kabsch RMSD. Correct on molecules with
    /// interchangeable substituents (e.g. a terminal `-CF3`, see
    /// `symmetric_rmsd_recovers_zero_when_fixed_index_rmsd_is_wrong` in this
    /// module's tests) where `find_duplicate` can treat truly-identical
    /// conformers as distinct. Automorphisms are computed once per call and
    /// reused for each stored conformer. A candidate with an incompatible
    /// atom count never matches; malformed stored conformers are skipped.
    pub fn find_duplicate_symmetric(
        &self,
        coords: &Coords3D,
        rmsd_threshold: f64,
    ) -> Option<(usize, f64)> {
        if rmsd_threshold <= 0.0 {
            return None;
        }
        let n = self.mol.atom_count();
        if coords.atom_count() != n || !self.conformers.iter().any(|c| c.atom_count() == n) {
            return None;
        }
        let mappings = if n == 0 {
            Vec::new()
        } else {
            symmetry_mappings(&self.mol)
        };
        self.find_duplicate_with_mappings(coords, rmsd_threshold, &mappings)
    }

    /// Search using mappings already verified complete for this molecule.
    pub(crate) fn find_duplicate_with_mappings(
        &self,
        coords: &Coords3D,
        rmsd_threshold: f64,
        mappings: &[Vec<AtomIdx>],
    ) -> Option<(usize, f64)> {
        let n = self.mol.atom_count();
        if rmsd_threshold <= 0.0 || coords.atom_count() != n {
            return None;
        }
        self.conformers
            .iter()
            .enumerate()
            .filter(|(_, existing)| existing.atom_count() == n)
            .map(|(i, existing)| (i, rmsd_with_mappings(coords, existing, mappings, n)))
            .find(|(_, rmsd)| *rmsd < rmsd_threshold)
    }

    /// Thin wrapper over
    /// [`find_duplicate_symmetric`](Self::find_duplicate_symmetric) for
    /// callers that only need the yes/no answer.
    pub fn is_duplicate_symmetric(&self, coords: &Coords3D, rmsd_threshold: f64) -> bool {
        self.find_duplicate_symmetric(coords, rmsd_threshold)
            .is_some()
    }

    /// Mean pairwise USR dissimilarity across all conformers.
    ///
    /// Returns a value in `[0.0, 1.0]`: 0.0 means all conformers are identical
    /// shapes; values closer to 1.0 indicate a highly diverse ensemble.
    /// Returns 0.0 for ensembles with fewer than 2 valid conformers. Conformers
    /// whose atom count no longer matches the molecule are excluded.
    pub fn conformer_diversity_usr(&self) -> f64 {
        let n = self.conformers.len();
        if n < 2 {
            return 0.0;
        }
        let descs: Vec<[f64; 12]> = (0..n)
            .filter_map(|i| self.conformer_usr_descriptors(i))
            .collect();
        let mut total = 0.0;
        let mut count = 0usize;
        for i in 0..descs.len() {
            for j in i + 1..descs.len() {
                total += 1.0 - crate::usr::usr_similarity(&descs[i], &descs[j]);
                count += 1;
            }
        }
        if count == 0 {
            0.0
        } else {
            total / count as f64
        }
    }
}

// ---------------------------------------------------------------------------
// Symmetry-aware (automorphism-brute-force) RMSD
// ---------------------------------------------------------------------------

/// Symmetry-aware Kabsch RMSD between two conformers of the *same* molecule
/// topology (same atom count, same connectivity), ported from RDKit's
/// `GetBestRMS` (`Code/GraphMol/MolAlign/AlignMolecules.cpp`, pinned commit
/// `e74e7b0a5a2fc4e7f77c04ec26a61d4b8edbf22f` — see
/// `scripts/mmff94_provenance/PROVENANCE.md` for this project's pinning
/// convention): enumerate every automorphism of `mol` (self-match with
/// `uniquify: false`, matching RDKit's own `SubstructMatch(..., uniquify=false)`
/// self-match step) via VF2, and return the minimum Kabsch-aligned RMSD over
/// every automorphism-consistent relabelling of `coords_b` onto `coords_a`.
/// Brute force over all matches, same as RDKit — no pruning, no Hungarian
/// assignment.
///
/// A plain (non-symmetry-aware) RMSD is wrong on any molecule with
/// permutation-equivalent atoms: e.g. a terminal `-CF3`'s three fluorines are
/// interchangeable, so a conformer pair that differs only by which specific F
/// atom sits in which position should score ~0, not a large fixed-index RMSD.
///
/// As in RDKit's default `symmetrizeConjugatedTerminalGroups` mode, singly
/// and doubly bonded terminal O/N pairs attached to the same center may
/// exchange even when their formal charges and bond orders differ. Only
/// single/double terminal bonds are relaxed; all other bonds retain their
/// original query constraints.
/// Returns NaN if either coordinate set has a different atom count from the molecule.
pub fn rmsd_symmetric(mol: &Molecule, coords_a: &Coords3D, coords_b: &Coords3D) -> f64 {
    let n = mol.atom_count();
    if coords_a.atom_count() != n || coords_b.atom_count() != n {
        return f64::NAN;
    }
    if n == 0 {
        return 0.0;
    }
    rmsd_with_mappings(coords_a, coords_b, &symmetry_mappings(mol), n)
}

fn symmetry_mappings(mol: &Molecule) -> Vec<Vec<AtomIdx>> {
    let n = mol.atom_count();
    let query = molecule_self_query(mol);
    let config = MatchConfig {
        uniquify: false,
        ..MatchConfig::ignoring_stereo()
    };
    let matches = find_matches_with_config(&query, mol, &config);
    debug_assert!(
        !matches.is_empty(),
        "a molecule must always self-match at least via the identity mapping"
    );

    matches
        .iter()
        .map(|m| (0..n).map(|qi| m[&qi]).collect())
        .collect()
}

/// Return all mappings only when the bounded search completed without truncation.
pub(crate) fn bounded_symmetry_mappings(
    mol: &Molecule,
    limit: usize,
    visits: u64,
) -> Result<Vec<Vec<AtomIdx>>, ()> {
    let query = molecule_self_query(mol);
    let config = MatchConfig {
        uniquify: false,
        max_matches: Some(limit.saturating_add(1)),
        max_visit_budget: Some(visits),
        ..MatchConfig::ignoring_stereo()
    };
    let rings = chematic_perception::find_sssr(mol);
    let (mappings, exhausted) =
        find_matches_with_rings_and_config_checked(&query, mol, &rings, &config);
    if exhausted || mappings.len() > limit {
        return Err(());
    }
    let n = mol.atom_count();
    Ok(mappings
        .iter()
        .map(|mapping| (0..n).map(|i| mapping[&i]).collect())
        .collect())
}

fn rmsd_with_mappings(
    coords_a: &Coords3D,
    coords_b: &Coords3D,
    mappings: &[Vec<AtomIdx>],
    n: usize,
) -> f64 {
    min_rmsd_over_mappings(coords_a, coords_b, mappings, n, f64::NEG_INFINITY)
}

/// [`rmsd_with_mappings`] that may stop at the first RMSD below `enough`: the
/// result is then below `enough` but not necessarily the minimum.
fn min_rmsd_over_mappings(
    coords_a: &Coords3D,
    coords_b: &Coords3D,
    mappings: &[Vec<AtomIdx>],
    n: usize,
    enough: f64,
) -> f64 {
    if n == 0 {
        return 0.0;
    }
    let reference = xyz(coords_a, n);
    let mobile = xyz(coords_b, n);
    // Reused for every mapping.
    let mut relabelled = vec![[0.0; 3]; n];
    let mut best = f64::MAX;
    for mapping in mappings {
        for (slot, target) in relabelled.iter_mut().zip(&mapping[..n]) {
            // `mapping` maps this molecule's own atom indices (as the query) onto
            // itself (as the target) under one automorphism; relabelling
            // `coords_b` by that map produces one automorphism-consistent
            // atom correspondence between `coords_a` and `coords_b`.
            *slot = mobile[target.0 as usize];
        }
        let rmsd = align_coords(&reference, &relabelled).rmsd;
        if rmsd < best {
            best = rmsd;
            if best < enough {
                break;
            }
        }
    }
    best
}

fn xyz(coords: &Coords3D, n: usize) -> Vec<[f64; 3]> {
    (0..n)
        .map(|i| {
            let point = coords.get(AtomIdx(i as u32));
            [point.x, point.y, point.z]
        })
        .collect()
}

/// Build a `QueryMolecule` that matches only `mol` itself: one query atom per
/// atom (atomic number + isotope + formal charge), one query bond per bond
/// (exact bond-order primitive where the order is unambiguous, `Any` for the
/// query/metadata bond kinds that carry no independent topological meaning
/// for automorphism purposes — `Zero`/`Dative`/`Query*`/`Up`/`Down` are all
/// mapped to `Any` since none of them changes which atoms are interchangeable).
pub(crate) fn molecule_self_query(mol: &Molecule) -> QueryMolecule {
    let (neutral_terminal, either_terminal_bond) = symmetrized_terminal_groups(mol);
    let mut q = QueryMolecule::new();
    for i in 0..mol.atom_count() {
        let atom = mol.atom(AtomIdx(i as u32));
        let by_element =
            AtomQuery::Primitive(AtomPrimitive::AtomicNum(atom.element.atomic_number()));
        let by_isotope = AtomQuery::Primitive(AtomPrimitive::Isotope(atom.isotope.unwrap_or(0)));
        let by_identity = AtomQuery::And(Box::new(by_element), Box::new(by_isotope));
        let query = if neutral_terminal[i] {
            by_identity
        } else {
            let by_charge = AtomQuery::Primitive(AtomPrimitive::Charge(atom.charge));
            AtomQuery::And(Box::new(by_identity), Box::new(by_charge))
        };
        q.add_atom(query);
    }
    for i in 0..mol.bond_count() {
        let bond = mol.bond(chematic_core::BondIdx(i as u32));
        let prim = match bond.order {
            BondOrder::Single => BondPrimitive::Single,
            BondOrder::Double => BondPrimitive::Double,
            BondOrder::Triple => BondPrimitive::Triple,
            BondOrder::Aromatic => BondPrimitive::Aromatic,
            _ => BondPrimitive::Any,
        };
        let query = if either_terminal_bond[i] {
            BondQuery::Or(
                Box::new(BondQuery::Primitive(BondPrimitive::Single)),
                Box::new(BondQuery::Primitive(BondPrimitive::Double)),
            )
        } else {
            BondQuery::Primitive(prim)
        };
        q.add_bond(bond.atom1.0 as usize, bond.atom2.0 as usize, query);
    }
    q
}

/// Match RDKit's terminal O/N pair preprocessing without mutating the input
/// molecule. A marked atom has its query charge ignored; a marked bond matches
/// either single or double. Both sides of each qualifying pair are marked.
fn symmetrized_terminal_groups(mol: &Molecule) -> (Vec<bool>, Vec<bool>) {
    let is_terminal = |atom: AtomIdx| {
        matches!(mol.atom(atom).element.atomic_number(), 7 | 8) && mol.degree(atom) == 1
    };
    let mut neutral = vec![false; mol.atom_count()];
    let mut either = vec![false; mol.bond_count()];
    for i in 0..mol.atom_count() {
        let x = AtomIdx(i as u32);
        if !is_terminal(x) {
            continue;
        }
        let Some((y, xb)) = mol.neighbors(x).next() else {
            continue;
        };
        let opposite = match mol.bond(xb).order {
            BondOrder::Single => BondOrder::Double,
            BondOrder::Double => BondOrder::Single,
            _ => continue,
        };
        if mol
            .neighbors(y)
            .any(|(z, zb)| z != x && is_terminal(z) && mol.bond(zb).order == opposite)
        {
            neutral[i] = true;
            either[xb.0 as usize] = true;
        }
    }
    (neutral, either)
}

// ---------------------------------------------------------------------------
// Kabsch RMSD helper
// ---------------------------------------------------------------------------

fn kabsch_rmsd(coords_a: &Coords3D, coords_b: &Coords3D, n: usize) -> f64 {
    if n == 0 {
        return 0.0;
    }
    align_coords(&xyz(coords_a, n), &xyz(coords_b, n)).rmsd
}

// ---------------------------------------------------------------------------
// Tests
// ---------------------------------------------------------------------------

#[cfg(test)]
#[path = "conformer_tests.rs"]
mod tests;
