//! Screened substructure search over a molecule collection, and
//! tautomer-insensitive molecule queries.
//!
//! [`SubstructLibrary`] mirrors RDKit's `rdSubstructLibrary.SubstructLibrary`
//! with a `PatternHolder`: every molecule's RDKit Pattern fingerprint
//! ([`chematic_fp::rdkit_pattern_fp`]) is kept beside it, and a molecule query
//! is matched only against molecules whose fingerprint contains every bit of
//! the query's. A substructure embedding maps each pattern embedding of the
//! query onto a distinct one of the target with the same elements and bond
//! types, so the screen only skips molecules that cannot match. SMARTS
//! queries are matched without the fingerprint screen (their pattern bits are
//! not defined), relying on the matcher's own element screen.
//!
//! [`TautomerQuery`] mirrors `rdTautomerQuery.TautomerQuery`: a target
//! matches when any tautomer of the query matches it with molecule-query
//! semantics. Tautomers come from chematic's native enumerator
//! ([`crate::enumerate_tautomers`]), which keeps the query's atom order, so
//! matches are reported in query-atom order; the tautomer set can differ from
//! RDKit's enumerator.

use chematic_core::{AtomIdx, BondOrder, Molecule};
use chematic_fp::BitVec2048;
use chematic_smarts::{MolMatchOptions, MolStereo, QueryMolecule};

use crate::substruct_edit::SubstructQuery;

fn contains_all(target: &BitVec2048, query: &BitVec2048) -> bool {
    target.intersection_popcount(query) == query.popcount()
}

/// A molecule collection with pattern-fingerprint screening.
#[derive(Clone, Default)]
pub struct SubstructLibrary {
    molecules: Vec<Molecule>,
    fingerprints: Vec<BitVec2048>,
}

impl SubstructLibrary {
    /// An empty library.
    pub fn new() -> Self {
        Self::default()
    }

    /// Add a molecule and return its index.
    pub fn add(&mut self, mol: Molecule) -> usize {
        self.fingerprints.push(chematic_fp::rdkit_pattern_fp(&mol));
        self.molecules.push(mol);
        self.molecules.len() - 1
    }

    /// Number of molecules.
    pub fn len(&self) -> usize {
        self.molecules.len()
    }

    /// Whether the library is empty.
    pub fn is_empty(&self) -> bool {
        self.molecules.is_empty()
    }

    /// Molecule `index`.
    pub fn molecule(&self, index: usize) -> Option<&Molecule> {
        self.molecules.get(index)
    }

    /// Indices of molecules that contain `query`, ascending, at most
    /// `max_results` of them (`None`: all).
    pub fn get_matches(&self, query: SubstructQuery<'_>, max_results: Option<usize>) -> Vec<usize> {
        self.get_matches_with_chirality(query, max_results, false)
    }

    /// [`Self::get_matches`] with RDKit's `useChirality` flag (see
    /// [`crate::substruct_edit::substruct_matches_mol_with_chirality`]). The
    /// fingerprint screen is unchanged: it ignores stereo.
    pub fn get_matches_with_chirality(
        &self,
        query: SubstructQuery<'_>,
        max_results: Option<usize>,
        use_chirality: bool,
    ) -> Vec<usize> {
        let limit = max_results.unwrap_or(usize::MAX);
        let mut out = Vec::new();
        if limit == 0 {
            return out;
        }
        match query {
            SubstructQuery::Molecule(q) => {
                let fp = chematic_fp::rdkit_pattern_fp(q);
                let compiled = chematic_smarts::rdkit_query_from_molecule(q);
                let options = MolMatchOptions {
                    uniquify: false,
                    max_matches: 1,
                };
                let query_stereo = use_chirality
                    .then(|| crate::substruct_edit::match_stereo(q))
                    .filter(|stereo| !stereo.is_empty());
                let matches = |mol: &Molecule| match &query_stereo {
                    None => {
                        chematic_smarts::substruct_matches_with_query(mol, q, &compiled, options)
                    }
                    Some(stereo) => chematic_smarts::substruct_matches_with_query_chiral_lazy(
                        mol,
                        &crate::substruct_edit::match_stereo,
                        q,
                        stereo,
                        &compiled,
                        options,
                    ),
                };
                for (i, mol) in self.molecules.iter().enumerate() {
                    if contains_all(&self.fingerprints[i], &fp) && !matches(mol).is_empty() {
                        out.push(i);
                        if out.len() >= limit {
                            break;
                        }
                    }
                }
            }
            SubstructQuery::Smarts(q) => {
                let config = chematic_smarts::MatchConfig {
                    max_matches: Some(1),
                    uniquify: false,
                    use_chirality,
                    ..chematic_smarts::MatchConfig::default()
                };
                for (i, mol) in self.molecules.iter().enumerate() {
                    if chematic_smarts::has_match_perceived(q, mol, &config) {
                        out.push(i);
                        if out.len() >= limit {
                            break;
                        }
                    }
                }
            }
        }
        out
    }

    /// Number of molecules that contain `query`.
    pub fn count_matches(&self, query: SubstructQuery<'_>) -> usize {
        self.get_matches(query, None).len()
    }

    /// Whether any molecule contains `query`.
    pub fn has_match(&self, query: SubstructQuery<'_>) -> bool {
        !self.get_matches(query, Some(1)).is_empty()
    }

    /// Molecules whose fingerprint passes the screen for molecule `query`
    /// (a superset of [`Self::get_matches`]; exposed for screening audits).
    pub fn screen(&self, query: &Molecule) -> Vec<usize> {
        let fp = chematic_fp::rdkit_pattern_fp(query);
        (0..self.len())
            .filter(|&i| contains_all(&self.fingerprints[i], &fp))
            .collect()
    }
}

impl FromIterator<Molecule> for SubstructLibrary {
    fn from_iter<I: IntoIterator<Item = Molecule>>(iter: I) -> Self {
        let mut lib = Self::new();
        for mol in iter {
            lib.add(mol);
        }
        lib
    }
}

/// A molecule query that matches any of its tautomers.
#[derive(Clone)]
pub struct TautomerQuery {
    tautomers: Vec<Molecule>,
    queries: Vec<QueryMolecule>,
    /// Stereo a chiral match compares: the query's RDKit-kept stereo minus
    /// atoms and bonds that change between tautomers.
    stereo: MolStereo,
}

/// RDKit's `TautomerQuery` template drops stereo on "modified" atoms (total
/// H count or formal charge differs in some tautomer) and bonds (bond order
/// differs), so `useChirality` only compares the stable part of the query.
fn tautomer_stable_stereo(query: &Molecule, tautomers: &[Molecule]) -> MolStereo {
    let mut stereo = crate::substruct_edit::rdkit_mol_stereo(query);
    for t in tautomers {
        if t.atom_count() != query.atom_count() || t.bond_count() != query.bond_count() {
            return MolStereo::default();
        }
        for (i, flag) in stereo.atoms.iter_mut().enumerate() {
            let idx = AtomIdx(i as u32);
            if chematic_core::implicit_hcount(query, idx) != chematic_core::implicit_hcount(t, idx)
                || query.atom(idx).charge != t.atom(idx).charge
            {
                *flag = false;
            }
        }
        for ((flag, (_, qb)), (_, tb)) in stereo.bonds.iter_mut().zip(query.bonds()).zip(t.bonds())
        {
            if (qb.atom1, qb.atom2) != (tb.atom1, tb.atom2) {
                return MolStereo::default();
            }
            if qb.order != tb.order {
                *flag = false;
            }
        }
    }
    stereo
}

impl TautomerQuery {
    /// Enumerate the tautomers of `query` (the input first).
    pub fn new(query: &Molecule) -> Self {
        let mut tautomers: Vec<Molecule> = crate::enumerate_tautomers(query)
            .into_iter()
            .filter(|t| t.atom_count() == query.atom_count())
            .collect();
        // RDKit enumerates from the Kekulé form, where an aromatic amidine
        // (`Nc1ncccn1`) also reaches its imino tautomer (`N=c1nccc[nH]1`);
        // the aromatic rule set misses those. Add the Kekulé tautomers,
        // re-aromatized; the aromatic run keeps the vinylogous lactam
        // shifts the Kekulé run does not reach.
        if query.bonds().any(|(_, b)| b.order == BondOrder::Aromatic) {
            let mut kekule = query.clone();
            if chematic_perception::kekulize_inplace(&mut kekule).is_ok() {
                tautomers.extend(
                    crate::enumerate_tautomers(&kekule)
                        .into_iter()
                        .skip(1)
                        .filter(|t| t.atom_count() == query.atom_count())
                        .map(|t| {
                            chematic_perception::apply_aromaticity_ex(
                                &t,
                                chematic_perception::AromaticityAlgorithm::RdkitLike,
                            )
                        }),
                );
            }
        }
        if tautomers.is_empty() {
            tautomers.push(query.clone());
        }
        // Keep one tautomer per constitution: a relabelled copy of an earlier
        // one (e.g. the two P-OH/P=O placements of a phosphinic acid) adds no
        // matches, but under `useChirality` it would let the enantiomer match.
        let mut constitutions = rustc_hash::FxHashSet::default();
        tautomers.retain(|t| {
            constitutions.insert(chematic_smiles::canonical_smiles(
                &crate::standardize::remove_stereo(t),
            ))
        });
        let queries = tautomers
            .iter()
            .map(chematic_smarts::rdkit_query_from_molecule)
            .collect();
        let stereo = tautomer_stable_stereo(query, &tautomers);
        Self {
            tautomers,
            queries,
            stereo,
        }
    }

    /// The query tautomers, in enumeration order.
    pub fn tautomers(&self) -> &[Molecule] {
        &self.tautomers
    }

    /// Unique matches (by atom set) of any tautomer, in query-atom order.
    pub fn substruct_matches(&self, target: &Molecule, max_matches: usize) -> Vec<Vec<usize>> {
        self.substruct_matches_with_chirality(target, max_matches, false)
    }

    /// [`Self::substruct_matches`] with RDKit's `useChirality`: tetrahedral
    /// and E/Z stereo of query atoms and bonds that are the same in every
    /// tautomer must agree with the target
    /// ([`crate::substruct_edit::substruct_matches_mol_with_chirality`]);
    /// stereo on tautomerically labile atoms and bonds is ignored, as in
    /// RDKit's template query.
    pub fn substruct_matches_with_chirality(
        &self,
        target: &Molecule,
        max_matches: usize,
        use_chirality: bool,
    ) -> Vec<Vec<usize>> {
        let chiral = use_chirality && !self.stereo.is_empty();
        let target_stereo = chiral.then(|| crate::substruct_edit::match_stereo(target));
        let mut out: Vec<Vec<usize>> = Vec::new();
        let mut seen = rustc_hash::FxHashSet::<Vec<usize>>::default();
        for (mol, query) in self.tautomers.iter().zip(&self.queries) {
            if out.len() >= max_matches {
                break;
            }
            let options = MolMatchOptions {
                uniquify: true,
                max_matches: max_matches - out.len(),
            };
            let found = match &target_stereo {
                Some(t_stereo) => chematic_smarts::substruct_matches_with_query_chiral(
                    target,
                    t_stereo,
                    mol,
                    &self.stereo,
                    query,
                    options,
                ),
                None => chematic_smarts::substruct_matches_with_query(target, mol, query, options),
            };
            for m in found {
                let mut key = m.clone();
                key.sort_unstable();
                if seen.insert(key) {
                    out.push(m);
                }
            }
        }
        out.truncate(max_matches);
        out
    }

    /// Whether any tautomer of the query occurs in `target`.
    pub fn is_substruct_of(&self, target: &Molecule) -> bool {
        !self.substruct_matches(target, 1).is_empty()
    }

    /// [`Self::is_substruct_of`] with RDKit's `useChirality`.
    pub fn is_substruct_of_with_chirality(&self, target: &Molecule, use_chirality: bool) -> bool {
        !self
            .substruct_matches_with_chirality(target, 1, use_chirality)
            .is_empty()
    }
}

#[cfg(test)]
#[path = "substruct_library_tests.rs"]
mod tests;
