//! Concrete molecules used as substructure queries.
//!
//! RDKit's `mol.GetSubstructMatches(query_mol)` with a query built by
//! `MolFromSmiles` compares atoms and bonds with `Atom::Match` and
//! `Bond::Match` rather than SMARTS semantics:
//!
//! - atomic numbers must be equal; a dummy atom (`*`) matches only dummies;
//! - a nonzero query formal charge must equal the target's, while a neutral
//!   query atom matches any charge;
//! - a nonzero query isotope must equal the target's (dummies ignore isotopes);
//! - hydrogen counts and atom-map numbers are ignored;
//! - bond types must be equal after both molecules are sanitized, so an
//!   aromatic query bond matches only an aromatic target bond.
//!
//! Matching the query's SMILES as SMARTS reproduces none of these exactly
//! (`C` would refuse aromatic carbon, an unspecified SMARTS bond matches single
//! *or* aromatic, and the returned indices follow the SMILES writer's atom
//! order). [`rdkit_query_from_molecule`] instead builds the [`QueryMolecule`]
//! directly, one query atom per molecule atom in index order, so every match
//! is reported in query-atom order. The query's own aromaticity is perceived
//! first, as RDKit sanitizes a SMILES query.
//!
//! - a query atom with radical electrons requires the same radical count
//!   (an isolated `[N+](=O)[O-]` query carries a radical on N, so it does
//!   not match a nitro group, exactly as in RDKit).
//!
//! Chirality (`useChirality=True`) is compared by the `*_chiral` entry
//! points ([`substruct_matches_mol_chiral`]), after a complete embedding, as
//! RDKit's `MolMatchFinalCheckFunctor` does:
//!
//! - a query atom with a counted tetrahedral tag and at least three bonded
//!   neighbours requires a counted tetrahedral tag on its target atom with
//!   the same handedness relative to the mapped neighbours (a target ligand
//!   the query does not map, such as a heavy atom where the query has H,
//!   takes the query's unmapped position);
//! - a query double bond with a counted E/Z declaration requires a counted
//!   declaration on the target bond with the same relative sides of the
//!   mapped reference substituents.
//!
//! Which declarations count is the caller's choice ([`MolStereo`]):
//! [`MolStereo::declared`] counts every stored one, while `chematic-chem`
//! builds the set RDKit keeps after `MolFromSmiles` stereo perception.
//! Unspecified query stereo matches any target.

use chematic_core::ez_markers::{EzFact, read_ez_facts};
use chematic_core::{AtomIdx, BondOrder, Molecule, STEREO_H_SENTINEL};

use crate::hybridization::rdkit_radical_electrons;

use crate::match_vf2::MatchConfig;
use crate::match_vf2::for_each_embedding_until;
use crate::perceived::with_perceived_target;
use crate::query::{AtomPrimitive, AtomQuery, BondPrimitive, BondQuery, QueryMolecule};

/// Build an RDKit-style molecule query: query atom `i` is molecule atom `i`.
pub fn rdkit_query_from_molecule(mol: &Molecule) -> QueryMolecule {
    with_perceived_target(mol, build_query)
}

/// Reuse the immutable query graph across searches with the same molecule.
pub fn rdkit_query_from_molecule_shared(mol: &Molecule) -> std::sync::Arc<QueryMolecule> {
    mol.derived(chematic_core::DerivedSlot::RdkitMoleculeQuery, || {
        rdkit_query_from_molecule(mol)
    })
}

fn and(a: AtomQuery, b: AtomPrimitive) -> AtomQuery {
    AtomQuery::And(Box::new(a), Box::new(AtomQuery::Primitive(b)))
}

fn build_query(mol: &Molecule) -> QueryMolecule {
    let mut query = QueryMolecule::new();
    for (_, atom) in mol.atoms() {
        let mut q = if atom.wildcard {
            AtomQuery::Primitive(AtomPrimitive::Wildcard)
        } else {
            AtomQuery::Primitive(AtomPrimitive::AtomicNum(atom.element.atomic_number()))
        };
        if atom.charge != 0 {
            q = and(q, AtomPrimitive::Charge(atom.charge));
        }
        if !atom.wildcard
            && let Some(iso) = atom.isotope.filter(|&i| i != 0)
        {
            q = and(q, AtomPrimitive::Isotope(iso));
        }
        query.add_atom(q);
    }
    for (_, bond) in mol.bonds() {
        query.add_bond(
            bond.atom1.0 as usize,
            bond.atom2.0 as usize,
            BondQuery::Primitive(bond_primitive(bond.order)),
        );
    }
    query
}

fn bond_primitive(order: BondOrder) -> BondPrimitive {
    match order {
        BondOrder::Single | BondOrder::Up | BondOrder::Down => BondPrimitive::Single,
        BondOrder::Double => BondPrimitive::Double,
        BondOrder::Triple => BondPrimitive::Triple,
        BondOrder::Quadruple => BondPrimitive::Quadruple,
        BondOrder::Aromatic => BondPrimitive::Aromatic,
        BondOrder::Dative => BondPrimitive::DativeForward,
        _ => BondPrimitive::Any,
    }
}

/// Per-atom checks the query graph cannot express: a dummy query atom
/// matches only a dummy target atom, and query radicals must be equal.
fn atoms_agree(query: &Molecule, radicals: &[i32], target: &Molecule, embedding: &[u32]) -> bool {
    query
        .atoms()
        .zip(embedding)
        .zip(radicals)
        .all(|(((_, q), &t), &r)| {
            let t = AtomIdx(t);
            q.wildcard == target.atom(t).wildcard
                && (r == 0 || rdkit_radical_electrons(target, t) == r)
        })
}

fn query_radicals(query: &Molecule) -> Vec<i32> {
    with_perceived_target(query, |view| {
        (0..view.atom_count())
            .map(|i| rdkit_radical_electrons(view, AtomIdx(i as u32)))
            .collect()
    })
}

/// Which stereo declarations of a molecule a chiral match compares.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct MolStereo {
    /// Per atom: its tetrahedral tag counts.
    pub atoms: Vec<bool>,
    /// Per bond: its E/Z declaration (as a double bond) counts.
    pub bonds: Vec<bool>,
}

impl MolStereo {
    /// Every stored tetrahedral tag (allene axes excluded) and E/Z declaration.
    pub fn declared(mol: &Molecule) -> Self {
        Self {
            atoms: mol
                .atoms()
                .map(|(i, a)| a.chirality.is_tetrahedral() && !mol.is_allene_stereo(i))
                .collect(),
            bonds: vec![true; mol.bond_count()],
        }
    }

    /// Whether any declaration counts.
    pub fn is_empty(&self) -> bool {
        !self.atoms.iter().any(|&a| a) && !self.bonds.iter().any(|&b| b)
    }

    fn atom(&self, i: usize) -> bool {
        self.atoms.get(i).copied().unwrap_or(false)
    }

    fn bond(&self, i: usize) -> bool {
        self.bonds.get(i).copied().unwrap_or(false)
    }
}

/// Placeholder for an implicit fourth ligand (lone pair) of a 3-entry frame.
const IMPLICIT_LIGAND: u32 = u32::MAX - 2;

/// Tetrahedral reference frame of `atom`: its stored SMILES neighbour order,
/// else its bonded neighbours; a 3-entry frame gets an implicit last ligand.
fn frame(mol: &Molecule, atom: AtomIdx) -> Vec<u32> {
    let mut out: Vec<u32> = match mol.stereo_neighbor_order(atom) {
        Some(order) => order.to_vec(),
        None => mol.neighbors(atom).map(|(n, _)| n.0).collect(),
    };
    if out.len() == 3 {
        out.push(IMPLICIT_LIGAND);
    }
    out
}

/// The query-side and target-side checks of one tetrahedral centre.
fn tetrahedral_agrees(
    query: &Molecule,
    q: AtomIdx,
    target: &Molecule,
    t: AtomIdx,
    embedding: &[u32],
) -> bool {
    let target_frame = frame(target, t);
    let mut mapped: Vec<u32> = frame(query, q)
        .into_iter()
        .map(|n| {
            if n == STEREO_H_SENTINEL || n == IMPLICIT_LIGAND {
                IMPLICIT_LIGAND
            } else {
                embedding
                    .get(n as usize)
                    .copied()
                    .unwrap_or(IMPLICIT_LIGAND)
            }
        })
        .collect();
    if mapped.len() != 4 || target_frame.len() != 4 {
        return query.atom(q).chirality == target.atom(t).chirality;
    }
    // The query's unmapped ligand (H or lone pair) stands for the target
    // ligand no mapped neighbour reaches.
    let unmatched: Vec<usize> = (0..4)
        .filter(|&k| !target_frame.contains(&mapped[k]))
        .collect();
    let spare: Vec<u32> = target_frame
        .iter()
        .copied()
        .filter(|x| !mapped.contains(x))
        .collect();
    if let ([k], [x]) = (unmatched.as_slice(), spare.as_slice()) {
        mapped[*k] = *x;
    }
    match crate::match_chirality::permutation_parity(&mapped, &target_frame) {
        Some(even) => (query.atom(q).chirality == target.atom(t).chirality) == even,
        None => false,
    }
}

/// Side (`up`) of the substituent `reference_atom` at `end` of `fact`.
fn fact_side(mol: &Molecule, fact: &EzFact, end: AtomIdx, reference_atom: AtomIdx) -> Option<bool> {
    let (bond, _) = mol.bond_between(end, reference_atom)?;
    let part = fact.ends.iter().find(|part| part.atom == end)?;
    Some(if part.reference == bond {
        part.up
    } else {
        !part.up
    })
}

/// Stereo checks of a complete embedding (`useChirality=True`).
struct ChiralCheck<'a> {
    query: &'a Molecule,
    query_stereo: &'a MolStereo,
    query_facts: Vec<EzFact>,
    target: &'a Molecule,
    target_stereo: TargetStereo<'a>,
    target_facts: std::cell::OnceCell<Vec<EzFact>>,
}

/// The target's counted stereo: given, or computed on the first complete
/// embedding (most targets of a search have none, and the computation can
/// cost far more than the match).
enum TargetStereo<'a> {
    Given(&'a MolStereo),
    Lazy(
        std::cell::OnceCell<MolStereo>,
        &'a dyn Fn(&Molecule) -> MolStereo,
    ),
}

impl<'a> ChiralCheck<'a> {
    fn new(
        query: &'a Molecule,
        query_stereo: &'a MolStereo,
        target: &'a Molecule,
        target_stereo: TargetStereo<'a>,
    ) -> Self {
        let query_facts = read_ez_facts(query)
            .map(|(facts, _)| facts)
            .unwrap_or_default()
            .into_iter()
            .filter(|fact| query_stereo.bond(fact.double.0 as usize))
            .collect();
        Self {
            query,
            query_stereo,
            query_facts,
            target,
            target_stereo,
            target_facts: std::cell::OnceCell::new(),
        }
    }

    fn target_stereo(&self) -> &MolStereo {
        match &self.target_stereo {
            TargetStereo::Given(stereo) => stereo,
            TargetStereo::Lazy(cell, compute) => cell.get_or_init(|| compute(self.target)),
        }
    }

    fn agrees(&self, embedding: &[u32]) -> bool {
        if self.query_facts.is_empty()
            && !self
                .query
                .atoms()
                .any(|(q, _)| self.query_stereo.atom(q.0 as usize) && self.query.degree(q) >= 3)
        {
            return true;
        }
        // Every condition below must hold, so the checks that need only the
        // two molecules run first, and the target's counted stereo (which
        // can cost far more than the match) is computed only for an
        // embedding that passes all of them.
        let lazy = matches!(self.target_stereo, TargetStereo::Lazy(..));
        let mapped = |a: AtomIdx| AtomIdx(embedding[a.0 as usize]);
        for (q, _) in self.query.atoms() {
            if !self.query_stereo.atom(q.0 as usize) || self.query.degree(q) < 3 {
                continue;
            }
            let t = mapped(q);
            // A lazily computed target stereo counts only declared
            // tetrahedral centres (see `substruct_matches_with_query_chiral_lazy`).
            if lazy && !declared_tetrahedral(self.target, t) {
                return false;
            }
            if !tetrahedral_agrees(self.query, q, self.target, t, embedding) {
                return false;
            }
        }
        let mut target_bonds: Vec<usize> = Vec::new();
        for fact in &self.query_facts {
            let [a, b] = fact.ends;
            let other = |end: &chematic_core::ez_markers::EzFactEnd| {
                let bond = self.query.bond(end.reference);
                if bond.atom1 == end.atom {
                    bond.atom2
                } else {
                    bond.atom1
                }
            };
            let (ra, rb) = (other(&a), other(&b));
            let (ta, tb) = (mapped(a.atom), mapped(b.atom));
            let Some((target_bond, _)) = self.target.bond_between(ta, tb) else {
                return false;
            };
            let facts = self.target_facts.get_or_init(|| {
                read_ez_facts(self.target)
                    .map(|(facts, _)| facts)
                    .unwrap_or_default()
            });
            let Some(target_fact) = facts.iter().find(|f| f.double == target_bond) else {
                return false;
            };
            let sides = fact_side(self.target, target_fact, ta, mapped(ra)).zip(fact_side(
                self.target,
                target_fact,
                tb,
                mapped(rb),
            ));
            match sides {
                Some((sa, sb)) if (sa == sb) == (a.up == b.up) => {}
                _ => return false,
            }
            target_bonds.push(target_bond.0 as usize);
        }
        let target_stereo = self.target_stereo();
        for (q, _) in self.query.atoms() {
            if self.query_stereo.atom(q.0 as usize)
                && self.query.degree(q) >= 3
                && !target_stereo.atom(mapped(q).0 as usize)
            {
                return false;
            }
        }
        target_bonds.iter().all(|&b| target_stereo.bond(b))
    }
}

/// Whether `atom` carries a tetrahedral declaration that
/// [`MolStereo::declared`] counts.
fn declared_tetrahedral(mol: &Molecule, atom: AtomIdx) -> bool {
    mol.atom(atom).chirality.is_tetrahedral() && !mol.is_allene_stereo(atom)
}

/// Options for [`substruct_matches_mol`].
#[derive(Clone, Copy, Debug)]
pub struct MolMatchOptions {
    /// Return one match per distinct set of target atoms (RDKit default).
    pub uniquify: bool,
    /// Stop after this many matches (RDKit default 1000).
    pub max_matches: usize,
}

impl Default for MolMatchOptions {
    fn default() -> Self {
        Self {
            uniquify: true,
            max_matches: 1000,
        }
    }
}

/// Matches of `query` (a concrete molecule) in `target`, in query-atom order.
///
/// Each match `m` maps query atom `i` to target atom `m[i]`. The target's
/// aromaticity is perceived as for SMARTS matching. An empty query has no
/// matches, as in RDKit.
pub fn substruct_matches_mol(
    target: &Molecule,
    query: &Molecule,
    options: MolMatchOptions,
) -> Vec<Vec<usize>> {
    substruct_matches_with_query(
        target,
        query,
        &rdkit_query_from_molecule_shared(query),
        options,
    )
}

/// [`substruct_matches_mol`] with a query already built by [`rdkit_query_from_molecule`].
pub fn substruct_matches_with_query(
    target: &Molecule,
    query_mol: &Molecule,
    query: &QueryMolecule,
    options: MolMatchOptions,
) -> Vec<Vec<usize>> {
    matches_impl(target, query_mol, query, options, None)
}

/// [`substruct_matches_mol`] with `useChirality=True`: embeddings must also
/// agree on the counted stereo declarations (see the module docs).
pub fn substruct_matches_mol_chiral(
    target: &Molecule,
    target_stereo: &MolStereo,
    query: &Molecule,
    query_stereo: &MolStereo,
    options: MolMatchOptions,
) -> Vec<Vec<usize>> {
    substruct_matches_with_query_chiral(
        target,
        target_stereo,
        query,
        query_stereo,
        &rdkit_query_from_molecule_shared(query),
        options,
    )
}

/// [`substruct_matches_mol_chiral`] with a query already built by
/// [`rdkit_query_from_molecule`].
pub fn substruct_matches_with_query_chiral(
    target: &Molecule,
    target_stereo: &MolStereo,
    query_mol: &Molecule,
    query_stereo: &MolStereo,
    query: &QueryMolecule,
    options: MolMatchOptions,
) -> Vec<Vec<usize>> {
    let check = ChiralCheck::new(
        query_mol,
        query_stereo,
        target,
        TargetStereo::Given(target_stereo),
    );
    matches_impl(target, query_mol, query, options, Some(&check))
}

/// [`substruct_matches_with_query_chiral`] with the target's stereo
/// computed by `target_stereo`, called at most once and only when a complete
/// embedding passes every check that does not need it.
///
/// The atoms `target_stereo` counts must be a subset of the atoms
/// [`MolStereo::declared`] counts (as for RDKit's perception, which only
/// clears declarations); an embedding that maps a stereo query atom onto an
/// undeclared target atom is rejected without computing it.
pub fn substruct_matches_with_query_chiral_lazy(
    target: &Molecule,
    target_stereo: &dyn Fn(&Molecule) -> MolStereo,
    query_mol: &Molecule,
    query_stereo: &MolStereo,
    query: &QueryMolecule,
    options: MolMatchOptions,
) -> Vec<Vec<usize>> {
    let check = ChiralCheck::new(
        query_mol,
        query_stereo,
        target,
        TargetStereo::Lazy(std::cell::OnceCell::new(), target_stereo),
    );
    matches_impl(target, query_mol, query, options, Some(&check))
}

fn matches_impl(
    target: &Molecule,
    query_mol: &Molecule,
    query: &QueryMolecule,
    options: MolMatchOptions,
    chiral: Option<&ChiralCheck<'_>>,
) -> Vec<Vec<usize>> {
    let mut out: Vec<Vec<usize>> = Vec::new();
    if query.atoms.is_empty() || options.max_matches == 0 {
        return out;
    }
    let config = MatchConfig {
        uniquify: false,
        ..MatchConfig::ignoring_stereo()
    };
    let mut seen = rustc_hash::FxHashSet::<Vec<usize>>::default();
    let radicals = query_radicals(query_mol);
    with_perceived_target(target, |view| {
        let _ = for_each_embedding_until(query, view, &config, |m| {
            if !atoms_agree(query_mol, &radicals, view, m)
                || chiral.is_some_and(|check| !check.agrees(m))
            {
                return true;
            }
            let mapped: Vec<usize> = m.iter().map(|&t| t as usize).collect();
            if options.uniquify {
                let mut key = mapped.clone();
                key.sort_unstable();
                if !seen.insert(key) {
                    return true;
                }
            }
            out.push(mapped);
            out.len() < options.max_matches
        });
    });
    out
}

/// Whether `query` (a concrete molecule) occurs in `target`.
pub fn has_substruct_mol(target: &Molecule, query: &Molecule) -> bool {
    !substruct_matches_mol(
        target,
        query,
        MolMatchOptions {
            uniquify: false,
            max_matches: 1,
        },
    )
    .is_empty()
}

#[cfg(test)]
mod tests {
    use super::*;
    use chematic_smiles::parse as parse_smiles;

    fn m(s: &str) -> Molecule {
        parse_smiles(s).unwrap()
    }

    #[test]
    fn cached_molecule_query_is_reused_and_invalidated_by_edit() {
        let mut query = m("CO");
        let target = m("CCO");
        let first = rdkit_query_from_molecule_shared(&query);
        let again = rdkit_query_from_molecule_shared(&query);
        assert!(std::sync::Arc::ptr_eq(&first, &again));
        assert_eq!(
            substruct_matches_mol(&target, &query, MolMatchOptions::default()),
            vec![vec![1, 2]]
        );
        query.remove_atom(AtomIdx(1));
        let edited = rdkit_query_from_molecule_shared(&query);
        assert!(!std::sync::Arc::ptr_eq(&first, &edited));
        assert_eq!(edited.atoms.len(), 1);
        assert_eq!(
            substruct_matches_mol(&target, &query, MolMatchOptions::default()),
            vec![vec![0], vec![1]]
        );
    }

    fn matches(query: &str, target: &str) -> Vec<Vec<usize>> {
        substruct_matches_mol(&m(target), &m(query), MolMatchOptions::default())
    }

    // Expected values below are RDKit 2026.09.2
    // `MolFromSmiles(target).GetSubstructMatches(MolFromSmiles(query))`.
    #[test]
    fn atom_semantics_follow_rdkit_atom_match() {
        assert_eq!(matches("C", "c1ccccc1").len(), 6);
        assert!(matches("*C", "CCO").is_empty());
        assert_eq!(matches("*C", "[1*]CC"), vec![vec![0, 1]]);
        assert_eq!(matches("[1*]C", "*CC"), vec![vec![0, 1]]);
        assert!(matches("[13CH3]C", "CC").is_empty());
        assert_eq!(matches("[13CH3]C", "C[13CH3]"), vec![vec![1, 0]]);
        assert_eq!(matches("C", "[13CH4]"), vec![vec![0]]);
        assert_eq!(matches("N", "C[NH3+]"), vec![vec![1]]);
        assert_eq!(matches("CO", "C[O-]"), vec![vec![0, 1]]);
        assert!(matches("C[O-]", "CO").is_empty());
        assert_eq!(matches("C[O-]", "CC(=O)[O-]"), vec![vec![1, 3]]);
        assert_eq!(matches("Cl", "[Na+].[Cl-]"), vec![vec![1]]);
        assert!(matches("[N+](=O)[O-]", "C[N+](=O)[O-]").is_empty());
        assert!(matches("[CH2]C", "CC").is_empty());
        assert!(matches("[CH2]C", "C[CH2]C").is_empty());
        assert_eq!(matches("[CH2]C", "[CH2]CC"), vec![vec![0, 1]]);
        assert_eq!(
            matches("C[N+](=O)[O-]", "CC[N+](=O)[O-]"),
            vec![vec![1, 2, 3, 4]]
        );
    }

    #[test]
    fn bond_semantics_follow_rdkit_bond_match() {
        assert!(matches("C=C", "c1ccccc1").is_empty());
        assert!(matches("CC", "c1ccccc1").is_empty());
        assert_eq!(matches("C=O", "OC=O"), vec![vec![1, 2]]);
        assert_eq!(
            matches("C1=CC=CC=C1", "c1ccccc1O"),
            vec![vec![0, 1, 2, 3, 4, 5]]
        );
        assert_eq!(matches("C/C=C/C", "C/C=C\\C"), vec![vec![0, 1, 2, 3]]);
        assert_eq!(
            matches("O=C1C=CC(=O)C=C1", "O=C1C=CC(=O)C=C1C"),
            vec![vec![0, 1, 2, 3, 4, 5, 6, 7]]
        );
    }

    #[test]
    fn matches_are_in_query_atom_order_and_uniquified() {
        assert_eq!(matches("OC", "CCO"), vec![vec![2, 1]]);
        let all = substruct_matches_mol(
            &m("c1ccccc1"),
            &m("c1ccccc1"),
            MolMatchOptions {
                uniquify: false,
                max_matches: 1000,
            },
        );
        assert_eq!(all.len(), 12);
        assert_eq!(matches("c1ccccc1", "c1ccccc1").len(), 1);
        assert!(has_substruct_mol(&m("CCO"), &m("CO")));
        assert!(!has_substruct_mol(&m("CCO"), &m("C=O")));
        let empty = chematic_core::MoleculeBuilder::new().build();
        assert!(substruct_matches_mol(&m("CCO"), &empty, MolMatchOptions::default()).is_empty());
    }

    fn chiral(query: &str, target: &str) -> Vec<Vec<usize>> {
        let (q, t) = (m(query), m(target));
        substruct_matches_mol_chiral(
            &t,
            &MolStereo::declared(&t),
            &q,
            &MolStereo::declared(&q),
            MolMatchOptions::default(),
        )
    }

    // Expected values: RDKit 2026.09.2 `GetSubstructMatches(q, useChirality=True)`.
    #[test]
    fn chirality_follows_rdkit_use_chirality() {
        let none: Vec<Vec<usize>> = Vec::new();
        assert_eq!(chiral("C[C@H](O)N", "C[C@H](O)N"), vec![vec![0, 1, 2, 3]]);
        assert_eq!(chiral("C[C@H](O)N", "C[C@@H](O)N"), none);
        assert_eq!(chiral("C[C@H](O)N", "CC(O)N"), none);
        assert_eq!(chiral("CC(O)N", "C[C@@H](O)N"), vec![vec![0, 1, 2, 3]]);
        assert_eq!(chiral("N[C@@H](O)C", "C[C@H](O)N"), vec![vec![3, 1, 2, 0]]);
        assert_eq!(chiral("C[C@H](O)N", "CC[C@H](O)N"), vec![vec![1, 2, 3, 4]]);
        assert_eq!(
            chiral("C[C@H](O)N", "C[C@](O)(N)Cl"),
            vec![vec![0, 1, 2, 3]]
        );
        assert_eq!(chiral("C[C@H](O)N", "C[C@@](O)(N)Cl"), none);
        assert_eq!(
            chiral("[C@H](O)(N)Cl", "C[C@](O)(N)Cl"),
            vec![vec![1, 2, 3, 4]]
        );
        assert_eq!(chiral("F/C=C/F", "F/C=C/F"), vec![vec![0, 1, 2, 3]]);
        assert_eq!(chiral("F/C=C/F", "F/C=C\\F"), none);
        assert_eq!(chiral("F/C=C/F", "FC=CF"), none);
        assert_eq!(chiral("FC=CF", "F/C=C\\F"), vec![vec![0, 1, 2, 3]]);
        assert_eq!(chiral("C/C=C/C", "C/C=C(/C)Cl"), vec![vec![0, 1, 2, 3]]);
        assert_eq!(chiral("C/C=C/C", "C/C=C(\\C)Cl"), none);
        assert_eq!(chiral("C[S@](=O)CC", "C[S@@](=O)CC"), none);
        assert_eq!(
            chiral("C[S@](=O)CC", "C[S@](=O)CC"),
            vec![vec![0, 1, 2, 3, 4]]
        );
        assert_eq!(chiral("O[C@H](F)Cl", "O[C@@H](F)Cl"), none);
        assert_eq!(chiral("C[C@@H]1CCCC[C@H]1C", "C[C@@H]1CCCC[C@@H]1C"), none);
        assert_eq!(
            chiral("C[C@@H]1CCCC[C@H]1C", "C[C@@H]1CCCC[C@H]1C"),
            vec![vec![0, 1, 2, 3, 4, 5, 6, 7]]
        );
        // Without counted declarations the chiral match is the plain one.
        let (q, t) = (m("C[C@H](O)N"), m("C[C@@H](O)N"));
        assert_eq!(
            substruct_matches_mol_chiral(
                &t,
                &MolStereo::default(),
                &q,
                &MolStereo::default(),
                MolMatchOptions::default()
            ),
            matches("C[C@H](O)N", "C[C@@H](O)N")
        );
        assert!(MolStereo::default().is_empty());
        assert!(!MolStereo::declared(&q).is_empty());
    }

    fn lazy_chiral(query: &str, target: &str) -> (Vec<Vec<usize>>, usize) {
        let (q, t) = (m(query), m(target));
        let calls = std::cell::Cell::new(0usize);
        let stereo = |mol: &Molecule| {
            calls.set(calls.get() + 1);
            MolStereo::declared(mol)
        };
        let out = substruct_matches_with_query_chiral_lazy(
            &t,
            &stereo,
            &q,
            &MolStereo::declared(&q),
            &rdkit_query_from_molecule(&q),
            MolMatchOptions::default(),
        );
        (out, calls.get())
    }

    // The target's stereo is computed only for an embedding that passes
    // every other check; the matches are those of the eager entry point.
    #[test]
    fn lazy_target_stereo_runs_only_when_needed() {
        let none: Vec<Vec<usize>> = Vec::new();
        // Undeclared target centre or the opposite configuration: rejected
        // without the target's stereo.
        assert_eq!(lazy_chiral("C[C@H](O)N", "CC(O)N"), (none.clone(), 0));
        assert_eq!(lazy_chiral("C[C@H](O)N", "C[C@@H](O)N"), (none.clone(), 0));
        assert_eq!(lazy_chiral("F/C=C/F", "F/C=C\\F"), (none.clone(), 0));
        assert_eq!(lazy_chiral("F/C=C/F", "FC=CF"), (none.clone(), 0));
        // A matching configuration computes it once.
        assert_eq!(
            lazy_chiral("C[C@H](O)N", "C[C@H](O)N"),
            (vec![vec![0, 1, 2, 3]], 1)
        );
        assert_eq!(
            lazy_chiral("F/C=C/F", "F/C=C/F"),
            (vec![vec![0, 1, 2, 3]], 1)
        );
        for (query, target) in [
            ("C[C@H](O)N", "C[C@H](O)N"),
            ("C[C@H](O)N", "C[C@@H](O)N"),
            ("C[C@H](O)N", "CC(O)N"),
            ("N[C@@H](O)C", "C[C@H](O)N"),
            ("C[C@@H]1CCCC[C@H]1C", "C[C@@H]1CCCC[C@@H]1C"),
            ("C[C@@H]1CCCC[C@H]1C", "C[C@@H]1CCCC[C@H]1C"),
            ("C/C=C/C", "C/C=C(/C)Cl"),
            ("C/C=C/C", "C/C=C(\\C)Cl"),
        ] {
            assert_eq!(
                lazy_chiral(query, target).0,
                chiral(query, target),
                "{query} {target}"
            );
        }
    }

    #[test]
    fn quadruple_bonds_match_like_rdkit() {
        // RDKit 2026.09.2 HasSubstructMatch on C[Mo]$[Mo]C.
        let target = chematic_smiles::parse("C[Mo]$[Mo]C").unwrap();
        let mol = |s: &str| chematic_smiles::parse(s).unwrap();
        assert!(has_substruct_mol(&target, &mol("[Mo]$[Mo]")));
        assert!(!has_substruct_mol(&target, &mol("[Mo][Mo]")));
        for (smarts, want) in [
            ("[Mo;v5]", true),
            ("[Mo;v4]", false),
            ("[Mo]$[Mo]", true),
            ("[Mo]-[Mo]", false),
            ("[Mo]~[Mo]", true),
        ] {
            let q = crate::parse_smarts(smarts).unwrap();
            assert_eq!(
                crate::has_match_with_config(&q, &target, &crate::MatchConfig::ignoring_stereo()),
                want,
                "{smarts}"
            );
        }
    }
}
