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
//! Not modelled: chirality (`useChirality`).

use chematic_core::{AtomIdx, BondOrder, Molecule};

use crate::hybridization::rdkit_radical_electrons;

use crate::match_vf2::MatchConfig;
use crate::match_vf2::for_each_embedding_until;
use crate::perceived::with_perceived_target;
use crate::query::{AtomPrimitive, AtomQuery, BondPrimitive, BondQuery, QueryMolecule};

/// Build an RDKit-style molecule query: query atom `i` is molecule atom `i`.
pub fn rdkit_query_from_molecule(mol: &Molecule) -> QueryMolecule {
    with_perceived_target(mol, build_query)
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
    substruct_matches_with_query(target, query, &rdkit_query_from_molecule(query), options)
}

/// [`substruct_matches_mol`] with a query already built by [`rdkit_query_from_molecule`].
pub fn substruct_matches_with_query(
    target: &Molecule,
    query_mol: &Molecule,
    query: &QueryMolecule,
    options: MolMatchOptions,
) -> Vec<Vec<usize>> {
    let mut out: Vec<Vec<usize>> = Vec::new();
    if query.atoms.is_empty() || options.max_matches == 0 {
        return out;
    }
    let config = MatchConfig {
        uniquify: false,
        ..MatchConfig::default()
    };
    let mut seen = rustc_hash::FxHashSet::<Vec<usize>>::default();
    let radicals = query_radicals(query_mol);
    with_perceived_target(target, |view| {
        let _ = for_each_embedding_until(query, view, &config, |m| {
            if !atoms_agree(query_mol, &radicals, view, m) {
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
}
