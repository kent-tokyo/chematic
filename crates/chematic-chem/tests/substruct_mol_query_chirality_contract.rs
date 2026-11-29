//! Molecule-as-query matching with RDKit `useChirality`: a chiral query only
//! matches the target enantiomer, an achiral query ignores target stereo, and
//! a non-chiral search ignores both.

use chematic_chem::substruct_edit::{SubstructQuery, substruct_matches_mol_with_chirality};
use chematic_smarts::MolMatchOptions;
use chematic_smiles::parse;

#[test]
fn chiral_molecule_query_distinguishes_enantiomers() {
    let query = parse("C[C@H](N)O").unwrap();
    let same = parse("C[C@H](N)O").unwrap();
    let mirror = parse("C[C@@H](N)O").unwrap();
    let options = MolMatchOptions::default();
    assert!(!substruct_matches_mol_with_chirality(&same, &query, options, true).is_empty());
    assert!(substruct_matches_mol_with_chirality(&mirror, &query, options, true).is_empty());
    assert!(!substruct_matches_mol_with_chirality(&mirror, &query, options, false).is_empty());
}

#[test]
fn achiral_molecule_query_ignores_target_stereo() {
    let query = parse("CC(N)O").unwrap();
    let target = parse("C[C@@H](N)O").unwrap();
    let hits =
        substruct_matches_mol_with_chirality(&target, &query, MolMatchOptions::default(), true);
    assert_eq!(hits.len(), 1);
}

#[test]
fn molecule_query_reports_atom_count_and_matches() {
    let query_mol = parse("CO").unwrap();
    let query = SubstructQuery::Molecule(&query_mol);
    assert_eq!(query.atom_count(), 2);
    assert_eq!(query.matches(&parse("CCO").unwrap()).len(), 1);
}
