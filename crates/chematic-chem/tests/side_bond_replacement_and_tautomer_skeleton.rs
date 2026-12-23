//! Replacement keeps directed bonds (those of the replacement and those of the
//! first matched atom), and tautomer queries keep isotopes in their skeleton.

use chematic_chem::substruct_edit::{SubstructQuery, replace_substructs};
use chematic_chem::substruct_library::TautomerQuery;
use chematic_smiles::{canonical_smiles, parse};

#[test]
fn replacement_keeps_double_bond_geometry_from_both_sides() {
    let pattern = chematic_smarts::parse_smarts("[CH]=C").unwrap();
    let replacement = parse("C(/C=C/F)").unwrap();
    for smiles in ["F/C=C/Cl", "F/C=C\\Cl"] {
        let mol = parse(smiles).unwrap();
        let out = replace_substructs(
            &mol,
            SubstructQuery::Smarts(&pattern),
            &replacement,
            true,
            0,
        )
        .unwrap();
        let text = canonical_smiles(&out[0]);
        assert!(
            text.contains('F') && text.contains('/'),
            "{smiles} -> {text}"
        );
    }
}

#[test]
fn tautomer_query_keeps_isotopes() {
    let query = TautomerQuery::new(&parse("C[13C](=O)CC(C)=O").unwrap());
    let labelled = parse("C[13C](O)=CC(C)=O").unwrap();
    let unlabelled = parse("CC(O)=CC(C)=O").unwrap();
    assert!(!query.substruct_matches(&labelled, 1).is_empty());
    assert!(query.substruct_matches(&unlabelled, 1).is_empty());
}
