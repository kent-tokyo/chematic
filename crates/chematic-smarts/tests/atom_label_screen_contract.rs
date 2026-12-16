//! The atom-label screen exported for the Lean proof in `formal/graph` never
//! rejects a real match: every matched target atom satisfies its query atom's
//! label, and the query's label words are a subset of the target's.

use chematic_smarts::match_vf2::{
    atom_label_features, query_atom_label_signature, query_atom_labels,
    target_atom_label_signature, target_atom_props,
};
use chematic_smarts::{find_matches, parse_smarts};
use chematic_smiles::parse;

#[test]
fn atom_labels_hold_on_every_match() {
    let features = atom_label_features();
    assert!(features.iter().any(|&mask| mask != 0));
    let cases = [
        ("[#6;X3]=O", "CC(=O)Nc1ccccc1"),
        ("[N;H1]C=O", "CC(=O)Nc1ccccc1"),
        ("c1ccccc1", "CC(=O)Nc1ccccc1"),
        ("[O;-1]", "CC(=O)[O-]"),
        ("[#8]~[#6]", "OCC(O)=O"),
        ("[Cl,Br]", "ClCCBr"),
        ("[R2]", "c1ccc2ccccc2c1"),
    ];
    for (smarts, smiles) in cases {
        let query = parse_smarts(smarts).unwrap();
        let target = parse(smiles).unwrap();
        let labels = query_atom_labels(&query);
        let props = target_atom_props(&target);
        assert_eq!(labels.len(), query.atoms.len(), "{smarts}");
        assert_eq!(props.len(), target.atom_count(), "{smiles}");
        let matches = find_matches(&query, &target);
        assert!(!matches.is_empty(), "{smarts} in {smiles}");
        for mapping in &matches {
            for (&q, t) in mapping {
                let (mask, value) = labels[q];
                assert_eq!(props[t.0 as usize] & mask, value, "{smarts} atom {q}");
            }
        }
        let required = query_atom_label_signature(&query);
        let offered = target_atom_label_signature(&target);
        for word in 0..8 {
            assert_eq!(required[word] & !offered[word], 0, "{smarts} word {word}");
        }
    }
}
