//! A ring S+, P, As or N with a lone pair and one ring-closure bond is read as
//! RDKit 2026.09 reads it: standard InChI, CIP and canonical SMILES agree.
#![cfg(feature = "native-inchi")]

use chematic_inchi::native::standard_inchi;
use chematic_smiles::{canonical_smiles, parse};

/// (spellings of one molecule, RDKit's InChI stereo layer)
const CASES: [(&[&str], &str); 4] = [
    (
        &["C[S@+]1CC[C@H]1C", "C1C[C@@H](C)[S@+]1C"],
        "/t5-,6-/m1/s1",
    ),
    (&["C[P@]1CC[C@H]1C", "[C@@H]1(C)CC[P@@]1C"], "/t5-,6-/m1/s1"),
    (&["C[As@]1CC[C@H]1C"], "/t5-,6-/m1/s1"),
    (&["C[N@]1C[C@H]1C"], "/t4-,5-/m1/s1"),
];

#[test]
fn inchi_follows_rdkit_and_survives_canonical_rewrites() {
    for (spellings, stereo) in CASES {
        for smiles in spellings {
            let molecule = parse(smiles).unwrap();
            let inchi = standard_inchi(&molecule).unwrap();
            assert!(inchi.ends_with(stereo), "{smiles}: {inchi}");
            let rewritten = canonical_smiles(&molecule);
            let again = standard_inchi(&parse(&rewritten).unwrap()).unwrap();
            assert_eq!(again, inchi, "{smiles} -> {rewritten}");
        }
    }
}
