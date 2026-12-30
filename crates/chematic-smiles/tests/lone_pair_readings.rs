//! The two named readings of `@` at a lone-pair centre.

use chematic_smiles::{
    canonical_smiles, parse, parse_lone_pair_as_hydrogen, parse_lone_pair_rdkit,
};

/// `(spelling, the same centre spelled so that all toolkits agree, whether
/// RDKit reads the mirror image)`. The hydrogen-like column was checked with
/// Indigo 1.49.0 and Open Babel 3.1.1, the RDKit one with RDKit 2026.09.3.
const CASES: [(&str, &str, bool); 9] = [
    ("[S@](=O)(C)CC", "C[S@](=O)CC", true),
    ("[S@+]([O-])(C)CC", "C[S@+]([O-])CC", true),
    ("[P@](F)(C)CC", "C[P@](F)CC", true),
    ("[Na+].[S@](=O)(C)CC", "[Na+].C[S@](=O)CC", true),
    ("C[C@H]1CC[S@+]1[O-]", "C1[S@@+]([O-])[C@@H](C)C1", true),
    ("C[C@H]1CC[P@]1F", "C1[P@@](F)[C@@H](C)C1", true),
    ("C[C@H]1CC[S@]1=O", "C1[S@@](=O)[C@@H](C)C1", false),
    ("[S@]1(=O)CC[C@@H]1C", "C1[S@](=O)[C@@H](C)C1", true),
    ("[S@+]1([O-])CC[C@@H]1C", "C1[S@+]([O-])[C@@H](C)C1", false),
];

#[test]
fn each_function_gives_its_reading() {
    for (spelling, agreed, rdkit_differs) in CASES {
        let agreed = canonical_smiles(&parse(agreed).unwrap());
        let as_hydrogen = canonical_smiles(&parse_lone_pair_as_hydrogen(spelling).unwrap());
        let rdkit = canonical_smiles(&parse_lone_pair_rdkit(spelling).unwrap());
        assert_eq!(as_hydrogen, agreed, "{spelling}");
        assert_eq!(rdkit != agreed, rdkit_differs, "{spelling}");
        assert_eq!(rdkit, canonical_smiles(&parse(spelling).unwrap()));
    }
}

#[test]
fn other_centres_read_the_same_in_both() {
    for smiles in [
        "C[S@](=O)CC",
        "[C@H](O)(C)CC",
        "[C@](O)(F)(C)CC",
        "[P@](=O)(O)(C)CC",
        "C[C@H]1CCO1",
        "OC(Cl)=[C@]=C(C)F",
        "F/C=C/F",
    ] {
        assert_eq!(
            canonical_smiles(&parse_lone_pair_as_hydrogen(smiles).unwrap()),
            canonical_smiles(&parse_lone_pair_rdkit(smiles).unwrap()),
            "{smiles}"
        );
    }
}

#[test]
fn errors_are_the_same_as_for_parse() {
    for bad in ["", "C(", "C1CC", "CO(C)C"] {
        assert!(parse_lone_pair_as_hydrogen(bad).is_err(), "{bad:?}");
        assert!(parse_lone_pair_rdkit(bad).is_err(), "{bad:?}");
    }
}
