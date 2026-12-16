use super::*;

fn smi(s: &str) -> Molecule {
    chematic_smiles::parse(s).unwrap()
}

fn run(smarts: &str, smiles: &str) -> StereoDeterminationReport {
    stereo_determination(smarts, &smi(smiles), &StereoDeterminationConfig::default()).unwrap()
}

#[test]
fn unspecified_lactic_acid_depends_on_the_centre() {
    let r = run("C[C@H](O)C(=O)O", "CC(O)C(=O)O");
    assert_eq!(
        r.determination,
        StereoDetermination::SomeMatch,
        "{}",
        r.summary()
    );
    assert_eq!((r.unassigned, r.isomers, r.matching), (Some(1), 2, 1));
    assert!(r.matching_example.is_some() && r.non_matching_example.is_some());
    assert_ne!(r.matching_example, r.non_matching_example);
    assert_eq!(r.deciding_atoms, vec![1], "{}", r.summary());
    let why = r.non_matching_explanation.as_ref().unwrap();
    assert_eq!(why.status, chematic_smarts::ExplainStatus::Explained);
    let summary = r.summary();
    assert!(summary.contains("1 of 2 stereoisomers match"), "{summary}");
    assert!(
        summary.contains("Stereo to check in the input: atom 1"),
        "{summary}"
    );
    let json = r.to_json();
    assert!(
        json.starts_with("{\"determination\":\"some_match\""),
        "{json}"
    );
    assert!(json.contains("\"deciding_atoms\":[1]"), "{json}");
}

#[test]
fn decided_inputs_and_achiral_queries() {
    // Specified input: one isomer, decided either way.
    let one = run("C[C@H](O)C(=O)O", "C[C@H](O)C(=O)O");
    let other = run("C[C@H](O)C(=O)O", "C[C@@H](O)C(=O)O");
    assert_eq!(one.isomers, 1);
    assert_eq!(one.unassigned, Some(0));
    assert_ne!(one.determination, other.determination);
    for r in [&one, &other] {
        assert!(matches!(
            r.determination,
            StereoDetermination::AllMatch | StereoDetermination::NoneMatch
        ));
        assert!(r.summary().contains("does not change the result"));
        assert!(r.non_matching_explanation.is_none());
    }
    // A query without stereo matches every isomer; an unrelated one none.
    let all = run("CC(O)C(=O)O", "CC(O)C(=O)O");
    assert_eq!(all.determination, StereoDetermination::AllMatch);
    assert_eq!(all.isomers, 2);
    let none = run("[N]", "CC(O)C(=O)O");
    assert_eq!(none.determination, StereoDetermination::NoneMatch);
    assert!(none.to_json().contains("\"determination\":\"none_match\""));
}

#[test]
fn too_many_isomers_are_undetermined_and_bad_smarts_is_an_error() {
    let config = StereoDeterminationConfig {
        max_isomers: 2,
        ..StereoDeterminationConfig::default()
    };
    let r = stereo_determination("C[C@H](O)CC", &smi("CC(O)C(Cl)C(O)C"), &config).unwrap();
    assert_eq!(r.determination, StereoDetermination::Undetermined);
    assert_eq!(r.isomers, 0);
    assert!(
        r.reason
            .as_deref()
            .unwrap()
            .contains("exceed the limit of 2")
    );
    assert!(r.summary().starts_with("Undetermined"));
    assert!(r.to_json().contains("\"non_matching_explanation\":null"));
    assert!(stereo_determination("C[C@H", &smi("CC"), &config).is_err());
}

#[test]
fn double_bond_stereo_is_enumerated_too() {
    let r = run("C/C=C/C", "CC=CC");
    assert_eq!(r.isomers, 2, "{}", r.summary());
    assert_eq!(r.unassigned, Some(1));
    assert_eq!(r.determination, StereoDetermination::SomeMatch);
    assert_eq!(r.matching_example.as_deref(), Some("C/C=C/C"));
    assert!(!r.deciding_atoms.is_empty(), "{}", r.summary());
    // A meso-capable diol: three isomers, two of them match.
    let diol = run("C[C@H](O)CC", "CC(O)CC(O)C");
    assert_eq!((diol.isomers, diol.matching), (3, 2), "{}", diol.summary());
}

#[test]
fn json_escapes_single_isomers_and_unreadable_molecules() {
    assert_eq!(
        json_str("a\"b\\c\nd\re\tf\u{1}g"),
        "\"a\\\"b\\\\c\\nd\\re\\tf\\u0001g\""
    );
    for (smarts, smiles) in [("CO", "CCO"), ("N", "CCO")] {
        let r = run(smarts, smiles);
        assert_eq!(r.isomers, 1, "{}", r.summary());
        assert!(r.summary().contains("1 stereoisomer"), "{}", r.summary());
    }
    let input = smi("C[C@H](O)C(=O)O");
    assert!(back_to_input(&input, &smi("CC")).is_none());
    // Structures the RDKit model refuses are left undetermined.
    for smiles in ["[H]C(C)(C)(C)C", "c1cccc1"] {
        let r = run("C", smiles);
        assert_eq!(r.determination, StereoDetermination::Undetermined);
        assert!(
            r.reason.as_deref().unwrap().contains("not enumerated"),
            "{:?}",
            r.reason
        );
    }
}
