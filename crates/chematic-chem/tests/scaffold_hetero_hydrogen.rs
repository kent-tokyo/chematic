use chematic_chem::murcko_scaffold;
use chematic_smiles::{canonical_smiles_stable_key, parse};

#[test]
fn removed_substituents_do_not_invent_two_hydrogens() {
    // RDKit 2025.09.3 Murcko scaffold references for the four exposed
    // sulfur/phosphorus residuals; unrelated stereocentres were removed.
    for (input, expected) in [
        (
            "CC(=O)N(C(=O)N=[S+]([O-])(c1ccc(C)cc1)N(C)C(C)=O)c1ccc(Cl)cc1",
            "O=C(N=[S+]c1ccccc1)Nc1ccccc1",
        ),
        (
            "CCCCN(C(C)=O)[S+]([O-])(=NC(=O)N(C(C)=O)c1ccc(Cl)cc1)c1ccc(C)cc1",
            "O=C(N=[S+]c1ccccc1)Nc1ccccc1",
        ),
        (
            "N[P@]1(Cl)=NP(N2CC2)(N2CC2)=N[P@](N)(Cl)=N1",
            "C1CN1P1(N2CC2)=NP=NP=N1",
        ),
        (
            "CN[P@@]1(N)=NP(N2CC2)(N2CC2)=N[P@](N)(NC)=N1",
            "C1CN1P1(N2CC2)=NP=NP=N1",
        ),
    ] {
        let actual = murcko_scaffold(&parse(input).unwrap());
        let expected = parse(expected).unwrap();
        let actual_key = canonical_smiles_stable_key(&actual);
        let expected_key = canonical_smiles_stable_key(&expected);
        assert!(
            actual_key.is_some(),
            "unsupported actual scaffold for {input}"
        );
        assert_eq!(actual_key, expected_key, "{input}");
    }
}

#[test]
fn existing_explicit_radical_cases_are_not_changed_by_the_narrow_rule() {
    for (input, previous_output) in [
        ("C[P](C)(c1ccccc1)c1ccccc1", "[PH2](c1ccccc1)c2ccccc2"),
        ("C[SH+](c1ccccc1)c1ccccc1", "[SH2+](c1ccccc1)c2ccccc2"),
    ] {
        let scaffold = murcko_scaffold(&parse(input).unwrap());
        let previous = parse(previous_output).unwrap();
        let actual = canonical_smiles_stable_key(&scaffold);
        let expected = canonical_smiles_stable_key(&previous);
        assert!(actual.is_some(), "unsupported scaffold for {input}");
        assert_eq!(actual, expected);
    }
}
