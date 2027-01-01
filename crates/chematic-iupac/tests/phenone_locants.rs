use chematic_iupac::opsin;
use chematic_smiles::canonical_smiles;

#[test]
fn phenone_ring_numbering_is_chosen_for_the_whole_parent() {
    // A position absent from the chain can force all unprimed locants onto the ring.
    for (name, explicit) in [
        ("4-methylacetophenone", "4'-methylacetophenone"),
        ("4-methoxyacetophenone", "4'-methoxyacetophenone"),
        ("3,4-dimethoxyacetophenone", "3',4'-dimethoxyacetophenone"),
        ("4-methylpropiophenone", "4'-methylpropiophenone"),
        ("3-nitroacetophenone", "3'-nitroacetophenone"),
        ("2,4-dihydroxyacetophenone", "2',4'-dihydroxyacetophenone"),
        (
            "4-tert-butyl-2,6-dimethylacetophenone",
            "4'-tert-butyl-2',6'-dimethylacetophenone",
        ),
        ("3,4-dimethoxypropiophenone", "3',4'-dimethoxypropiophenone"),
        (
            "4-(2-chlorophenyl)acetophenone",
            "4'-(2-chlorophenyl)acetophenone",
        ),
        (
            "3,4-methylenedioxypropiophenone",
            "3',4'-methylenedioxypropiophenone",
        ),
    ] {
        let expected = canonical_smiles(&opsin::read(explicit).unwrap().molecule);
        for read in [opsin::read, opsin::read_lenient] {
            let result = read(name).unwrap_or_else(|e| panic!("{name}: {e}"));
            assert_eq!(canonical_smiles(&result.molecule), expected, "{name}");
        }
    }
}

#[test]
fn phenones_keep_valid_chain_locants_and_reject_inconsistent_numbering() {
    for read in [opsin::read, opsin::read_lenient] {
        for (name, smiles) in [
            ("2-bromoacetophenone", "BrCC(=O)C1=CC=CC=C1"),
            ("4-chlorobutyrophenone", "ClCCCC(=O)C1=CC=CC=C1"),
            (
                "4-chloro-4'-fluorobutyrophenone",
                "ClCCCC(=O)C1=CC=C(F)C=C1",
            ),
            ("2,3-dimethoxypropiophenone", "COCC(OC)C(=O)C1=CC=CC=C1"),
        ] {
            let expected = canonical_smiles(&chematic_smiles::parse(smiles).unwrap());
            assert_eq!(
                canonical_smiles(&read(name).unwrap().molecule),
                expected,
                "{name}"
            );
        }
        for name in [
            "7-chloroacetophenone",
            "4-chloro-5'-fluoroacetophenone",
            "4,5'-methylenedioxyacetophenone",
        ] {
            assert!(read(name).is_err(), "{name}");
        }
    }
}
