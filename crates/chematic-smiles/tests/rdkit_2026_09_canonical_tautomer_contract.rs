//! RDKit 2026.09.3 `TautomerEnumerator::Canonicalize`: tautomers are scored
//! only with the default terms whose element and connectivity screens match
//! the input (`makeOptimizedScorer`), and score ties prefer retained stereo
//! before SMILES order. Expected strings from RDKit 2026.09.3.

#[test]
fn canonical_tautomer_matches_rdkit_2026_09() {
    for (input, want) in [
        // No aromatic carbon in the input: `[c]=!@[N]` (-1) is not scored,
        // so the imine ties the amine and wins on SMILES order.
        ("N=C1NC(=O)CS1", "N=c1[nH]c(O)cs1"),
        (
            "N=C1NC(=O)[CH](S1)C2=CC=CC=C2",
            "N=c1[nH]c(O)c(-c2ccccc2)s1",
        ),
        (
            "OC1=C(O)C=C2C(=C1)OC3=CC(=O)C(=CC3=C2C4=CC=CC=C4)O",
            "O=c1cc2oc3cc(O)c(O)cc3c(-c3ccccc3)c-2cc1O",
        ),
        ("Oc1ccccn1", "O=c1cccc[nH]1"),
        ("CC(=O)[C@H](C)O", "CC(=O)C(C)O"),
    ] {
        let mol = chematic_smiles::parse(input).unwrap();
        assert_eq!(
            chematic_smiles::rdkit_canonical_tautomer(&mol).unwrap(),
            want,
            "{input}"
        );
    }
}
