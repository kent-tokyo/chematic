use chematic_iupac::name;
use chematic_smiles::parse;

#[test]
fn names_benzoyloxy_acid_consistently_and_refuses_unsupported_substitution() {
    for smiles in ["CC(OC(=O)c1ccccc1)C(=O)O", "O=C(O)C(C)OC(=O)c1ccccc1"] {
        assert_eq!(
            name(&parse(smiles).unwrap()).unwrap(),
            "2-(benzoyloxy)propanoic acid"
        );
    }
    let substituted = parse("CC(OC(=O)c1ccc(Cl)cc1)C(=O)O").unwrap();
    // Named by the read-back namer (#2484).
    assert_eq!(
        name(&substituted).unwrap(),
        "2-[(4-chlorobenzoyl)oxy]propanoic acid"
    );
}
