//! RDKit-model SMARTS writing spells a quadruple bond as `$`.
#[test]
fn rdkit_smarts_writes_quadruple_bonds_as_dollar() {
    let mol = chematic_smiles::parse("C$C").unwrap();
    assert_eq!(
        chematic_smiles::rdkit_smarts(&mol, true, None).unwrap(),
        "[#6]$[#6]"
    );
}
