use chematic_smarts::rdkit_query_from_molecule;

#[test]
fn molecule_query_keeps_atom_and_bond_indices() {
    let mol = chematic_smiles::parse("CC(=O)[13CH3]").unwrap();
    let query = rdkit_query_from_molecule(&mol);
    assert_eq!(query.atoms.len(), 4);
    assert_eq!(query.bonds.len(), 3);
}
