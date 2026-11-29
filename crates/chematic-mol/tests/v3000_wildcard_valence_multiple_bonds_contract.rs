//! V3000 writing counts double and triple bonds when it records the valence
//! of a hydrogen-bearing wildcard atom, and records none for aromatic bonds.
fn first_atom_line(smiles: &str) -> String {
    let mol = chematic_smiles::parse(smiles).unwrap();
    let coords = vec![(0.0, 0.0); mol.atom_count()];
    let block = chematic_mol::write_mol_v3000(&mol, &Default::default(), &coords);
    block
        .lines()
        .find(|line| line.starts_with("M  V30 1 R "))
        .unwrap()
        .to_owned()
}

#[test]
fn wildcard_valence_includes_double_and_triple_bond_orders() {
    assert!(first_atom_line("[*H]=O").ends_with("HCOUNT=1 VAL=3"));
    assert!(first_atom_line("[*H]#N").ends_with("HCOUNT=1 VAL=4"));
}

#[test]
fn wildcard_with_an_aromatic_bond_has_no_valence_property() {
    let line = first_atom_line("[*H]1:c:c:c:c:c1");
    assert!(line.ends_with("HCOUNT=1"), "{line}");
}
