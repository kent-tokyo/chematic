use chematic_rxn::retro_disconnect;

#[test]
fn empty_template_list_falls_back_to_defaults() {
    let mol = chematic_smiles::parse("CC(=O)OCC").unwrap();
    let results = retro_disconnect(&mol, &[], 0);
    assert!(!results.is_empty());
}
