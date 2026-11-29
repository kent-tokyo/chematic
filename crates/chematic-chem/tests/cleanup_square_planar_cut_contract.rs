use chematic_chem::standardize::cleanup;

fn fragments(smiles: &str) -> usize {
    let out = cleanup(&chematic_smiles::parse(smiles).unwrap());
    chematic_smiles::canonical_smiles(&out).split('.').count()
}

#[test]
fn fully_cut_three_coordinate_square_planar_metals_disconnect_every_ligand() {
    for smiles in ["[Pt@SP2](Cl)(Cl)Cl", "[Pt@SP3](Cl)(Cl)Cl", "O[Na](O)O"] {
        assert_eq!(fragments(smiles), 4, "{smiles}");
    }
}
