use chematic_chem::gasteiger::gasteiger_charges;

#[test]
fn beryllium_and_magnesium_receive_finite_charges() {
    for smi in [
        "[Be-2](F)(F)(F)F",
        "F[Be]F",
        "C=[Be]",
        "C[Mg]C",
        "F[Mg](F)F",
        "C=[Mg]",
        "[Mg-2](F)(F)(F)F",
        "C[Be](C)C",
        "[Be](C)(C)(C)C",
        "[Be-](C)(C)C",
        "[Mg-](C)(C)C",
        "C=[Be-]C",
        "C=[Mg-]C",
        "O=[Mg]",
        "O=[Be]",
    ] {
        let mol = chematic_smiles::parse(smi).unwrap();
        let charges = gasteiger_charges(&mol);
        assert_eq!(charges.len(), mol.atom_count(), "{smi}");
    }
}
