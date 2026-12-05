#![cfg(feature = "native-inchi")]
use chematic_inchi::standard_inchi;
use chematic_smiles::parse;

#[test]
fn aromatic_recovery_preserves_ez_and_tetrahedral_inchi() {
    for (smiles, expected) in [
        (
            r"C(/n1:C:ncc1)([se]1c(cccc1)OCC(C)C)=C(/CN(C)C)C",
            "InChI=1S/C18H27N3OSe/c1-15(2)13-22-17-8-6-7-11-23(17)18(16(3)12-20(4)5)21-10-9-19-14-21/h6-11,14-15H,12-13H2,1-5H3/b18-16+",
        ),
        (
            r"C(/n1:C:ncc1)([se]1c(cccc1)OCC(C)C)=C(\CN(C)C)C",
            "InChI=1S/C18H27N3OSe/c1-15(2)13-22-17-8-6-7-11-23(17)18(16(3)12-20(4)5)21-10-9-19-14-21/h6-11,14-15H,12-13H2,1-5H3/b18-16-",
        ),
        (
            r"C(/n1:C:ncc1)([se]1c(cccc1)OC[C@H](C)F)=C(/CN(C)C)C",
            "InChI=1S/C17H24FN3OSe/c1-14(11-20(3)4)17(21-9-8-19-13-21)23-10-6-5-7-16(23)22-12-15(2)18/h5-10,13,15H,11-12H2,1-4H3/b17-14+/t15-,23?/m0/s1",
        ),
        (
            r"C(/n1:C:ncc1)([se]1c(cccc1)OC[C@@H](C)F)=C(/CN(C)C)C",
            "InChI=1S/C17H24FN3OSe/c1-14(11-20(3)4)17(21-9-8-19-13-21)23-10-6-5-7-16(23)22-12-15(2)18/h5-10,13,15H,11-12H2,1-4H3/b17-14+/t15-,23?/m1/s1",
        ),
        (
            "NN1C(=O)c2c(cc3ccc[c]c3n[C@H]3CC[C@@H](n4cc2c2ccccc24)O3)C1=O",
            "InChI=1S/C23H17N4O3/c24-27-22(28)15-11-13-5-1-3-7-17(13)25-19-9-10-20(30-19)26-12-16(21(15)23(27)29)14-6-2-4-8-18(14)26/h1-6,8,11-12,19-20H,9-10,24H2/t19-,20+/m1/s1",
        ),
        (
            "NN1C(=O)c2c(cc3ccc[c]c3n[C@@H]3CC[C@H](n4cc2c2ccccc24)O3)C1=O",
            "InChI=1S/C23H17N4O3/c24-27-22(28)15-11-13-5-1-3-7-17(13)25-19-9-10-20(30-19)26-12-16(21(15)23(27)29)14-6-2-4-8-18(14)26/h1-6,8,11-12,19-20H,9-10,24H2/t19-,20+/m0/s1",
        ),
    ] {
        let mol = parse(smiles).unwrap();
        let before = mol.clone();
        assert_eq!(standard_inchi(&mol).unwrap(), expected, "{smiles}");
        assert_eq!(
            mol.atoms().collect::<Vec<_>>(),
            before.atoms().collect::<Vec<_>>()
        );
        assert_eq!(
            mol.bonds().collect::<Vec<_>>(),
            before.bonds().collect::<Vec<_>>()
        );
        for (idx, _) in mol.atoms() {
            assert_eq!(
                mol.stereo_neighbor_order(idx),
                before.stereo_neighbor_order(idx)
            );
        }
        for (idx, _) in mol.bonds() {
            assert_eq!(mol.bond_direction(idx), before.bond_direction(idx));
        }
    }
}
