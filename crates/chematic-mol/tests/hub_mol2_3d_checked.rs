use chematic_mol::hub_smiles_to_mol2_3d_checked;

#[test]
fn checked_3d_mol2_preserves_configured_tetrahedral_center_on_port_readback() {
    for s in ["C[C@H](O)F", "C[C@@H](O)F"] {
        let text = hub_smiles_to_mol2_3d_checked(s, 42, 2).unwrap();
        let read = chematic_smiles::rdkit_mol_from_mol2_block(&text, true, true, true).unwrap();
        let expected =
            chematic_smiles::rdkit_canonical_smiles(&chematic_smiles::parse(s).unwrap()).unwrap();
        assert_eq!(read.smiles, expected);
        assert!(read.coords.iter().any(|v| v[2].abs() > 0.01));
    }
}

#[test]
fn checked_3d_mol2_accepts_aromatic_cation_without_atomexpr_charge() {
    let text = hub_smiles_to_mol2_3d_checked("C[n+]1ccccc1", 42, 2).unwrap();
    let read =
        chematic_smiles::rdkit_mol_from_mol2_block_with_charge_fallback(&text, true, true, true)
            .unwrap();
    assert_eq!(read.smiles, "C[n+]1ccccc1");
}

#[test]
fn checked_3d_mol2_refuses_unverified_or_lossy_cases() {
    assert!(hub_smiles_to_mol2_3d_checked("CC.CC", 42, 2).is_err());
    assert!(hub_smiles_to_mol2_3d_checked("CC\nCCC\n", 42, 2).is_err());
    assert!(hub_smiles_to_mol2_3d_checked("C[C@H](F)Cl |&1:1|", 42, 2).is_err());
    assert!(hub_smiles_to_mol2_3d_checked("C[C@H](F)Cl title", 42, 2).is_err());
    assert!(hub_smiles_to_mol2_3d_checked("[13CH4]", 42, 2).is_err());
    assert!(hub_smiles_to_mol2_3d_checked("CC", -1, 2).is_err());
    assert!(hub_smiles_to_mol2_3d_checked("CC", 42, 0).is_err());
    let error = hub_smiles_to_mol2_3d_checked("C[C@H](O)C(F)Cl", 42, 2)
        .err()
        .expect("newly inferred stereo must be rejected")
        .to_string();
    assert!(error.contains("MOL2 read-back identity differs"), "{error}");
}
