use chematic_mol::{hub_smiles_to_mol2_3d_checked, hub_smiles_to_mol2_or_mol_checked};

#[test]
fn checked_format_fallback_distinguishes_mol2_and_v2000() {
    let mol2 = hub_smiles_to_mol2_or_mol_checked("C[C@H](O)F", 42, 2).unwrap();
    assert_eq!(mol2.format, "mol2");
    assert!(mol2.mol2_rejection.is_none());
    assert!(mol2.text.contains("@<TRIPOS>MOLECULE"));
    let mol = hub_smiles_to_mol2_or_mol_checked("C[C@H](O)C(F)Cl", 42, 2).unwrap();
    assert_eq!(mol.format, "mol");
    assert!(
        mol.mol2_rejection
            .as_deref()
            .unwrap()
            .contains("identity differs")
    );
    assert!(mol.text.contains("V2000"));
    let parsed = chematic_mol::read_mol_with_diagnostics(&mol.text)
        .unwrap()
        .mol;
    assert_eq!(
        chematic_smiles::rdkit_canonical_smiles(&parsed).unwrap(),
        "C[C@H](O)C(F)Cl"
    );
}

#[test]
fn checked_format_fallback_validates_inputs_before_retrying() {
    for smiles in ["CC.CC", "CC title", "C[C@H](F)Cl |&1:1|"] {
        assert!(hub_smiles_to_mol2_or_mol_checked(smiles, 42, 2).is_err());
    }
    for (seed, count) in [(-1, 1), (42, 0), (42, 17), (i32::MAX, 2)] {
        assert!(hub_smiles_to_mol2_or_mol_checked("CC", seed, count).is_err());
    }
    let isotope = hub_smiles_to_mol2_or_mol_checked("[13CH4]", 42, 2).unwrap();
    assert_eq!(isotope.format, "mol");
    let error = hub_smiles_to_mol2_or_mol_checked("[C@SP1](F)(Cl)(Br)I", 42, 2)
        .unwrap_err()
        .to_string();
    assert!(error.contains("MOL2 rejected:"), "{error}");
    assert!(error.contains("V2000:"), "{error}");
}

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
    let read = chematic_smiles::rdkit::rdkit_mol_from_mol2_block_with_charge_fallback(
        &text, true, true, true,
    )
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
        .expect_err("newly inferred stereo must be rejected")
        .to_string();
    assert!(error.contains("MOL2 read-back identity differs"), "{error}");
}

#[test]
fn hub_read_refuses_write_only_format() {
    let error =
        chematic_mol::hub_read("acesin", "", &chematic_mol::HubOptions::default()).unwrap_err();
    assert!(matches!(error, chematic_mol::HubError::NotReadable(ref id) if id == "acesin"));
}

#[test]
fn inputs_without_an_rdkit_identity_are_refused() {
    for smiles in ["C(C)(C)(C)(C)C", "c1cccc1"] {
        let e = hub_smiles_to_mol2_3d_checked(smiles, 42, 1)
            .unwrap_err()
            .to_string();
        assert!(e.contains("input identity"), "{smiles}: {e}");
        let e = hub_smiles_to_mol2_or_mol_checked(smiles, 42, 1)
            .unwrap_err()
            .to_string();
        assert!(e.contains("input identity"), "{smiles}: {e}");
    }
    // A dummy atom has no contact radius for 3D embedding; the MOL2-or-MOL
    // fallback still writes it as MOL.
    assert!(hub_smiles_to_mol2_3d_checked("*C", 42, 1).is_err());
    assert_eq!(
        hub_smiles_to_mol2_or_mol_checked("*C", 42, 1)
            .unwrap()
            .format,
        "mol"
    );
    assert!(hub_smiles_to_mol2_3d_checked("C1CC", 42, 1).is_err());
    assert_eq!(
        hub_smiles_to_mol2_or_mol_checked("[H][H]", 42, 1)
            .unwrap()
            .format,
        "mol2"
    );
}
