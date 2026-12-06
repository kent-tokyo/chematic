use chematic_mol::{HubOptions, hub_convert, hub_convert_to_mol2_with_report};

#[test]
fn mol2_report_identifies_source_fields_and_flat_hypervalent_risk() {
    let input = "[13CH3:7][C@H](F)C/C=C/C.S(=O)(=O)(C)N\n";
    let options = HubOptions::default();
    let result = hub_convert_to_mol2_with_report(input, "smi", &options).unwrap();
    assert_eq!(
        result.text,
        hub_convert(input, "smi", "mol2", &options).unwrap()
    );
    assert_eq!(result.structures.len(), 1);
    let report = &result.structures[0];
    assert_eq!(report.isotope_atoms, [0]);
    assert_eq!(report.atom_map_atoms, [0]);
    assert_eq!(report.configured_stereo_atoms, [1]);
    assert_eq!(report.directional_bonds.len(), 2);
    assert_eq!(report.flat_unconfigured_four_neighbor_s_or_p.len(), 1);
    assert!(report.flat_coordinates);
    assert!(report.atropisomer_bonds.is_empty());
    assert_eq!(report.enhanced_stereo_groups, 0);
    let readback = chematic_mol::parse_mol2_record(&result.text).unwrap();
    assert_eq!(
        readback.molecule.atom(chematic_core::AtomIdx(0)).isotope,
        None
    );
    assert_eq!(
        readback.molecule.atom(chematic_core::AtomIdx(0)).atom_map,
        None
    );
}

#[test]
fn mol2_report_keeps_record_boundaries_and_errors() {
    let options = HubOptions::default();
    let result = hub_convert_to_mol2_with_report("CCO\n[13CH4]\n", "smi", &options).unwrap();
    assert_eq!(result.structures.len(), 2);
    assert!(result.structures[0].isotope_atoms.is_empty());
    assert_eq!(result.structures[1].isotope_atoms, [0]);
    assert_eq!(result.text.matches("@<TRIPOS>MOLECULE").count(), 2);
    assert!(hub_convert_to_mol2_with_report("CCO", "not-a-format", &options).is_err());
}

#[test]
fn implicit_hydrogen_counts_towards_phosphorus_neighbors() {
    let input = "NC(N)=NCCCC(N)[PH](=O)O";
    let result = hub_convert_to_mol2_with_report(input, "smi", &HubOptions::default()).unwrap();
    assert_eq!(
        result.structures[0]
            .flat_unconfigured_four_neighbor_s_or_p
            .len(),
        1
    );
}

#[test]
fn mol2_report_distinguishes_unconfigured_atom_and_ez_candidates() {
    let options = HubOptions::default();
    for (smiles, atom_indices, ez_count) in [
        ("CC(F)Cl", vec![1], 0),
        ("C[C@H](F)Cl", vec![], 0),
        ("CS(=O)CC", vec![1], 0),
        ("CC=CC", vec![], 1),
        ("C/C=C/C", vec![], 0),
        ("CC(C)C", vec![], 0),
        ("O=C=O", vec![], 0),
    ] {
        let output = hub_convert_to_mol2_with_report(smiles, "smi", &options).unwrap();
        let report = &output.structures[0];
        assert_eq!(
            report.unconfigured_potential_stereo_atoms, atom_indices,
            "{smiles}"
        );
        assert_eq!(report.unconfigured_potential_ez_count, ez_count, "{smiles}");
        let serialized = serde_json::to_value(&output).unwrap();
        assert_eq!(
            serialized["structures"][0]["unconfigured_potential_stereo_atoms"],
            serde_json::json!(atom_indices),
            "{smiles}"
        );
        assert_eq!(
            serialized["structures"][0]["unconfigured_potential_ez_count"],
            serde_json::json!(ez_count),
            "{smiles}"
        );
        assert_eq!(
            output.text,
            hub_convert(smiles, "smi", "mol2", &options).unwrap()
        );
    }
}

#[test]
fn rdkit_style_ambiguity_can_report_ring_coupled_candidates() {
    let options = HubOptions::default();
    for (smiles, multiple) in [
        ("CC(F)Cl", true),
        ("C[C@H](F)Cl", false),
        ("CC=CC", true),
        ("C/C=C/C", false),
        ("CC(C)C", false),
        ("CC1CCC(C(C)(C)[N+](C)(C)C)CC1", true),
        ("CCCCCCCC[N+]12CN3CN(CN(C3)C1)C2", true),
    ] {
        let result = hub_convert_to_mol2_with_report(smiles, "smi", &options).unwrap();
        assert_eq!(
            result.structures[0].rdkit_style_multiple_stereo_assignments,
            Some(multiple),
            "{smiles}"
        );
        assert_eq!(
            serde_json::to_value(&result).unwrap()["structures"][0]["rdkit_style_multiple_stereo_assignments"],
            serde_json::json!(multiple),
            "{smiles}"
        );
    }
}

#[test]
fn rdkit_style_ambiguity_is_null_when_the_model_cannot_sanitize() {
    let input = "[C]#[C]#[C]";
    let options = HubOptions::default();
    let result = hub_convert_to_mol2_with_report(input, "smi", &options).unwrap();
    assert!(
        result.structures[0]
            .rdkit_style_multiple_stereo_assignments
            .is_none()
    );
    assert!(serde_json::to_value(&result).unwrap()["structures"][0]
        ["rdkit_style_multiple_stereo_assignments"]
        .is_null());
    assert_eq!(
        result.text,
        hub_convert(input, "smi", "mol2", &options).unwrap()
    );
}

#[test]
fn mol2_report_flags_nonrepresentable_bond_types() {
    use chematic_core::{BondIdx, BondOrder};

    let options = HubOptions::default();
    let dative = hub_convert_to_mol2_with_report("[NH3]->[Cu+2]", "smi", &options).unwrap();
    assert_eq!(dative.structures[0].projected_dative_bonds, [0]);
    assert!(dative.structures[0].generic_mol2_bond_type_bonds.is_empty());
    assert_eq!(
        serde_json::to_value(&dative).unwrap()["structures"][0]["projected_dative_bonds"],
        serde_json::json!([0])
    );
    let parsed = chematic_mol::parse_mol2_record(&dative.text).unwrap();
    assert_eq!(parsed.molecule.bond(BondIdx(0)).order, BondOrder::Single);

    let quadruple = hub_convert_to_mol2_with_report("[C]$[C]", "smi", &options).unwrap();
    assert!(quadruple.structures[0].projected_dative_bonds.is_empty());
    assert_eq!(quadruple.structures[0].generic_mol2_bond_type_bonds, [0]);
    assert_eq!(
        serde_json::to_value(&quadruple).unwrap()["structures"][0]["generic_mol2_bond_type_bonds"],
        serde_json::json!([0])
    );
    let parsed = chematic_mol::parse_mol2_record(&quadruple.text).unwrap();
    assert_eq!(parsed.molecule.bond(BondIdx(0)).order, BondOrder::QueryAny);

    let query = hub_convert_to_mol2_with_report("[C]~[C]", "smi", &options).unwrap();
    assert_eq!(query.structures[0].generic_mol2_bond_type_bonds, [0]);

    let ordinary = hub_convert_to_mol2_with_report("C=C", "smi", &options).unwrap();
    assert!(ordinary.structures[0].projected_dative_bonds.is_empty());
    assert!(
        ordinary.structures[0]
            .generic_mol2_bond_type_bonds
            .is_empty()
    );
}
