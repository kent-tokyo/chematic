use chematic_mol::{
    HubCheckOptions, HubCheckPolicy, HubCheckSpec, HubOptions, hub_convert_checked,
    hub_convert_checked_with_input_stereo,
};

fn check(input: &str, policy: HubCheckPolicy) -> chematic_mol::HubCheckedConversion {
    hub_convert_checked_with_input_stereo(
        input.as_bytes(),
        "mol",
        "smi",
        &HubOptions::default(),
        HubCheckSpec::from(HubCheckOptions::from(policy)),
    )
    .unwrap()
}

#[test]
fn rejects_ambiguous_source_wedges_without_guessing_configuration() {
    for input in [
        include_str!("fixtures/cipvs-3d-alkene/VS254-orig.2d.mol"),
        include_str!("fixtures/cipvs-3d-alkene/VS254-perm.2d.mol"),
    ] {
        let legacy = hub_convert_checked(
            input.as_bytes(),
            "mol",
            "smi",
            &HubOptions::default(),
            HubCheckPolicy::ReportOnly,
        )
        .unwrap();
        assert_eq!(legacy.accepted, 1);
        for policy in [HubCheckPolicy::Strict, HubCheckPolicy::AllowLoss] {
            let checked = check(input, policy);
            assert_eq!((checked.accepted, checked.rejected), (0, 1));
            assert!(checked.accepted_output().is_empty());
            let aspect = checked.records[0]
                .diff
                .as_ref()
                .unwrap()
                .aspects
                .iter()
                .find(|a| a.aspect == "tetrahedral_stereo")
                .unwrap();
            assert!(aspect.status >= chematic_mol::chem_diff::DiffStatus::Unverified);
            assert!(aspect.detail.contains("DegenerateGeometry"));
            assert_eq!(aspect.source_atoms.len(), 2);
        }
        let report = check(input, HubCheckPolicy::ReportOnly);
        assert_eq!((report.accepted, report.rejected), (1, 0));
        assert!(!report.records[0].diff.as_ref().unwrap().same);
    }
}

#[test]
fn checks_each_record_and_refuses_unsupported_input_formats() {
    let clear = include_str!("fixtures/cipvs-3d-alkene/VS229-orig.2d.mol");
    let ambiguous = include_str!("fixtures/cipvs-3d-alkene/VS254-orig.2d.mol");
    let input = format!("{clear}\n$$$$\n{ambiguous}\n$$$$\n");
    let result = check(&input, HubCheckPolicy::Strict);
    assert_eq!(result.records.len(), 2);
    assert_eq!(
        result.records[0].accepted,
        hub_convert_checked(
            clear.as_bytes(),
            "mol",
            "smi",
            &HubOptions::default(),
            HubCheckPolicy::Strict
        )
        .unwrap()
        .records[0]
            .accepted
    );
    assert!(!result.records[1].accepted);
    let three_d = include_str!("fixtures/cipvs-3d-alkene/VS254-orig.3d.mol");
    let error = hub_convert_checked_with_input_stereo(
        three_d.as_bytes(),
        "mol",
        "smi",
        &HubOptions::default(),
        HubCheckOptions::from(HubCheckPolicy::Strict).into(),
    )
    .unwrap_err();
    assert!(error.to_string().contains("supports 2D only"));
    assert!(
        hub_convert_checked_with_input_stereo(
            b"CCO\n",
            "smi",
            "sdf",
            &HubOptions::default(),
            HubCheckOptions::from(HubCheckPolicy::Strict).into()
        )
        .is_err()
    );
}

#[test]
fn rejects_ambiguous_double_bond_geometry() {
    use chematic_core::{Atom, BondOrder, Element, MoleculeBuilder};
    let mut builder = MoleculeBuilder::new();
    let atoms: Vec<_> = (0..4)
        .map(|_| builder.add_atom(Atom::new(Element::C)))
        .collect();
    builder
        .add_bond(atoms[0], atoms[1], BondOrder::Single)
        .unwrap();
    builder
        .add_bond(atoms[1], atoms[2], BondOrder::Double)
        .unwrap();
    builder
        .add_bond(atoms[2], atoms[3], BondOrder::Single)
        .unwrap();
    let block = chematic_mol::write_mol_with_coords(
        &builder.build(),
        &chematic_mol::MolMetadata::default(),
        &[(-1.0, 0.0), (0.0, 0.0), (1.5, 0.0), (2.366, 0.5)],
    );
    let result = check(&block, HubCheckPolicy::Strict);
    assert_eq!((result.accepted, result.rejected), (0, 1));
    let aspect = result.records[0]
        .diff
        .as_ref()
        .unwrap()
        .aspects
        .iter()
        .find(|aspect| aspect.aspect == "double_bond_stereo")
        .unwrap();
    assert!(aspect.status >= chematic_mol::chem_diff::DiffStatus::Unverified);
    assert!(aspect.detail.contains("DegenerateGeometry"));
}
