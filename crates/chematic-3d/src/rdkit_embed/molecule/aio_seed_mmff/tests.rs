use super::*;

#[test]
fn checked_seed_report_preserves_seed_order_and_ranks_only_converged() {
    let molecule = chematic_chem::add_hydrogens(&chematic_smiles::parse("C[C@H](F)CCO").unwrap());
    let options = RdkitEmbedOptions {
        use_small_ring_torsions: true,
        ..Default::default()
    };
    let seeds = [42, 43, 42];
    let report = etkdg_v4_aio_embed_seeds_mmff_checked(
        &molecule,
        &seeds,
        &options,
        AioGradientMode::RdkitCompatible,
        false,
        500,
        0,
    )
    .unwrap();
    assert_eq!(
        report
            .entries
            .iter()
            .map(|entry| entry.seed)
            .collect::<Vec<_>>(),
        seeds
    );
    let original = etkdg_v4_aio_embed_seeds(
        &molecule,
        &seeds,
        &options,
        AioGradientMode::RdkitCompatible,
        false,
    )
    .unwrap();
    let input: Vec<_> = original
        .iter()
        .map(|entry| entry.coordinates.clone().unwrap())
        .collect();
    let expected = optimize_embedded_checked_report(&molecule, input, 500, 0).unwrap();
    assert_eq!(expected.input_indices, vec![0, 1, 2]);
    for (entry, (conformer, outcome)) in report.entries.iter().zip(
        expected
            .diagnostics
            .conformers
            .iter()
            .zip(&expected.outcomes),
    ) {
        assert_eq!(entry.outcome, AioSeedMmffOutcome::Checked(*outcome));
        let result = entry.conformer.as_ref().unwrap();
        assert_eq!(
            (result.status, result.energy, &result.coords),
            (conformer.status, conformer.energy, &conformer.coords)
        );
    }
    let best = report
        .best_index
        .expect("at least one minimum should converge");
    let best_energy = report.entries[best]
        .conformer
        .as_ref()
        .unwrap()
        .energy
        .unwrap();
    assert_eq!(
        report.entries[best].outcome,
        AioSeedMmffOutcome::Checked(CheckedConformerOutcome::Converged)
    );
    for entry in &report.entries {
        if entry.outcome == AioSeedMmffOutcome::Checked(CheckedConformerOutcome::Converged) {
            assert!(best_energy <= entry.conformer.as_ref().unwrap().energy.unwrap());
        }
    }
    assert_eq!(
        report.entries[0].conformer.as_ref().unwrap().coords,
        report.entries[2].conformer.as_ref().unwrap().coords
    );
}

#[test]
fn unavailable_mmff_and_empty_inputs_never_produce_a_best_index() {
    let molecule = chematic_chem::add_hydrogens(&chematic_smiles::parse("CB(C)C").unwrap());
    let options = RdkitEmbedOptions::default();
    let report = etkdg_v4_aio_embed_seeds_mmff_checked(
        &molecule,
        &[42],
        &options,
        AioGradientMode::RdkitCompatible,
        false,
        100,
        0,
    )
    .unwrap();
    assert_eq!(report.entries.len(), 1);
    assert_eq!(
        report.entries[0].outcome,
        AioSeedMmffOutcome::Checked(CheckedConformerOutcome::MmffUnavailable)
    );
    assert!(
        report.entries[0]
            .conformer
            .as_ref()
            .unwrap()
            .energy
            .is_none()
    );
    assert!(report.best_index.is_none());
    let empty = etkdg_v4_aio_embed_seeds_mmff_checked(
        &molecule,
        &[],
        &options,
        AioGradientMode::RdkitCompatible,
        false,
        100,
        0,
    )
    .unwrap();
    assert!(empty.entries.is_empty() && empty.best_index.is_none());
    assert!(
        etkdg_v4_aio_embed_seeds_mmff_checked(
            &molecule,
            &[42, -1],
            &options,
            AioGradientMode::RdkitCompatible,
            false,
            100,
            0
        )
        .is_err()
    );
}

#[test]
fn checked_report_maps_past_rejected_stereo_inputs() {
    let molecule = chematic_chem::add_hydrogens(&chematic_smiles::parse("C[C@H](F)Cl").unwrap());
    let options = RdkitEmbedOptions::default();
    let valid = etkdg_v4_aio_embed_molecule(&molecule, &options, AioGradientMode::RdkitCompatible)
        .unwrap()
        .coordinates
        .unwrap();
    let mut inverted = valid.clone();
    for point in &mut inverted {
        point[0] = -point[0];
    }
    let mut inputs = vec![inverted.clone()];
    inputs.extend(vec![valid.clone(); 16]);
    inputs.push(inverted);
    inputs.push(valid);
    let result = optimize_embedded_checked_report(&molecule, inputs, 0, 0).unwrap();
    assert_eq!(
        result.input_indices,
        (1..=16).chain([18]).collect::<Vec<_>>()
    );
    assert_eq!(result.diagnostics.stereo_violated, Some(2));
    assert_eq!(result.outcomes.len(), 17);
}

#[test]
fn unavailable_mmff_report_maps_past_rejected_stereo_inputs() {
    let molecule = chematic_chem::add_hydrogens(&chematic_smiles::parse("C[C@H](F)B(C)C").unwrap());
    let options = RdkitEmbedOptions::default();
    let valid = etkdg_v4_aio_embed_molecule(&molecule, &options, AioGradientMode::RdkitCompatible)
        .unwrap()
        .coordinates
        .unwrap();
    let mut inverted = valid.clone();
    for point in &mut inverted {
        point[0] = -point[0];
    }
    let result = optimize_embedded_checked_report(&molecule, vec![inverted, valid], 0, 0).unwrap();
    assert_eq!(result.input_indices, vec![1]);
    assert_eq!(result.diagnostics.stereo_violated, Some(1));
    assert_eq!(
        result.outcomes,
        vec![CheckedConformerOutcome::MmffUnavailable]
    );
}

#[test]
fn ranking_excludes_unfinished_fallback_and_nonfinite_and_keeps_first_tie() {
    let entry = |outcome, energy| AioSeedMmffEntry {
        seed: 42,
        attempts: Vec::new(),
        outcome: AioSeedMmffOutcome::Checked(outcome),
        conformer: Some(CheckedConformer {
            coords: Vec::new(),
            status: 0,
            energy: Some(energy),
            force_field_error: None,
        }),
    };
    let values = vec![
        entry(CheckedConformerOutcome::NotConverged, -100.0),
        entry(CheckedConformerOutcome::EmbeddedRetained, -200.0),
        entry(CheckedConformerOutcome::Converged, f64::NAN),
        entry(CheckedConformerOutcome::Converged, 1.0),
        entry(CheckedConformerOutcome::Converged, 1.0),
    ];
    assert_eq!(best_index(&values), Some(3));
    assert_eq!(best_index(&values[..3]), None);
    assert_eq!(
        best_index(&[
            entry(CheckedConformerOutcome::Converged, 0.0),
            entry(CheckedConformerOutcome::Converged, -0.0),
        ]),
        Some(0)
    );
}

#[test]
fn checked_seed_api_rejects_enhanced_stereo_before_embedding() {
    let mut molecule =
        chematic_chem::add_hydrogens(&chematic_smiles::parse("C[C@H](F)Cl").unwrap());
    molecule.set_stereo_groups(vec![chematic_core::StereoGroup::new(
        chematic_core::StereoGroupKind::Or(1),
        vec![chematic_core::AtomIdx(1)],
    )]);
    let error = etkdg_v4_aio_embed_seeds_mmff_checked(
        &molecule,
        &[42],
        &RdkitEmbedOptions::default(),
        AioGradientMode::RdkitCompatible,
        false,
        200,
        0,
    )
    .unwrap_err();
    assert!(error.to_string().contains("enhanced stereo"));
}
