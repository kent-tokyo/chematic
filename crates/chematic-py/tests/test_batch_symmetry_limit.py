import chematic


def test_high_symmetry_fails_per_molecule_without_aborting_batch():
    config = chematic.EnsembleV2Config(
        chematic.PipelineV2Config.safe(force_field='none', stereo_policy='verify_only',
            ring_torsion_policy='diagnostic_only', max_attempts=1),
        count=2, base_seed=42, rmsd_threshold=0.5,
    )
    inputs = ['CCO', 'CC(C)(C)c1cc(O)c(C(C)(C)C)cc1O', 'O']
    results = chematic.conformer_ensemble_smiles_batch_v2(inputs, config, threads=2)
    assert len(results) == 3
    assert results[0]['result']['conformers']
    assert results[1]['stage'] == 'configuration'
    assert 'symmetry-aware pruning exceeded' in results[1]['error']
    assert results[2]['result']['conformers']
