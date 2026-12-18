import chematic
import pytest


def test_high_symmetry_can_use_a_witness_without_aborting_batch():
    config = chematic.EnsembleV2Config(
        chematic.PipelineV2Config.safe(force_field='none', stereo_policy='verify_only',
            ring_torsion_policy='diagnostic_only', max_attempts=1),
        count=2, base_seed=42, rmsd_threshold=1e6,
    )
    inputs = ['CCO', 'CC(C)(C)c1cc(O)c(C(C)(C)C)cc1O', 'O']
    results = chematic.conformer_ensemble_smiles_batch_v2(inputs, config, threads=2)
    assert len(results) == 3
    assert results[0]['result']['conformers']
    assert results[1]['result']['conformers']
    assert len(results[1]['result']['conformers']) == 1
    assert results[2]['result']['conformers']


def test_explicit_streaming_budget_is_checked_and_used():
    per = chematic.PipelineV2Config.safe(force_field='none', stereo_policy='verify_only',
        ring_torsion_policy='diagnostic_only', max_attempts=1)
    config = chematic.EnsembleV2Config(per, count=2, base_seed=42, rmsd_threshold=0.5,
        max_symmetry_mappings=1, max_symmetry_visits=1)
    assert (config.max_symmetry_mappings, config.max_symmetry_visits) == (1, 1)
    out = chematic.conformer_ensemble_smiles_batch_v2(
        ['CCO', 'CC(C)(C)c1cc(O)c(C(C)(C)C)cc1O'], config, threads=2)
    assert out[0]['result']['conformers']
    assert 'symmetry-aware pruning exceeded' in out[1]['error']
    identity_config = chematic.EnsembleV2Config(per, count=2, base_seed=42, rmsd_threshold=1e6,
        max_symmetry_mappings=1, max_symmetry_visits=1)
    identity = chematic.conformer_ensemble_smiles_batch_v2(
        ['CC(C)(C)c1cc(O)c(C(C)(C)C)cc1O'], identity_config, threads=1)
    assert len(identity[0]['result']['conformers']) == 1
    with pytest.raises(ValueError, match='symmetry budget'):
        chematic.EnsembleV2Config(per, count=2, base_seed=42, max_symmetry_mappings=0)
    with pytest.raises(ValueError, match='symmetry budget'):
        chematic.EnsembleV2Config(per, count=2, base_seed=42, max_symmetry_visits=100_000_001)
