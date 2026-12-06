import importlib.util
import json
from pathlib import Path
import subprocess
import sys

import pytest
from rdkit import Chem
from rdkit.Chem import AllChem

spec = importlib.util.spec_from_file_location(
    'pdb_bench', Path(__file__).resolve().parents[1] / 'bench_3d_pdb_recent.py'
)
bench = importlib.util.module_from_spec(spec)
spec.loader.exec_module(bench)


def test_postmin_ranking_and_duplicate_pruning_do_not_move_coordinates():
    mol = Chem.AddHs(Chem.MolFromSmiles('CCCCO'))
    params = AllChem.ETKDGv3()
    params.randomSeed = 42
    assert len(AllChem.EmbedMultipleConfs(mol, 3, params)) == 3
    mol = Chem.RemoveHs(mol)
    mol.AddConformer(Chem.Conformer(mol.GetConformer(0)), assignId=True)
    before = [mol.GetConformer(i).GetPositions().copy() for i in range(4)]
    # The duplicate of 0 has a lower energy, so 0 must be pruned.
    # The nonfinite candidate is excluded regardless of convergence.
    kept = bench.postmin_selection(mol, [0, 1, 0, 0], [5.0, -100.0, float('nan'), 1.0], threshold=0.1)
    assert kept == [3, 1]
    for i in range(4):
        assert mol.GetConformer(i).GetPositions() == pytest.approx(before[i])


def test_worker_uses_requested_seed():
    first = bench.worker('rdkit-v3', 'CCCCO', 3, seed=42)
    repeat = bench.worker('rdkit-v3', 'CCCCO', 3, seed=42)
    second = bench.worker('rdkit-v3', 'CCCCO', 3, seed=43)
    assert first['embedded'] == repeat['embedded']
    assert first['embedded'] != second['embedded']


def test_optimized_only_keeps_identical_selected_conformers():
    standard = bench.worker('rdkit-v3-postmin10', 'CCCCO', 8, seed=42)
    optimized = bench.worker('rdkit-v3-postmin10', 'CCCCO', 8, seed=42, optimized_only=True)
    assert optimized['optimized'] == standard['optimized']
    assert optimized['status'] == standard['status']
    assert optimized['energy'] == standard['energy']
    assert optimized['embedded_available'] is False


def test_compact_output_does_not_claim_preoptimization_coordinates():
    ref = Chem.AddHs(Chem.MolFromSmiles('CCO'))
    assert AllChem.EmbedMolecule(ref, randomSeed=42) == 0
    ref = Chem.RemoveHs(ref)
    coords = ref.GetConformer().GetPositions().tolist()
    out = {'embedded': [coords], 'optimized': [coords], 'embedded_available': False,
           'embed_s': 1, 'opt_s': 0, 'status': [0], 'energy': [0]}
    score = bench.score(ref, 'CCO', out)
    assert score['rms_embedded'] is None
    assert score['rms_optimized'][0] == pytest.approx(0, abs=1e-6)


def test_summary_rejects_mixed_seed_shards(tmp_path):
    inputs = []
    for seed in (42, 43):
        path = tmp_path / f'{seed}.json'
        path.write_text(json.dumps({'confs': 50, 'seed': seed, 'rows': []}))
        inputs.append(str(path))
    result = subprocess.run([
        sys.executable, str(Path(bench.__file__).with_name('summarize_3d_pdb_recent.py')),
        *inputs, '--json', str(tmp_path / 'out.json'), '--markdown', str(tmp_path / 'out.md')
    ], capture_output=True, text=True)
    assert result.returncode != 0
    assert 'same candidate count and seed' in result.stderr
