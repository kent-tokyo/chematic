"""Input, subprocess, coordinate and report contracts for the PDB benchmark."""
import importlib.util
import json
import os
from pathlib import Path
import subprocess
import sys
from unittest import mock

import pytest
from rdkit import Chem
from rdkit.Chem import AllChem

SCRIPT = Path(__file__).resolve().parents[1] / 'bench_3d_pdb_recent.py'
spec = importlib.util.spec_from_file_location('bench_3d_validity', SCRIPT)
bench = importlib.util.module_from_spec(spec)
spec.loader.exec_module(bench)


def valid():
    return {'embedded': [[[0., 0., 0.], [1., 0., 0.]]],
            'optimized': [[[0., 0., 0.], [1., 0., 0.]]],
            'status': [0], 'energy': [1.], 'embed_s': .1, 'opt_s': .2}


@pytest.mark.parametrize('value', ['', '0', '1/0', '-1/2', '2/2', 'a/2', '1/2/3'])
def test_invalid_shard(value):
    with pytest.raises(ValueError): bench.parse_shard(value)


def test_valid_shard():
    assert bench.parse_shard('1/3') == (1, 3)


@pytest.mark.parametrize('value', ['', 'rdkit-v3,', 'unknown', 'rdkit-v3,rdkit-v3'])
def test_invalid_arms(value):
    with pytest.raises(ValueError): bench.parse_arms(value)


def test_documented_postmin_arm_is_selectable():
    assert bench.parse_arms('rdkit-v3-postmin10') == ['rdkit-v3-postmin10']


@pytest.mark.parametrize('entries', [['bad'], ['missing=/bin/sh'], ['rdkit-v3='],
                                     ['rdkit-v3=/no/such/python'],
                                     ['rdkit-v3=/bin/sh', 'rdkit-v3=/bin/sh']])
def test_invalid_interpreters(entries):
    with pytest.raises(ValueError): bench.parse_interpreters(entries, ['rdkit-v3'])


def test_valid_worker_output_and_empty_failure():
    assert bench.validate_worker_result(valid(), 2) == valid()
    assert bench.validate_worker_result({'embedded': [], 'optimized': [], 'status': [], 'energy': [], 'embed_s': 0, 'opt_s': 0}, 2)['embedded'] == []


@pytest.mark.parametrize('change', [
    {'embedded': None}, {'optimized': []}, {'status': []}, {'energy': []},
    {'embed_s': -1.0}, {'opt_s': float('nan')}, {'status': [True]},
    {'energy': [float('inf')]}, {'embedded_available': 'false'},
    {'embedded': [[[0, 0, 0]]]}, {'optimized': [[[0, 0, 0], [1, 0]]]},
    {'optimized': [[[0, 0, 0], [1, float('nan'), 0]]]},
])
def test_malformed_worker_output(change):
    out = valid()
    out.update(change)
    with pytest.raises(ValueError): bench.validate_worker_result(out, 2)


def test_nonfinite_computed_score_rejected():
    with pytest.raises(ValueError): bench.validate_finite_scores({'a': [[0, float('inf')]]})


def test_worker_invalid_json_is_classified():
    result = subprocess.CompletedProcess([], 0, stdout='{', stderr='')
    with mock.patch.object(bench.subprocess, 'run', return_value=result):
        assert bench.run('chematic', {'smiles': 'CC', 'heavy_atoms': 2}, 1, 2)['outcome'] == 'invalid_worker_output'


def test_worker_timeout_is_classified():
    with mock.patch.object(bench.subprocess, 'run', side_effect=subprocess.TimeoutExpired('x', 2)):
        assert bench.run('chematic', {'smiles': 'CC', 'heavy_atoms': 2}, 1, 2)['outcome'] == 'timeout'


def test_worker_start_failure_is_classified():
    with mock.patch.object(bench.subprocess, 'run', side_effect=OSError('not executable')):
        assert bench.run('chematic', {'smiles': 'CC', 'heavy_atoms': 2}, 1, 2)['outcome'] == 'worker_start_error'


def test_input_output_alias_and_existing_output_are_protected(tmp_path):
    source = tmp_path / 'input.sdf'
    source.write_text('input')
    alias = tmp_path / 'hardlink'
    os.link(source, alias)
    for out in [source, alias]:
        with pytest.raises(ValueError, match='aliases'): bench.safe_output_path(out, source, True)
    existing = tmp_path / 'result.json'
    existing.write_text('old')
    with pytest.raises(ValueError, match='exists'): bench.safe_output_path(existing, source, False)
    bench.safe_output_path(existing, source, True)
    interpreter = tmp_path / 'python'
    interpreter.write_text('executable')
    with pytest.raises(ValueError, match='aliases'):
        bench.safe_output_path(interpreter, source, True, (interpreter,))


def test_empty_sdf_fails_without_creating_report(tmp_path):
    source = tmp_path / 'empty.sdf'
    source.write_text('')
    output = tmp_path / 'out.json'
    p = subprocess.run([sys.executable, str(SCRIPT), str(source), '--output', str(output),
                        '--arms', 'rdkit-v3'], capture_output=True, text=True)
    assert p.returncode != 0
    assert 'no records' in p.stderr
    assert not output.exists()


@pytest.mark.parametrize('args', [
    ['--confs', '0'], ['--jobs', '0'], ['--limit', '-1'],
    ['--timeout', 'nan'], ['--timeout', '0'], ['--seed', '-1'],
    ['--seed', '2147483647', '--confs', '2'], ['--shard', '2/2'],
    ['--arms', 'unsupported'], ['--arms', 'rdkit-v3,rdkit-v3'],
    ['--interp', 'rdkit-v3=/not/a/python', '--arms', 'rdkit-v3'],
])
def test_invalid_cli_config_fails_before_running_workers(tmp_path, args):
    source, output = tmp_path / 'input.sdf', tmp_path / 'out.json'
    source.write_text('bad\n$$$$\n')
    p = subprocess.run([sys.executable, str(SCRIPT), str(source), '--output', str(output), *args],
                       capture_output=True, text=True)
    assert p.returncode != 0
    assert not output.exists()


def test_atomic_report_keeps_previous_on_invalid_json(tmp_path):
    output = tmp_path / 'result.json'
    output.write_text('old')
    with pytest.raises(ValueError): bench.write_report_atomic(output, {'bad': float('nan')})
    assert output.read_text() == 'old'
    assert list(tmp_path.iterdir()) == [output]


def test_cli_reports_invalid_sdf_records_and_missing_smiles(tmp_path):
    source = tmp_path / 'molecules.sdf'
    writer = Chem.SDWriter(str(source))
    mol = Chem.AddHs(Chem.MolFromSmiles('CCO'))
    assert AllChem.EmbedMolecule(mol, randomSeed=42) == 0
    mol = Chem.RemoveHs(mol)
    mol.SetProp('_Name', 'ethanol')
    mol.SetProp('smiles', 'CCO')
    writer.write(mol)
    mol.ClearProp('smiles')
    writer.write(mol)
    writer.close()
    with source.open('a') as out: out.write('invalid record\n$$$$\n')
    output = tmp_path / 'result.json'
    p = subprocess.run([sys.executable, str(SCRIPT), str(source), '--output', str(output),
                        '--confs', '1', '--jobs', '1', '--arms', 'rdkit-v3'],
                       capture_output=True, text=True)
    assert p.returncode == 0, p.stderr
    report = json.loads(output.read_text())
    assert report['source_records'] == 3
    assert report['invalid_records'] == [2]
    assert report['rows'][0]['source_index'] == 0
    assert report['rows'][0]['arms']['rdkit-v3']['outcome'] == 'ok'
    assert report['rows'][1]['arms']['rdkit-v3']['outcome'] == 'missing_smiles'
    assert len(report['input_sha256']) == 64
