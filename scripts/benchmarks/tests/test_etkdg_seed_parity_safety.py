import gzip
import importlib.util
import json
import os
from pathlib import Path
import subprocess
import sys
from types import SimpleNamespace

import pytest

SCRIPT = Path(__file__).resolve().parents[1] / 'bench_etkdg_seed_parity.py'
spec = importlib.util.spec_from_file_location('seed_parity_safety', SCRIPT)
parity = importlib.util.module_from_spec(spec)
spec.loader.exec_module(parity)


def args(root, **overrides):
    values = dict(set='druglike', sample=1, limit=1, macro_dir=root / 'macro',
                  rdkit=str(root / 'rdkit'), output=None)
    values.update(overrides)
    return SimpleNamespace(**values)


@pytest.fixture
def fixture(tmp_path, monkeypatch):
    (tmp_path / 'rdkit').mkdir()
    (tmp_path / 'arm').mkdir()
    (tmp_path / 'macro').mkdir()
    corpus = tmp_path / 'validation/benchmark_corpora/rdkit-js-browser-10k-v1.smi'
    corpus.parent.mkdir(parents=True)
    corpus.write_text('C\nCC\n')
    index = tmp_path / 'macro/benchmark_index.csv'
    index.write_text('case_id,unprotonated_isomeric_smiles\na,C\nb,CC\n')
    split = tmp_path / 'validation/results/macrocycle-pdb-scaffold-split-2026-11-22.json.gz'
    split.parent.mkdir(parents=True)
    with gzip.open(split, 'wt') as f:
        json.dump({'rows': [{'name': 'a', 'split': 'holdout', 'scaffold_sha256': 'x'},
                            {'name': 'b', 'split': 'holdout', 'scaffold_sha256': 'y'}]}, f)
    monkeypatch.setattr(parity, 'REPO', tmp_path)
    return tmp_path


@pytest.mark.parametrize('specs', [[], ['no-equals'], ['=x'], ['bad/name=x'], ['x=']])
def test_malformed_or_absent_arms_are_rejected(specs):
    with pytest.raises(ValueError):
        parity.parse_arms(specs)


def test_arm_names_unique_and_paths_must_exist(fixture):
    arm = fixture / 'arm'
    assert parity.parse_arms([f'x={arm}']) == [('x', arm.resolve())]
    with pytest.raises(ValueError, match='duplicate'):
        parity.parse_arms([f'x={arm}', f'x={arm}'])
    with pytest.raises(ValueError, match='directory'):
        parity.parse_arms([f'x={arm}/missing'])


@pytest.mark.parametrize('sample', [0, -1, 3])
def test_sample_must_fit_corpus(fixture, sample):
    with pytest.raises(ValueError, match='sample'):
        parity.load_smiles(args(fixture, sample=sample))


def test_sampling_is_deterministic(fixture):
    a = args(fixture, sample=2)
    assert parity.load_smiles(a) == parity.load_smiles(a)
    assert set(parity.load_smiles(a)) == {'C', 'CC'}


@pytest.mark.parametrize('limit', [0, -1, 3])
def test_macro_limit_must_fit_holdout(fixture, limit):
    with pytest.raises(ValueError, match='limit'):
        parity.load_smiles(args(fixture, set='macro', limit=limit))


def test_macro_rejects_duplicate_ids_and_empty_smiles(fixture):
    index = fixture / 'macro/benchmark_index.csv'
    index.write_text('case_id,unprotonated_isomeric_smiles\na,C\na,CC\n')
    with pytest.raises(ValueError, match='duplicate'):
        parity.load_smiles(args(fixture, set='macro'))
    index.write_text('case_id,unprotonated_isomeric_smiles\na,\nb,\n')
    with pytest.raises(ValueError, match='empty SMILES'):
        parity.load_smiles(args(fixture, set='macro'))


def test_output_cannot_alias_inputs_or_package_directory(fixture):
    corpus = parity.input_paths(args(fixture))[0]
    alias = fixture / 'alias'
    os.link(corpus, alias)
    arms = [('x', (fixture / 'arm').resolve())]
    for output in [corpus, alias, fixture / 'arm/result.json', fixture / 'rdkit/result.json']:
        with pytest.raises(ValueError, match='output'):
            parity.validate_paths(args(fixture, output=output), arms)
    with pytest.raises(ValueError, match='rdkit'):
        parity.validate_paths(args(fixture, rdkit=str(fixture / 'missing')), arms)


def test_macro_output_cannot_alias_either_input(fixture):
    a = args(fixture, set='macro')
    for path in parity.input_paths(a):
        with pytest.raises(ValueError, match='output'):
            parity.validate_paths(args(fixture, set='macro', output=path), [])


@pytest.mark.parametrize('coords,count', [([], 0), ([[0, 0]], 1), ([[0, 0, 0]], 2),
                                           ([[True, 0, 0]], 1), ([[float('nan'), 0, 0]], 1),
                                           ([[float('inf'), 0, 0]], 1)])
def test_bad_reference_coordinates_rejected(coords, count):
    assert not parity.valid_reference_coordinates(coords, count)


def test_reference_coordinates_accept_valid_values():
    assert parity.valid_reference_coordinates([[1, -2.5, 0]], 1)


def test_atomic_write_preserves_existing_file_on_failure(fixture, monkeypatch):
    path = fixture / 'result.json'
    path.write_text('old')
    def fail(*args):
        raise OSError('failure')
    monkeypatch.setattr(parity.os, 'replace', fail)
    with pytest.raises(OSError):
        parity.atomic_write(path, 'new')
    assert path.read_text() == 'old'
    assert not list(fixture.glob('.chematic-parity-*'))


def test_atomic_write_replaces_complete_result(fixture):
    path = fixture / 'result.json'
    path.write_text('old')
    parity.atomic_write(path, '{"result":1}\n')
    assert json.loads(path.read_text()) == {'result': 1}


def evidence():
    ref = [{'index': 0, 'smiles': 'C', 'coords': [[0, 0, 0]]}]
    data = {'cases': [{'index': 0, 'smiles': 'C', 'status': 'matched', 'max_abs_delta_A': 0.0}],
            'matched': 1, 'errors': 0, 'status_counts': {'matched': 1}}
    return ref, data


@pytest.mark.parametrize('mutation', ['missing', 'identity', 'status', 'negative', 'nan', 'threshold', 'count', 'boolean'])
def test_arm_evidence_must_be_complete_and_consistent(mutation):
    ref, data = evidence()
    if mutation == 'missing': data['cases'] = []
    if mutation == 'identity': data['cases'][0]['index'] = True
    if mutation == 'status': data['cases'][0]['status'] = 'unknown'
    if mutation == 'negative': data['cases'][0]['max_abs_delta_A'] = -1
    if mutation == 'nan': data['cases'][0]['max_abs_delta_A'] = float('nan')
    if mutation == 'threshold': data['cases'][0]['max_abs_delta_A'] = 0.1
    if mutation == 'count': data['status_counts'] = {}
    if mutation == 'boolean': data['matched'] = True
    with pytest.raises(ValueError):
        parity.validate_arm_result(data, ref, 0.01)


def test_arm_evidence_accepts_valid_result():
    ref, data = evidence()
    assert parity.validate_arm_result(data, ref, 0.01) == data


def test_arm_must_import_from_requested_directory(fixture):
    other = fixture / 'other'
    other.mkdir()
    (other / 'chematic.py').write_text('__version__ = "fake"\n')
    ref = fixture / 'ref.json'
    ref.write_text('[]')
    env = dict(os.environ, PYTHONPATH=str(other))
    run = subprocess.run([sys.executable, '-c', parity.ARM_CODE, str(fixture / 'arm'), 'chematic', str(ref), '0.01'],
                         env=env, capture_output=True, text=True)
    assert run.returncode != 0
    assert 'outside requested' in run.stderr


def test_arm_reports_overflow_without_emitting_invalid_json(fixture):
    arm = fixture / 'arm'
    (arm / 'chematic.py').write_text('''
def from_smiles(s): return Mol()
class Mol:
    def add_hydrogens(self): return self
    def rdkit_embed(self, random_seed): return [[-1e308, 0, 0]]
''')
    ref = fixture / 'ref.json'
    ref.write_text(json.dumps([{'index': 0, 'smiles': 'C', 'coords': [[1e308, 0, 0]]}]))
    run = subprocess.run([sys.executable, '-c', parity.ARM_CODE, str(arm), 'chematic', str(ref), '0.01'],
                         capture_output=True, text=True, check=True)
    data = json.loads(run.stdout)
    assert data['cases'][0]['status'] == 'difference_overflow'
    assert data['status_counts'] == {'difference_overflow': 1}
    parity.validate_arm_result(data, json.loads(ref.read_text()), 0.01)


def test_arm_refuses_native_extension_outside_requested_directory(fixture):
    package = fixture / 'arm/chematic'
    package.mkdir()
    (package / '__init__.py').write_text('__version__ = "fake"\n')
    external = fixture / 'external.py'
    external.write_text('pass\n')
    try:
        (package / 'chematic.py').symlink_to(external)
    except OSError:
        pytest.skip('symlink creation is unavailable')
    ref = fixture / 'ref.json'
    ref.write_text('[]')
    run = subprocess.run([sys.executable, '-c', parity.ARM_CODE, str(fixture / 'arm'), 'chematic', str(ref), '0.01'],
                         capture_output=True, text=True)
    assert run.returncode != 0
    assert 'native extension' in run.stderr and 'outside requested' in run.stderr


def test_arm_provenance_detects_wrong_path_or_mutated_module(fixture):
    import hashlib
    module = fixture / 'arm/chematic.py'
    module.write_text('first')
    data = {'module_path': str(module), 'module_sha256': hashlib.sha256(module.read_bytes()).hexdigest(),
            'native_path': None, 'native_sha256': None, 'atom_order_verified': False}
    parity.validate_arm_provenance(data, fixture / 'arm')
    module.write_text('changed')
    with pytest.raises(ValueError, match='digest'):
        parity.validate_arm_provenance(data, fixture / 'arm')
    data['module_path'] = str(fixture / 'rdkit/other.py')
    with pytest.raises(ValueError, match='outside'):
        parity.validate_arm_provenance(data, fixture / 'arm')


def test_arm_provenance_rejects_unsubstantiated_atom_correspondence(fixture):
    with pytest.raises(ValueError, match='correspondence'):
        parity.validate_arm_provenance({'atom_order_verified': True}, fixture / 'arm')


def test_arm_timeout_does_not_replace_previous_output(fixture, monkeypatch):
    import types
    rdkit_dir = fixture / 'rdkit'
    for file in ['rdBase.so', 'chem.py', 'allchem.py']:
        (rdkit_dir / file).write_text('fake')
    rdkit = types.ModuleType('rdkit')
    rdkit.__path__ = [str(rdkit_dir)]
    chem = types.ModuleType('rdkit.Chem')
    chem.__path__ = [str(rdkit_dir)]
    chem.__file__ = str(rdkit_dir / 'chem.py')
    allchem = types.ModuleType('rdkit.Chem.AllChem')
    allchem.__file__ = str(rdkit_dir / 'allchem.py')
    rdbase = types.ModuleType('rdkit.rdBase')
    rdbase.__file__ = str(rdkit_dir / 'rdBase.so')
    rdbase.rdkitVersion = 'test'
    logger = types.SimpleNamespace(DisableLog=lambda _: None)
    positions = types.SimpleNamespace(tolist=lambda: [[0., 0., 0.]])
    mol = types.SimpleNamespace(GetConformer=lambda: types.SimpleNamespace(GetPositions=lambda: positions),
                                GetNumAtoms=lambda: 1)
    chem.MolFromSmiles = lambda _: mol
    chem.GetMolFrags = lambda _: [0]
    chem.AddHs = lambda _: mol
    allchem.ETKDGv3 = lambda: types.SimpleNamespace(randomSeed=None)
    allchem.EmbedMolecule = lambda *args: 0
    rdkit.Chem, rdkit.RDLogger, rdkit.rdBase = chem, logger, rdbase
    chem.AllChem = allchem
    for key, module in [('rdkit', rdkit), ('rdkit.Chem', chem), ('rdkit.Chem.AllChem', allchem)]:
        monkeypatch.setitem(sys.modules, key, module)
    def timeout(*args, **kwargs):
        raise subprocess.TimeoutExpired('arm', kwargs['timeout'])
    monkeypatch.setattr(parity.platform, 'platform', lambda: 'test-platform')
    monkeypatch.setattr(parity.subprocess, 'run', timeout)
    output = fixture / 'result.json'
    output.write_text('previous')
    monkeypatch.setattr(sys, 'path', list(sys.path))
    monkeypatch.setattr(sys, 'argv', [str(SCRIPT), '--rdkit', str(rdkit_dir), '--arm', f'x={fixture / "arm"}',
                                      '--sample', '1', '--output', str(output), '--arm-timeout', '0.01'])
    with pytest.raises(SystemExit) as error:
        parity.main()
    assert error.value.code == 2
    assert output.read_text() == 'previous'


def test_arm_result_rejects_noninteger_status_totals():
    ref, data = evidence()
    data['status_counts']['matched'] = True
    with pytest.raises(ValueError, match='totals'):
        parity.validate_arm_result(data, ref, 0.01)


def test_input_mutation_is_rejected_before_reference_generation(fixture, monkeypatch):
    corpus = parity.input_paths(args(fixture))[0]
    original_loader = parity.load_smiles
    def mutate(a):
        result = original_loader(a)
        corpus.write_text('changed\n')
        return result
    monkeypatch.setattr(parity, 'load_smiles', mutate)
    output = fixture / 'result.json'
    output.write_text('previous')
    monkeypatch.setattr(sys, 'argv', [str(SCRIPT), '--rdkit', str(fixture / 'rdkit'),
                                      '--arm', f'x={fixture / "arm"}', '--sample', '1', '--output', str(output)])
    with pytest.raises(SystemExit) as error:
        parity.main()
    assert error.value.code == 2
    assert output.read_text() == 'previous'


def test_huge_reference_coordinate_is_reported_invalid():
    assert not parity.valid_reference_coordinates([[10**1000, 0, 0]], 1)
    assert not parity.valid_reference_coordinates([[0, 0, 0]], True)
