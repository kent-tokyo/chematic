import copy
import importlib.util
import math
from pathlib import Path
import sys
from types import SimpleNamespace

import pytest

SCRIPT = Path(__file__).resolve().parents[1] / 'rdkit_3d_platform_parity.py'
spec = importlib.util.spec_from_file_location('platform_parity_guards', SCRIPT)
parity = importlib.util.module_from_spec(spec)
spec.loader.exec_module(parity)


@pytest.mark.parametrize('a,b,kw', [
    ([], [], {}), ([[1, 2, 3]], [], {}), ([[1, 2]], [[1, 2, 3]], {'columns': 3}),
    ([[1, 2, 3]], [[1, 2]], {'columns': 3}), ([[1, 2, 3]], [[1, 2, 3]], {'rows': 2}),
    ([[1, 2, 3], [1]], [[1, 2, 3], [1]], {}), ([[math.nan, 0, 0]], [[0, 0, 0]], {}),
    ([[0, math.inf, 0]], [[0, 0, 0]], {}), ([[True, 0, 0]], [[1, 0, 0]], {}),
    ([['1', 0, 0]], [[1, 0, 0]], {}), ([[1e308, 0, 0]], [[-1e308, 0, 0]], {}),
    ([1], [1], {}), ([[]], [[]], {}),
])
def test_invalid_matrices_rejected(a, b, kw):
    with pytest.raises(ValueError):
        parity.max_delta(a, b, **kw)


def test_valid_matrices_and_source_indices():
    assert parity.max_delta([[1, 2, 3]], [[1, 2, 4]], columns=3) == 1
    assert parity.max_delta([[0, 1], [1, 0]], [[0, 1], [1, 0]], columns=2) == 0
    lines = ['A', 'B', 'C', 'D', 'E']
    sampled = parity.sampled_rows(lines, 4)
    assert len(sampled) == 4
    assert all(lines[index] == value for index, value in sampled)
    assert sampled == parity.sampled_rows(lines, 4)


def test_required_lane_must_have_results_and_energy_values():
    lane = {'etkdg': {'compared': 0, 'matched': 0, 'numeric_compared': 0},
            'mmff_energy': {'compared': 1, 'matched': 1, 'numeric_compared': 0}}
    assert parity.invalid_required_lanes(lane, ['etkdg', 'mmff_energy']) == ['etkdg', 'mmff_energy']
    lane['mmff_energy']['numeric_compared'] = 1
    assert parity.invalid_required_lanes(lane, ['mmff_energy']) == []
    lane['mmff_energy']['matched'] = 0
    assert parity.invalid_required_lanes(lane, ['mmff_energy']) == ['mmff_energy']


def test_output_alias_detection(tmp_path):
    file = tmp_path / 'input'; file.write_text('test')
    link = tmp_path / 'link'; link.hardlink_to(file)
    assert parity.paths_alias(file, link)
    assert not parity.paths_alias(file, tmp_path / 'other')


class FakeMol:
    def __init__(self, *, bounds=None, coords=None, energy=1.0, optimization=None):
        self.bounds = [[0.0]] if bounds is None else bounds
        self.coords = [[0.0, 0.0, 0.0]] if coords is None else coords
        self.energy = energy
        self.optimization = optimization if optimization is not None else (0, 1.0, [[0.0, 0.0, 0.0]])
    def add_hydrogens(self): return self
    def rdkit_bounds_matrix(self): return self.bounds
    def rdkit_embed(self, **kwargs): return self.coords
    def rdkit_mmff_energy(self, coords):
        if isinstance(self.energy, Exception): raise self.energy
        return self.energy
    def rdkit_mmff_optimize(self, *args, **kwargs):
        if isinstance(self.optimization, Exception): raise self.optimization
        return self.optimization


def run_fake(monkeypatch, mol, row=None):
    module = SimpleNamespace(from_smiles=lambda _: mol, __version__='test', __file__='test')
    monkeypatch.setitem(sys.modules, 'chematic', module)
    row = row or {'index': 5, 'smiles': 'C', 'bounds': [[0.0]], 'coords': [[0., 0., 0.]],
                  'mmff': {'energy': 1., 'status': 0, 'opt_energy': 1., 'opt_coords': [[0., 0., 0.]]}}
    args = SimpleNamespace(keep=20, tol=.01, opt_tol=.01, max_iters=200)
    return parity.compare_chematic([row], args)[0]


def test_wrong_bounds_and_short_coordinates_fail(monkeypatch):
    lanes = run_fake(monkeypatch, FakeMol(bounds=[[]], coords=[[0., 0.]]))
    assert lanes['bounds']['matched'] == 0
    assert lanes['etkdg']['matched'] == 0
    assert lanes['mmff_energy']['matched'] == 1


@pytest.mark.parametrize('value', [math.nan, math.inf, -math.inf])
def test_nonfinite_energy_is_mismatch(monkeypatch, value):
    lanes = run_fake(monkeypatch, FakeMol(energy=value))
    assert lanes['mmff_energy']['matched'] == 0
    assert lanes['mmff_energy']['numeric_compared'] == 0
    assert math.isfinite(lanes['mmff_energy']['max_delta'])


def test_boolean_status_and_short_optimization_are_mismatches(monkeypatch):
    lanes = run_fake(monkeypatch, FakeMol(optimization=(False, 1.0, [[0., 0., 0.]])))
    assert lanes['mmff_optimize']['matched'] == 0
    lanes = run_fake(monkeypatch, FakeMol(optimization=(0, 1.0, [[]])))
    assert lanes['mmff_optimize']['matched'] == 0


def test_invalid_reference_never_counts_as_matching_refusal(monkeypatch):
    row = {'index': 5, 'smiles': 'C', 'bounds': [[0.]], 'coords': [[math.nan, 0., 0.]], 'mmff': None}
    lanes = run_fake(monkeypatch, FakeMol(energy=ValueError('unsupported')), row)
    assert all(lane['compared'] == 1 and lane['matched'] == 0 for lane in lanes.values())


def test_unexpected_energy_error_recorded(monkeypatch):
    lanes = run_fake(monkeypatch, FakeMol(energy=RuntimeError('broken')))
    assert lanes['mmff_energy']['compared'] == 1
    assert lanes['mmff_energy']['matched'] == 0
