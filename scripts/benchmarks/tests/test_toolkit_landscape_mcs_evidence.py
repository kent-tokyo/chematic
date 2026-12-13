import importlib.util
import json
from pathlib import Path
from types import SimpleNamespace


path = Path(__file__).resolve().parents[1] / 'bench_toolkit_landscape.py'
spec = importlib.util.spec_from_file_location('toolkit_landscape_mcs_test', path)
module = importlib.util.module_from_spec(spec)
spec.loader.exec_module(module)


def test_mcs_cap_node_limit_and_typed_failure_are_recorded(tmp_path, monkeypatch):
    (tmp_path / 'corpus.smi').write_text('C\n')
    inputs = {'queries': [], 'mcs_pairs': [['C', 'CC'], ['N', 'NN']]}
    (tmp_path / 'inputs.json').write_text(json.dumps(inputs))
    observed = []

    class LimitError(ValueError):
        category = 'resource_limit'
        code = 'mcs_resource_limit'

    def mcs(first, second, limit):
        observed.append((first, second, limit))
        raise LimitError('node limit reached')

    adapter = {'version': 'test', 'parse': lambda value: value, 'mcs_aligned': mcs}
    monkeypatch.setitem(module.ADAPTERS, 'chematic', lambda: adapter)
    monkeypatch.setattr(module, 'OPS', module.OPS.copy())
    args = SimpleNamespace(out=str(tmp_path), toolkit='chematic', cap=1, budget=10,
                           only='mcs_aligned', mcs_max_nodes=123)
    module.run(args)
    result = json.loads((tmp_path / 'result-chematic.json').read_text())['ops']['mcs_aligned']
    assert observed == [('C', 'CC', 123)]
    assert result['truncated'] and result['max_search_nodes'] == 123
    assert result['pairs'][0]['inputs'] == ['C', 'CC']
    assert result['pairs'][0]['error_code'] == 'mcs_resource_limit'
    assert result['pairs'][0]['error_category'] == 'resource_limit'


def test_mcs_ordinary_lane_respects_smoke_cap(tmp_path, monkeypatch):
    (tmp_path / 'corpus.smi').write_text('C\n')
    (tmp_path / 'inputs.json').write_text(json.dumps({'queries': [], 'mcs_pairs': [['C', 'CC'], ['N', 'NN']]}))
    calls = []
    def mcs(first, second):
        calls.append((first, second))
        return 1
    monkeypatch.setitem(module.ADAPTERS, 'chematic', lambda: {'version': 'test', 'parse': lambda v: v, 'mcs': mcs})
    monkeypatch.setattr(module, 'OPS', module.OPS.copy())
    module.run(SimpleNamespace(out=str(tmp_path), toolkit='chematic', cap=1, budget=10,
                               only='mcs', mcs_max_nodes=None))
    result = json.loads((tmp_path / 'result-chematic.json').read_text())['ops']['mcs']
    assert calls == [('C', 'CC')]
    assert result['rows'] == 1 and result['truncated']
