import importlib.util
from pathlib import Path
from types import SimpleNamespace

import pytest

path = Path(__file__).resolve().parents[1] / 'bench_mcs_node_budgets.py'
spec = importlib.util.spec_from_file_location('mcs_node_budget_bench', path)
module = importlib.util.module_from_spec(spec)
spec.loader.exec_module(module)


class InputError(ValueError):
    def __init__(self, code):
        self.code = code


def case():
    return {'pair_index': 6, 'molecules': [['id1', 'C'], ['id2', 'CC']]}


def test_resource_limit_timeout_and_success_are_distinct():
    def search(molecules, **kwargs):
        budget = kwargs['max_search_nodes']
        if budget == 1:
            raise InputError('mcs_resource_limit')
        return ('[#6]', budget == 2)
    fake = SimpleNamespace(from_smiles=lambda value: value, ChematicInputError=InputError,
                           find_mcs_smarts_checked=search)
    results = module.run_cases(fake, [case()], [1, 2, 3], 100,
                               lambda smiles, smarts, source: {'valid_query': True})
    assert [r['status'] for r in results] == ['resource_limit', 'timeout', 'completed']
    assert results[0]['smarts'] is None and 'verification' not in results[1]
    assert results[2]['verification']['valid_query']


def test_non_resource_errors_are_not_misreported():
    def search(*args, **kwargs):
        raise InputError('invalid_input')
    fake = SimpleNamespace(from_smiles=lambda value: value, ChematicInputError=InputError,
                           find_mcs_smarts_checked=search)
    with pytest.raises(InputError):
        module.run_cases(fake, [case()], [1], 100)


@pytest.mark.parametrize('budgets,timeout', [([], 100), ([0], 100), ([1, 1], 100), ([True], 100), ([1], 0)])
def test_invalid_budget_and_timeout_are_rejected(budgets, timeout):
    with pytest.raises(ValueError):
        module.run_cases(None, [case()], budgets, timeout)


def test_duplicate_ids_and_invalid_pairs_are_rejected():
    fake = SimpleNamespace(from_smiles=lambda value: value, ChematicInputError=InputError,
                           find_mcs_smarts_checked=lambda *a, **k: ('[#6]', False))
    with pytest.raises(ValueError, match='identifiers'):
        module.run_cases(fake, [case(), case()], [1], 100)
    with pytest.raises(ValueError, match='molecule pair'):
        module.run_cases(fake, [{'pair_index': 1, 'molecules': [['id', '']]}], [1], 100)


def test_input_output_alias_is_detected(tmp_path):
    first = tmp_path / 'fixture.json'
    first.write_text('fixture')
    second = tmp_path / 'alias.json'
    second.hardlink_to(first)
    assert module.same_file(first, second)


def test_repeated_budgets_rotate_and_report_percentiles():
    fake = SimpleNamespace(from_smiles=lambda value: value, ChematicInputError=InputError,
                           find_mcs_smarts_checked=lambda *a, **k: ('[#6]', False))
    rows = module.run_cases(fake, [case()], [1, 2, 3], 100, repeats=2)
    assert [r['node_budget'] for r in rows] == [1, 2, 3, 2, 3, 1]
    summary = module.summarize(rows)
    assert [entry['attempts'] for entry in summary] == [2, 2, 2]
    assert all(entry['status_counts']['completed'] == 2 for entry in summary)
    assert all(entry['identical_outcomes'] for entry in summary)
    with pytest.raises(ValueError):
        module.run_cases(fake, [case()], [1], 100, repeats=0)
