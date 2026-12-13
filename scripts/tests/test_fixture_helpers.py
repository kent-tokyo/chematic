"""Contracts shared by format fixture and RDKit oracle generators."""

import importlib
import json
from pathlib import Path
import subprocess
import sys

import pytest

from scripts.generators.fixture_helpers import load_corpus, oracle_main, rdkit_mol

ROOT = Path(__file__).resolve().parents[2]
SCRIPTS = [
    'gen_tdt_fixtures', 'gen_smiles_table_fixtures', 'gen_rdkit_mrv_oracle',
    'gen_rdkit_tdt_oracle', 'gen_rdkit_smiles_table_oracle',
]


def test_corpus_keeps_original_slicing_and_skips_blank_lines(tmp_path):
    path = tmp_path / 'corpus.smi'
    path.write_text(' C \n\nCC\n O \n')
    assert load_corpus(path) == ['C', 'CC', 'O']
    assert load_corpus(path, 0) == ['C', 'CC', 'O']
    assert load_corpus(path, 2) == ['C', 'CC']
    assert load_corpus(path, -1) == ['C', 'CC']


def test_rdkit_conversion_handles_exceptions():
    class Chem:
        @staticmethod
        def MolFromSmiles(value):
            if value == 'bad':
                raise ValueError('bad molecule')
            return value
    assert rdkit_mol('C', Chem) == 'C'
    assert rdkit_mol('bad', Chem) is None


def test_oracle_orders_scenarios_and_preserves_row_order(tmp_path, monkeypatch, capsys):
    manifest = tmp_path / 'manifest.json'
    manifest.write_text(json.dumps({'scenarios': {'z': [2, 1], 'a': [3]}}))
    output = tmp_path / 'rows.jsonl'
    monkeypatch.setattr(sys, 'argv', ['oracle', '--manifest', str(manifest), '--fixtures-dir', 'fixtures', '--out', str(output)])
    oracle_main('test', lambda name, rows, directory: [{'name': name, 'row': row, 'directory': directory} for row in rows], 'test-version')
    assert [json.loads(line) for line in output.read_text().splitlines()] == [
        {'name': 'a', 'row': 3, 'directory': 'fixtures'},
        {'name': 'z', 'row': 2, 'directory': 'fixtures'},
        {'name': 'z', 'row': 1, 'directory': 'fixtures'},
    ]
    assert f'total_rows=3 rdkit_version=test-version out={output}' in capsys.readouterr().out


@pytest.mark.parametrize('name', SCRIPTS)
def test_direct_and_package_invocation(tmp_path, name):
    pytest.importorskip('rdkit')
    script = ROOT / 'scripts' / 'generators' / f'{name}.py'
    result = subprocess.run([sys.executable, str(script), '--help'], cwd=tmp_path, text=True, capture_output=True)
    assert result.returncode == 0, result.stderr
    assert importlib.import_module(f'scripts.generators.{name}').main
