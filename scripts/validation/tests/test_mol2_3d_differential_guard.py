import hashlib
import importlib.util
import json
from pathlib import Path
import subprocess
import sys
from types import SimpleNamespace

import pytest
from rdkit import Chem

SCRIPT = Path(__file__).resolve().parents[1] / 'mol2_3d_full_differential.py'
spec = importlib.util.spec_from_file_location('mol2_3d_full_differential', SCRIPT)
bench = importlib.util.module_from_spec(spec)
spec.loader.exec_module(bench)


def test_corpus_rows_preserve_physical_lines_and_utf8():
    data = 'C name\r\n\r\nN 名前\nO\n'.encode()
    assert bench.corpus_rows(data, 2) == [(1, 'C'), (3, 'N')]
    with pytest.raises(ValueError): bench.corpus_rows(data, 4)
    with pytest.raises(UnicodeDecodeError): bench.corpus_rows(b'\xff', 1)


@pytest.mark.parametrize('row', [
    None, [], {}, {'i': True, 'result': 'exact'}, {'i': 1, 'result': 'exact'},
    {'i': 0, 'result': 'made_up'}, {'i': 0, 'result': 4},
    {'i': 0, 'result': 'exact', 'expected': '', 'actual': ''},
    {'i': 0, 'result': 'exact', 'expected': 'C', 'actual': 'N'},
    {'i': 0, 'result': 'different', 'expected': 'C', 'actual': 'C'},
    {'i': 0, 'result': 'exact', 'expected': 'C', 'actual': 'C', 'unexpected': 3},
    {'i': 0, 'result': 'identity_mismatch', 'error': None},
    {'i': 0, 'result': 'identity_mismatch', 'error': 'x' * (bench.MAX_MESSAGE + 1)},
])
def test_worker_protocol_rejects_bad_rows(row):
    with pytest.raises(ValueError): bench.validate_worker_row(row, 0)


def test_worker_protocol_accepts_consistent_rows():
    assert bench.validate_worker_row({'i': 0, 'result': 'exact', 'expected': 'C', 'actual': 'C'}, 0)['result'] == 'exact'
    assert bench.validate_worker_row({'i': 0, 'result': 'different', 'expected': 'C', 'actual': 'N'}, 0)['result'] == 'different'
    assert bench.validate_worker_row({'i': 0, 'result': 'readback_rejected', 'error': 'bad'}, 0)['result'] == 'readback_rejected'


def test_worker_distinguishes_input_output_and_checked_failures(monkeypatch):
    fake = SimpleNamespace(smiles_to_mol2_3d_checked=lambda *args, **kwargs: 'mol2')
    monkeypatch.setitem(sys.modules, 'chematic', fake)
    monkeypatch.setattr(Chem, 'MolFromSmiles', lambda value: None if value == 'bad' else 'input')
    monkeypatch.setattr(Chem, 'MolFromMol2Block', lambda value: None)
    assert bench.worker(3, 'bad', 42, 2)['result'] == 'rdkit_input_parse_failed'
    assert bench.worker(3, 'C', 42, 2)['result'] == 'rdkit_output_parse_failed'
    for text, kind in [('identity differs', 'identity_mismatch'), ('read-back failed', 'readback_rejected'), ('unsupported', 'embedding_or_input_rejected')]:
        def fail(*args, _text=text, **kwargs): raise ValueError(_text)
        fake.smiles_to_mol2_3d_checked = fail
        assert bench.worker(3, 'C', 42, 2)['result'] == kind


def test_worker_compares_isomeric_identity(monkeypatch):
    fake = SimpleNamespace(smiles_to_mol2_3d_checked=lambda *args, **kwargs: 'mol2')
    monkeypatch.setitem(sys.modules, 'chematic', fake)
    monkeypatch.setattr(Chem, 'MolFromSmiles', lambda value: 'left')
    monkeypatch.setattr(Chem, 'MolFromMol2Block', lambda value: 'right')
    monkeypatch.setattr(Chem, 'MolToSmiles', lambda mol, **kwargs: {'left': 'C@H', 'right': 'C@@H'}[mol])
    assert bench.worker(0, 'C', 42, 2)['result'] == 'different'


def test_worker_failures_timeouts_and_invalid_protocol_are_accounted(monkeypatch):
    def raise_timeout(*args, **kwargs): raise subprocess.TimeoutExpired('worker', 1)
    monkeypatch.setattr(bench.subprocess, 'run', raise_timeout)
    assert bench.run_one(0, 'C', 1, 1, 1)['result'] == 'timeout'
    def raise_os(*args, **kwargs): raise OSError('failed')
    monkeypatch.setattr(bench.subprocess, 'run', raise_os)
    assert bench.run_one(0, 'C', 1, 1, 1)['result'] == 'worker_start_failed'
    monkeypatch.setattr(bench.subprocess, 'run', lambda *args, **kwargs: SimpleNamespace(returncode=5, stderr='x' * 6000, stdout=''))
    row = bench.run_one(0, 'C', 1, 1, 1)
    assert row['result'] == 'worker_error' and row['returncode'] == 5 and len(row['error']) == bench.MAX_MESSAGE
    for stdout in ['{', json.dumps({'i': 5, 'result': 'timeout'}), 'x' * 1_000_001]:
        monkeypatch.setattr(bench.subprocess, 'run', lambda *args, _stdout=stdout, **kwargs: SimpleNamespace(returncode=0, stderr='', stdout=_stdout))
        assert bench.run_one(0, 'C', 1, 1, 1)['result'] == 'worker_protocol_error'
    monkeypatch.setattr(bench.subprocess, 'run', lambda *args, **kwargs: SimpleNamespace(returncode=0, stderr='', stdout=json.dumps({'i': 0, 'result': 'exact', 'expected': 'C', 'actual': 'C'})))
    row = bench.run_one(0, 'C', 1, 1, 1)
    assert row['result'] == 'exact' and row['elapsed_ns'] >= 0


def test_atomic_write_and_alias_protection(tmp_path):
    corpus = tmp_path / 'corpus'; corpus.write_text('initial')
    link = tmp_path / 'link'; link.hardlink_to(corpus)
    assert bench.paths_alias(corpus, link)
    assert not bench.paths_alias(corpus, tmp_path / 'missing')
    dest = tmp_path / 'result.json'
    bench.write_report(dest, {'x': 1}, overwrite=False)
    with pytest.raises(FileExistsError): bench.write_report(dest, {'x': 2}, overwrite=False)
    assert json.loads(dest.read_text()) == {'x': 1}
    bench.write_report(dest, {'x': 2}, overwrite=True)
    assert json.loads(dest.read_text()) == {'x': 2}
    with pytest.raises(ValueError): bench.write_report(dest, {'x': float('nan')}, overwrite=True)
    assert json.loads(dest.read_text()) == {'x': 2}
    assert not list(tmp_path.glob('.mol2-evidence-*'))


@pytest.mark.parametrize('extra', [
    ['--count', '0'], ['--timeout', 'nan'], ['--timeout', 'inf'], ['--timeout', '0'],
    ['--seed', '-1'], ['--seed', str(2**31)], ['--seed', str(2**30), '--max-seeds', '2'],
    ['--max-seeds', '0'], ['--max-seeds', '17'], ['--corpus-sha256', 'not-a-hash'],
])
def test_invalid_cli_never_writes_output(tmp_path, extra):
    corpus = tmp_path / 'input'; corpus.write_text('C\n')
    output = tmp_path / 'output'
    result = subprocess.run([sys.executable, str(SCRIPT), str(corpus), str(output), *extra], capture_output=True)
    assert result.returncode != 0
    assert not output.exists()


def test_cli_rejects_corpus_alias_without_truncating(tmp_path):
    corpus = tmp_path / 'input'; corpus.write_text('C\n')
    alias = tmp_path / 'alias'; alias.hardlink_to(corpus)
    result = subprocess.run([sys.executable, str(SCRIPT), str(corpus), str(alias), '--count', '1', '--overwrite'], capture_output=True)
    assert result.returncode != 0
    assert corpus.read_text() == 'C\n'


def test_actual_small_corpus_records_versions_and_all_rows(tmp_path):
    corpus = tmp_path / 'input'; corpus.write_text('C\n\nN\n')
    digest = hashlib.sha256(corpus.read_bytes()).hexdigest()
    output = tmp_path / 'result.json'
    result = subprocess.run([sys.executable, str(SCRIPT), str(corpus), str(output), '--count', '2', '--corpus-sha256', digest, '--timeout', '20'], capture_output=True, text=True, timeout=45)
    assert result.returncode == 0, result.stderr
    report = json.loads(output.read_text())
    assert report['schema'] == 'mol2-3d-differential/2'
    assert report['requested'] == 2
    assert report['corpus_sha256'] == digest
    assert report['chematic'] and report['rdkit']
    assert [row['source_line'] for row in report['rows']] == [1, 3]
    assert sum(report['counts'].values()) == 2
