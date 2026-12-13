"""Evidence gates must retain their invalid/missing JSON diagnostics."""

import json

import pytest

from scripts.checks.evidence import check_reaction_smarts_contract_evidence as reaction
from scripts.checks.evidence import check_streaming_failure_taxonomy_evidence as streaming


def test_reaction_reports_missing_file(tmp_path, monkeypatch):
    monkeypatch.setattr(reaction, 'FIXTURE', tmp_path / 'missing.json')
    monkeypatch.setattr(reaction, 'REPORT', tmp_path / 'report.json')
    with pytest.raises(SystemExit, match='cannot read fixture or report'):
        reaction.main()


def test_reaction_reports_invalid_json(tmp_path, monkeypatch):
    fixture = tmp_path / 'fixture.json'
    fixture.write_text('{invalid', encoding='utf-8')
    monkeypatch.setattr(reaction, 'FIXTURE', fixture)
    with pytest.raises(SystemExit, match='cannot read fixture or report'):
        reaction.main()


def test_streaming_reports_missing_data(tmp_path, monkeypatch, capsys):
    monkeypatch.setattr(streaming, 'ROOT', tmp_path)
    monkeypatch.setattr(streaming, 'workspace_version', lambda _: '1.0')
    assert streaming.main() == 1
    assert 'cannot read report or corpus' in capsys.readouterr().err


def test_streaming_reports_invalid_json(tmp_path, monkeypatch, capsys):
    result_dir = tmp_path / 'validation' / 'results'
    result_dir.mkdir(parents=True)
    (result_dir / 'streaming-failure-taxonomy-v1.0.json').write_text('{bad', encoding='utf-8')
    monkeypatch.setattr(streaming, 'ROOT', tmp_path)
    monkeypatch.setattr(streaming, 'workspace_version', lambda _: '1.0')
    assert streaming.main() == 1
    assert 'cannot read report or corpus' in capsys.readouterr().err


def test_gate_uses_shared_reader_and_utf8(tmp_path):
    path = tmp_path / 'data.json'
    path.write_text('{"name": "化学"}', encoding='utf-8')
    assert reaction.read_json(path) == {'name': '化学'}
    assert streaming.read_json(path) == {'name': '化学'}
    path.write_text('{bad', encoding='utf-8')
    with pytest.raises(json.JSONDecodeError):
        reaction.read_json(path)


def test_reaction_accepts_checked_in_historical_evidence(monkeypatch):
    root = reaction.ROOT
    monkeypatch.setattr(reaction, 'FIXTURE', root / 'validation/cross_binding_contract.json')
    monkeypatch.setattr(reaction, 'REPORT', root / 'validation/results/reaction-smarts-bounded-contract-v1.0.10.json')
    monkeypatch.setattr(reaction, 'workspace_version', lambda _: '1.0.10')
    assert reaction.main() == 0
