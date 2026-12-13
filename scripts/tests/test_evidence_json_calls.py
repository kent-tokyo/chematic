"""Keep evidence reader imports and error diagnostics consistent."""

from importlib import import_module
import json
from pathlib import Path
import subprocess
import sys

import pytest

from scripts.lib.evidence_io import read_json

ROOT = Path(__file__).resolve().parents[2]
MODULES = [
    'scripts.checks.check_release_metadata',
    'scripts.checks.check_streaming_parser_entry_evidence',
    'scripts.checks.check_streaming_format_limits',
    'scripts.checks.evidence.check_mmff94_current_energy_evidence',
    'scripts.checks.evidence.check_streaming_safety_evidence',
]


@pytest.mark.parametrize('name', MODULES)
def test_evidence_modules_share_utf8_reader(name, tmp_path, monkeypatch):
    monkeypatch.syspath_prepend(str(ROOT / 'scripts/checks'))
    module = import_module(name)
    assert module.read_json is read_json
    source = tmp_path / 'report.json'
    source.write_text('{"name": "化学"}', encoding='utf-8')
    assert module.read_json(source) == {'name': '化学'}
    source.write_text('{invalid', encoding='utf-8')
    with pytest.raises(json.JSONDecodeError):
        module.read_json(source)
    with pytest.raises(FileNotFoundError):
        module.read_json(tmp_path / 'missing')


def test_release_gate_reports_invalid_metadata(tmp_path, monkeypatch, capsys):
    module = import_module(MODULES[0])
    directory = tmp_path / 'release-metadata'
    directory.mkdir()
    (directory / 'v1.0.json').write_text('{bad', encoding='utf-8')
    monkeypatch.setattr(module, 'ROOT', tmp_path)
    monkeypatch.setattr(module, 'workspace_version', lambda: '1.0')
    assert module.main() == 1
    assert 'release metadata read failure' in capsys.readouterr().err


def test_mmff_gate_reports_invalid_summary(tmp_path, monkeypatch, capsys):
    module = import_module(MODULES[3])
    path = tmp_path / 'summary.json'
    path.write_text('{bad', encoding='utf-8')
    monkeypatch.setattr(module, 'SUMMARY', path)
    assert module.main() == 1
    assert 'MMFF94 current-energy evidence invalid' in capsys.readouterr().err


def test_mmff_gate_runs_from_outside_repository(tmp_path):
    script = ROOT / 'scripts/checks/evidence/check_mmff94_current_energy_evidence.py'
    result = subprocess.run([sys.executable, str(script)], cwd=tmp_path, text=True, capture_output=True)
    assert result.returncode == 0, result.stderr
    assert 'MMFF94 current-energy evidence OK' in result.stdout
