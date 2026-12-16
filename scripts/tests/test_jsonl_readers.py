"""Check shared JSONL readers and direct execution imports."""

import importlib.util
import json
from pathlib import Path
import subprocess
import sys

import pytest

from scripts.lib.jsonl_readers import read_jsonl_default, read_jsonl_default_lines, read_jsonl_utf8_lines, read_jsonl_utf8_text

ROOT = Path(__file__).resolve().parents[2]
SCRIPTS = [
    'scripts/generators/gen_pipeline_v2_vs_rdkit_report.py',
    'scripts/validation/smiles_table_io_parity.py',
    'scripts/validation/ecfp_rdkit_environment_parity.py',
    'scripts/validation/ecfp_rdkit_raw_identifier_parity.py',
    'scripts/validation/ecfp_rdkit_suppression_parity.py',
    'scripts/diagnostics/pipeline_v2_vs_rdkit_tfd_227.py',
    'scripts/validation/a6_platform_gate.py',
    'scripts/validation/summarize_public_package_3d.py',
]


@pytest.mark.parametrize('reader', [read_jsonl_default, read_jsonl_default_lines, read_jsonl_utf8_lines, read_jsonl_utf8_text])
def test_readers_preserve_rows_and_reject_invalid_json(tmp_path, reader):
    source = tmp_path / 'rows.jsonl'
    source.write_bytes(b'  {"x": 1}  \r\n \r\n[2, 3]\nnull\n')
    assert reader(source) == [{'x': 1}, [2, 3], None]
    source.write_text('{broken}\n', encoding='utf-8')
    with pytest.raises(json.JSONDecodeError):
        reader(source)
    with pytest.raises(FileNotFoundError):
        reader(tmp_path / 'missing')


def test_text_splitlines_preserves_unicode_separator_behavior(tmp_path):
    source = tmp_path / 'rows.jsonl'
    source.write_text('{}\u2028{}', encoding='utf-8')
    assert read_jsonl_utf8_text(source) == [{}, {}]
    with pytest.raises(json.JSONDecodeError):
        read_jsonl_utf8_lines(source)


@pytest.mark.parametrize('script', SCRIPTS)
def test_scripts_load_reader_from_outside_repository(tmp_path, script):
    if script.startswith('scripts/diagnostics/') and importlib.util.find_spec('rdkit') is None:
        pytest.skip('optional RDKit dependency is unavailable')
    source = tmp_path / 'rows.jsonl'
    source.write_text('{"id": 7}\n\n', encoding='utf-8')
    code = 'import runpy,sys; from pathlib import Path; m=runpy.run_path(sys.argv[1]); print(m["load_jsonl"](Path(sys.argv[2])))'
    result = subprocess.run([sys.executable, '-c', code, str(ROOT / script), str(source)], cwd=tmp_path, text=True, capture_output=True)
    assert result.returncode == 0, result.stderr
    assert result.stdout.strip() == "[{'id': 7}]"
