"""Ensure embedding probes retain exact-byte file fingerprints."""

import hashlib
import importlib.util
from pathlib import Path
import subprocess
import sys

import pytest

ROOT = Path(__file__).resolve().parents[2]
SCRIPTS = [
    ('plain_etdg_stereo_seeds', 'digest'),
    ('etkdg_adaptive_stereo_safe_probe', 'sha256'),
    ('etkdg_torsion_search_probe', 'sha256'),
    ('etkdg_quality_followup_probe', 'sha256'),
    ('flexible_profile_development', 'digest'),
    ('timed_preview_development', 'digest'),
    ('timed_partial_development', 'digest'),
    ('preview_geometry_development', 'digest'),
    ('prepared_embedding_development', 'digest'),
    ('partial_checkpoint_equivalence', 'digest'),
]


@pytest.mark.parametrize('name,function', SCRIPTS)
def test_probe_hashes_file_from_another_directory(tmp_path, name, function):
    for dependency in ('chematic', 'rdkit'):
        if importlib.util.find_spec(dependency) is None:
            pytest.skip(f'optional dependency {dependency} is unavailable')
    script = ROOT / 'scripts' / 'benchmarks' / f'{name}.py'
    source = tmp_path / 'input.bin'
    contents = b'\x00\xff\r\nexample\n'
    source.write_bytes(contents)
    code = (
        'import runpy,sys; from pathlib import Path; '
        'sys.path.insert(0, str(Path(sys.argv[1]).parent)); '
        'module=runpy.run_path(sys.argv[1]); '
        'print(module[sys.argv[2]](Path(sys.argv[3])))'
    )
    result = subprocess.run([sys.executable, '-c', code, str(script), function, str(source)], cwd=tmp_path, text=True, capture_output=True)
    assert result.returncode == 0, result.stderr
    assert result.stdout.strip() == hashlib.sha256(contents).hexdigest()


def test_shared_file_digest_preserves_missing_file_error(tmp_path):
    from scripts.lib.evidence_io import sha256_file

    with pytest.raises(FileNotFoundError):
        sha256_file(tmp_path / 'missing')
