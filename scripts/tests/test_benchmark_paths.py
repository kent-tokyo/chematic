"""Benchmark inputs must not alias outputs or change during sampling."""

import hashlib
import importlib
import importlib.util
import os
from pathlib import Path
import subprocess
import sys

import pytest

from scripts.benchmarks import path_utilities

ROOT = Path(__file__).resolve().parents[2]
SCRIPTS = [
    'bench_million_morgan', 'bench_million_tpsa', 'bench_million_smarts',
    'bench_python_index_snapshot', 'compare_published_wheels',
    'compare_etkdg_quality_runs', 'summarize_3d_pdb_recent',
]


def test_paths_alias_detects_missing_symlink_and_hard_link(tmp_path):
    source = tmp_path / 'input'
    source.write_bytes(b'abc')
    symbolic = tmp_path / 'symbolic'
    symbolic.symlink_to(source)
    hard = tmp_path / 'hard'
    os.link(source, hard)
    assert path_utilities.paths_alias(source, source)
    assert path_utilities.paths_alias(source, symbolic)
    assert path_utilities.paths_alias(source, hard)
    assert path_utilities.paths_alias(tmp_path / 'missing', tmp_path / '.' / 'missing')
    assert not path_utilities.paths_alias(source, tmp_path / 'missing')


def test_read_sample_hashes_whole_file_and_respects_line_endings(tmp_path):
    path = tmp_path / 'input'
    content = b' CCO extra\r\n\rN#N second\nC\r'
    path.write_bytes(content)
    rows, digest = path_utilities.read_sample(path, 2, 'input')
    assert rows == ['CCO', 'N#N']
    assert digest == hashlib.sha256(content).hexdigest()


def test_read_sample_rejects_changed_input(tmp_path, monkeypatch):
    path = tmp_path / 'input'
    path.write_text('CCO\n')
    real_fstat = os.fstat
    calls = 0

    def changed_fstat(fd):
        nonlocal calls
        calls += 1
        stat = real_fstat(fd)
        if calls == 2:
            class Changed:
                st_dev, st_ino, st_size = stat.st_dev, stat.st_ino, stat.st_size + 1
                st_mtime_ns, st_ctime_ns = stat.st_mtime_ns, stat.st_ctime_ns
            return Changed()
        return stat

    monkeypatch.setattr(path_utilities.os, 'fstat', changed_fstat)
    with pytest.raises(RuntimeError, match='corpus changed while reading'):
        path_utilities.read_sample(path, 1, 'corpus')


@pytest.mark.parametrize('name', SCRIPTS)
def test_standalone_script_help_and_package_import(tmp_path, name):
    if name == 'bench_python_index_snapshot' and importlib.util.find_spec('chematic') is None:
        pytest.skip('optional chematic dependency is unavailable')
    result = subprocess.run(
        [sys.executable, str(ROOT / 'scripts' / 'benchmarks' / f'{name}.py'), '--help'],
        cwd=tmp_path, text=True, capture_output=True,
    )
    assert result.returncode == 0, result.stderr
    assert importlib.import_module(f'scripts.benchmarks.{name}').paths_alias is path_utilities.paths_alias
