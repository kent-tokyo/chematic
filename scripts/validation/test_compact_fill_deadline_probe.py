import importlib.util
import os
from pathlib import Path
import time

import pytest

spec = importlib.util.spec_from_file_location(
    'compact_fill_deadline_probe', Path(__file__).with_name('compact_fill_deadline_probe.py'))
probe = importlib.util.module_from_spec(spec)
spec.loader.exec_module(probe)


def test_frame_reader_accepts_complete_frame():
    read_fd, write_fd = os.pipe()
    with os.fdopen(read_fd, 'rb', buffering=0) as stream, os.fdopen(write_fd, 'wb', buffering=0) as writer:
        writer.write(b'{"value":1}\n')
        assert probe.read_line_until(stream, time.monotonic() + 1) == b'{"value":1}\n'


def test_partial_frame_times_out_and_eof_is_distinct():
    read_fd, write_fd = os.pipe()
    with os.fdopen(read_fd, 'rb', buffering=0) as stream, os.fdopen(write_fd, 'wb', buffering=0) as writer:
        writer.write(b'partial')
        with pytest.raises(TimeoutError):
            probe.read_line_until(stream, time.monotonic() + 0.02)
    read_fd, write_fd = os.pipe()
    os.close(write_fd)
    with os.fdopen(read_fd, 'rb', buffering=0) as stream:
        with pytest.raises(EOFError):
            probe.read_line_until(stream, time.monotonic() + 1)


def test_timed_out_worker_returns_no_partial_conformer():
    pytest.importorskip('chematic')
    pytest.importorskip('rdkit')
    result = probe.run_worker({'arm': 'fill', 'smiles': 'CCCCO', 'seed': 42}, 0.000001)
    assert result['outcome'] == 'timeout'
    assert 'conformers' not in result
