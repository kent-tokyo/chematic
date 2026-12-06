import importlib.util
import os
from pathlib import Path
import sys
import time

import pytest

directory = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(directory))
spec = importlib.util.spec_from_file_location('warm_deadline', directory / 'bench_3d_warm_deadline.py')
warm = importlib.util.module_from_spec(spec)
spec.loader.exec_module(warm)


def test_read_line_accepts_a_complete_frame():
    read_fd, write_fd = os.pipe()
    with os.fdopen(read_fd, 'rb', buffering=0) as stream, os.fdopen(write_fd, 'wb', buffering=0) as writer:
        writer.write(b'{"ok": true}\n')
        assert warm.read_line_until(stream, time.monotonic() + 1) == b'{"ok": true}\n'


def test_partial_frame_times_out():
    read_fd, write_fd = os.pipe()
    with os.fdopen(read_fd, 'rb', buffering=0) as stream, os.fdopen(write_fd, 'wb', buffering=0) as writer:
        writer.write(b'partial')
        with pytest.raises(TimeoutError):
            warm.read_line_until(stream, time.monotonic() + 0.02)


def test_closed_worker_is_not_a_timeout():
    read_fd, write_fd = os.pipe()
    os.close(write_fd)
    with os.fdopen(read_fd, 'rb', buffering=0) as stream:
        with pytest.raises(EOFError):
            warm.read_line_until(stream, time.monotonic() + 1)
