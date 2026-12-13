"""A partial stereo result must not silently drop conformers."""
import importlib.util
from pathlib import Path
import sys

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
spec = importlib.util.spec_from_file_location('screen_alignment', ROOT / 'bench_3d_geometry_screen.py')
screen = importlib.util.module_from_spec(spec)
spec.loader.exec_module(screen)


def test_mismatched_stereo_count_fails(monkeypatch):
    monkeypatch.setattr(screen, 'stereo_violations_strict', lambda mol, conformers: [])
    with pytest.raises(ValueError):
        screen.geometry(None, [[[0.0, 0.0, 0.0]]])
