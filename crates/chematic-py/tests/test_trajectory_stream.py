"""TrajectoryReader: indexed and sequential reading from a path."""

import os

import numpy as np
import pytest

import chematic

FIX = os.path.join(os.path.dirname(__file__), "..", "..", "chematic-trajectory", "tests", "fixtures")


def frames(dynamics):
    return [{
        "positions": [[i * 1.5 + 0.37 * k, 0.25 * i, -1.0 + k] for i in range(12)],
        "velocities": [[0.5, -0.25, 1.0 + k]] * 12 if dynamics else None,
        "forces": [[10.0, -20.0, 0.5]] * 12 if dynamics else None,
        "cell": [[30.0, 0.0, 0.0], [0.0, 31.0, 0.0], [0.0, 0.0, 32.0]],
        "time_ps": 2.0 * k,
        "step": 1000 * k,
    } for k in range(4)]


def same(a, b):
    for key in ("positions", "velocities", "forces", "cell"):
        if b[key] is None:
            assert a[key] is None
        else:
            np.testing.assert_array_equal(a[key], np.asarray(b[key]))
    assert (a["time_ps"], a["step"]) == (b["time_ps"], b["step"])


def cases(tmp_path):
    out = []
    for fmt in ("xtc", "trr", "dcd"):
        path = tmp_path / f"t.{fmt}"
        path.write_bytes(chematic.write_trajectory(frames(fmt == "trr"), fmt))
        out.append((str(path), fmt))
    for name, fmt in (("mda-20.xtc", "xtc"), ("mda-3frames.trr", "trr"), ("mda-3frames.dcd", "dcd")):
        out.append((os.path.join(FIX, name), fmt))
    return out


def test_indexed_and_sequential_match_whole_file(tmp_path):
    for path, fmt in cases(tmp_path):
        with open(path, "rb") as fh:
            whole = chematic.read_trajectory(fh.read(), fmt)
        r = chematic.TrajectoryReader(path)
        assert r.format == fmt
        assert len(r) == len(whole)
        for i in range(len(whole)):
            same(r[i], whole[i])
        same(r[-1], whole[-1])
        for a, b in zip(r[1::2], whole[1::2]):
            same(a, b)
        seq = list(r)
        assert len(seq) == len(whole)
        for a, b in zip(seq, whole):
            same(a, b)
        assert r[0]["positions"].shape == (len(whole[0]["positions"]), 3)


def test_errors_and_context_manager(tmp_path):
    path = tmp_path / "t.xtc"
    path.write_bytes(chematic.write_trajectory(frames(False), "xtc"))
    with chematic.TrajectoryReader(path) as r:
        with pytest.raises(IndexError):
            r[4]
        with pytest.raises(TypeError):
            r["a"]
    assert len(r) == 4  # reopened after close
    with pytest.raises(ValueError):
        chematic.TrajectoryReader(tmp_path / "t.pdb")
    with pytest.raises(ValueError):
        chematic.TrajectoryReader(path, dcd_cell_angles="radians")
    for angles in ("cosines", "degrees", "charmm-matrix", "auto"):
        assert len(chematic.TrajectoryReader(path, dcd_cell_angles=angles)) == 4
    with pytest.raises(OSError):
        chematic.TrajectoryReader(tmp_path / "missing.xtc")
    bad = tmp_path / "bad.trr"
    bad.write_bytes(b"\x00" * 100)
    with pytest.raises(ValueError):
        len(chematic.TrajectoryReader(bad))
    with pytest.raises(ValueError):
        list(chematic.TrajectoryReader(bad))
    # Explicit format overrides the extension.
    alias = tmp_path / "data.bin"
    alias.write_bytes(path.read_bytes())
    assert len(chematic.TrajectoryReader(alias, "xtc")) == 4
