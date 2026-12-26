"""chematic.ase_io: array frames for extxyz, ASE .traj and POSCAR."""

import base64
import zlib

import numpy as np
import pytest

from chematic import ase_io

# Two frames written by ASE 3.x `ase.io.write("fx.traj", images)`.
ASE_TRAJ = (
    "eNrtVEtOwzAQLVRIHMMy2zZy2iSN2FRdwAWAVRIhN3Wq0MSuHIdSVbkPp+AMHAGJC7BkyThJC0IV0I9gwyw8mZnnmT"
    "fWU9pIROgqSQcXZ+1LSW9YqIScI9RsVHZY++lR5V/r+Lj2B5/81/bU37S+vv9jf1f/XDdc4Fsms1hwfIrMFsI0Y9fv"
    "Gdw1usQgGArTYQgJT8mctVB1RjTJWAA1nqdDuGMAYIH5iEpJ5xrsdXU15sqxoIXtBAWEoeCZkhSymZ7gLXzMacp8CH"
    "x8Ht8NlEgzH/A+nsyoHGe6AqCYj+KQlZFHgqIISlYiixVwXTe7hcrxUSJoRcAlFQGWJCXCNkgLkfoAqGfqb/tDgqwQ"
    "DiR0N0XH3+1p2p1qDk3CPKGgp/oCbKk3zvmEixkv6VMJSQVvpxH6EuNMjnXTdkkGR0LC0j/ZzuzB+xYlj0hUeDhJUZ"
    "xo249eX/rb6XWJ294/rPS6uxB7lvXHSuw57q9I0bXIPqTY2VCKrmOtkaKppbj8f943G/+2B3sDK7M1LQ=="
)


def frame(energy=-1.5):
    return ase_io.Frame(
        [8, 1, 1],
        [[0, 0, 0], [0.96, 0, 0], [-0.24, 0.93, 0]],
        cell=[[5, 0, 0], [1, 5, 0], [0, 0, 6]],
        pbc=[True, True, False],
        arrays={"tags": np.array([0, 1, 1])},
        info={"label": 'two words "quoted"', "step": 3, "weights": np.array([1.5, 2.0])},
        results={"energy": energy, "forces": np.arange(9.0).reshape(3, 3)},
    )


def assert_same(a, b):
    assert a.numbers.tolist() == b.numbers.tolist()
    np.testing.assert_allclose(a.positions, b.positions)
    np.testing.assert_allclose(a.cell, b.cell)
    assert a.pbc.tolist() == b.pbc.tolist()
    for left, right in ((a.arrays, b.arrays), (a.info, b.info), (a.results, b.results)):
        assert set(left) == set(right)
        for key in left:
            assert np.all(left[key] == right[key]), key
    assert a.constraints == b.constraints


def test_reads_a_trajectory_written_by_ase(tmp_path):
    path = tmp_path / "ase.traj"
    path.write_bytes(zlib.decompress(base64.b64decode(ASE_TRAJ)))
    first, last = ase_io.read(path, ":")
    assert first.symbols == ["O", "H", "H"]
    assert last.positions[1].tolist() == [0.5, 0.0, 1.0]
    assert first.pbc.tolist() == [True, True, False]
    assert last.arrays["tags"].tolist() == [0, 1, 1]
    assert last.info == {"n": 1}
    assert last.results["energy"] == -2.0
    assert last.results["forces"].shape == (3, 3)
    assert last.constraints[0]["name"] == "FixAtoms"
    assert_same(ase_io.read(path), last)
    assert_same(ase_io.read(path, 0), first)


@pytest.mark.parametrize("suffix", ["extxyz", "traj"])
def test_round_trip(tmp_path, suffix):
    path = tmp_path / f"frames.{suffix}"
    images = [frame(-float(i)) for i in range(70)]
    ase_io.write(path, images)
    back = ase_io.read(path, ":")
    assert len(back) == 70
    for before, after in zip(images, back):
        assert_same(before, after)
    assert ase_io.read(path).results["energy"] == -69.0
    assert ase_io.read(path, -2).results["energy"] == -68.0
    assert [f.results["energy"] for f in ase_io.iread(path, "1:6:2")] == [-1.0, -3.0, -5.0]
    assert [f.results["energy"] for f in ase_io.read(path, "-2:")] == [-68.0, -69.0]
    for index in (70, -71):
        with pytest.raises(IndexError):
            ase_io.read(path, index)


def test_extxyz_append_and_plain_xyz(tmp_path):
    path = tmp_path / "a.extxyz"
    ase_io.write(path, frame())
    ase_io.write(path, frame(), append=True)
    assert len(ase_io.read(path, ":")) == 2
    plain = tmp_path / "plain.xyz"
    plain.write_text("1\nan ordinary comment\nC 0 0 0\n")
    read = ase_io.read(plain)
    assert read.numbers.tolist() == [6]
    assert not read.cell.any() and not read.pbc.any()


def test_stops_at_the_first_bad_frame(tmp_path):
    path = tmp_path / "bad.extxyz"
    path.write_text("1\nc\nC 0 0 0\n1\nc\nQq 0 0 0\n1\nc\nC 0 0 0\n")
    frames = ase_io.iread(path)
    assert next(frames).numbers.tolist() == [6]
    with pytest.raises(ValueError, match="Qq"):
        next(frames)
    assert list(frames) == []


def test_poscar_round_trip(tmp_path):
    path = tmp_path / "POSCAR"
    source = ase_io.Frame([11, 17, 11], [[0, 0, 0], [2, 0, 0], [0, 2, 0]], cell=np.eye(3) * 4)
    ase_io.write(path, source)
    back = ase_io.read(path)
    assert back.numbers.tolist() == [11, 17, 11]
    np.testing.assert_allclose(back.positions, source.positions, atol=1e-12)
    np.testing.assert_allclose(back.cell, source.cell)


def test_refuses_what_a_format_cannot_hold(tmp_path):
    constrained = frame()
    constrained.constraints = [{"name": "FixAtoms", "kwargs": {"indices": [0]}}]
    with pytest.raises(ValueError, match="constraints"):
        ase_io.write(tmp_path / "a.extxyz", constrained)
    spaced = frame()
    spaced.info = {"two words": 1}
    with pytest.raises(ValueError, match="cannot be written"):
        ase_io.write(tmp_path / "a.extxyz", spaced)
    target = tmp_path / "keep.traj"
    ase_io.write(target, frame())
    before = target.read_bytes()
    other = frame()
    other.arrays["custom"] = np.arange(3)
    with pytest.raises(ValueError, match="custom"):
        ase_io.write(target, [frame(), other])
    assert target.read_bytes() == before
    assert list(tmp_path.glob("*.partial")) == []
    target.write_bytes(before[:40])
    with pytest.raises(ValueError):
        ase_io.read(target)


def test_exchange_with_ase(tmp_path):
    ase_io_module = pytest.importorskip("ase.io")
    source = frame()
    for name in ("a.traj", "a.extxyz"):
        path = tmp_path / name
        ase_io.write(path, source)
        atoms = ase_io_module.read(path)
        assert atoms.get_potential_energy() == -1.5
        ase_io_module.write(path, atoms)
        assert_same(ase_io.read(path), source)
    assert_same(ase_io.Frame.from_ase(source.to_ase()), source)


def test_trajectory_values_the_fast_decoder_leaves_to_python(tmp_path):
    path = tmp_path / "odd.traj"
    source = frame()
    source.info = {"missing": float("nan"), "grid": np.arange(4).reshape(2, 2), "nested": {"a": [1, 2]}}
    source.results = {"energy": float("inf")}
    source.arrays = {"tags": np.array([1, 2, 3], dtype=np.int32)}
    ase_io.write(path, [source, frame()])
    first, second = ase_io.read(path, ":")
    assert np.isnan(first.info["missing"])
    assert first.info["grid"].tolist() == [[0, 1], [2, 3]]
    assert first.info["nested"] == {"a": [1, 2]}
    assert first.results["energy"] == float("inf")
    assert first.arrays["tags"].dtype == np.int32
    assert_same(second, frame())
