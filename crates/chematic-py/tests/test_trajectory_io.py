"""Whole-file XTC / TRR / DCD reading and writing."""
import pytest
import chematic

pytestmark = pytest.mark.skipif(
    not hasattr(chematic, "read_trajectory"), reason="built without the trajectory feature"
)


def frames(forces=True):
    return [
        {
            "positions": [[i * 1.5 + k, 0.25 * i, -1.0] for i in range(12)],
            "velocities": [[0.5, -0.25, 1.0]] * 12 if forces else None,
            "forces": [[10.0, -20.0, 0.5]] * 12 if forces else None,
            "cell": [[20.0, 0, 0], [0, 21.0, 0], [0, 0, 22.0]],
            "time_ps": 2.0 * k,
            "step": 1000 * k,
        }
        for k in range(2)
    ]


def close(a, b, tol):
    flat = lambda x: [v for row in x for v in row]
    assert all(abs(p - q) <= tol for p, q in zip(flat(a), flat(b)))


def test_trr_round_trip_keeps_everything():
    src = frames()
    back = chematic.read_trajectory(chematic.write_trajectory(src, "trr", trr_double=True), "trr")
    for a, b in zip(src, back):
        for key in ("positions", "velocities", "forces", "cell"):
            close(a[key], b[key], 1e-9)
        assert (a["step"], a["time_ps"]) == (b["step"], b["time_ps"])


@pytest.mark.parametrize("fmt,tol", [("xtc", 0.006), ("dcd", 1e-5)])
def test_xtc_dcd_keep_positions_and_cell(fmt, tol):
    src = frames(forces=False)
    back = chematic.read_trajectory(chematic.write_trajectory(src, fmt), fmt)
    close(src[1]["positions"], back[1]["positions"], tol)
    close(src[1]["cell"], back[1]["cell"], 1e-5)
    assert back[1]["forces"] is None
    with pytest.raises(ValueError):
        chematic.write_trajectory(frames(), fmt)


def test_rejects_bad_arguments():
    with pytest.raises(ValueError, match="format"):
        chematic.read_trajectory(b"x", "pdb")
    with pytest.raises(ValueError, match="dcd_cell_angles"):
        chematic.read_trajectory(b"x", "dcd", dcd_cell_angles="radians")
    with pytest.raises(ValueError, match="positions"):
        chematic.write_trajectory([{"cell": None}], "xtc")


def test_dcd_refuses_rotated_cell():
    rotated = [{
        "positions": [[0, 0, 0], [0, 8, 0]],
        "cell": [[0, 10, 0], [-20, 0, 0], [0, 0, 30]],
        "step": 0,
        "time_ps": 0,
    }]
    with pytest.raises(ValueError, match="standard orientation"):
        chematic.write_trajectory(rotated, "dcd")
    for fmt in ("xtc", "trr"):
        back = chematic.read_trajectory(chematic.write_trajectory(rotated, fmt), fmt)
        close(back[0]["cell"], rotated[0]["cell"], 1e-4)
