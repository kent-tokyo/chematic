from pathlib import Path

import pytest
from chematic import VolumetricGrid


def test_mrc_grid_and_explicit_origin():
    path = Path(__file__).resolve().parents[2] / "chematic-mol/tests/fixtures/mrc/le-f4.mrc"
    data = path.read_bytes()
    grid = VolumetricGrid.from_mrc(data, "header")
    assert grid.shape == (2, 3, 4)
    assert grid.origin == (10.0, 20.0, 30.0)
    assert grid.get(1, 2, 3) == 23.0
    assert VolumetricGrid.from_mrc(data, "start_indices").origin == pytest.approx((4, 9, 4))
    with pytest.raises(ValueError):
        VolumetricGrid.from_mrc(data, "unknown")
    with pytest.raises(ValueError):
        VolumetricGrid.from_mrc(data, "header", max_grid_points=23)
