from pathlib import Path
import pytest
from chematic import VolumetricGrid


def test_phi_grid():
    path = Path(__file__).resolve().parents[2] / 'chematic-mol/tests/fixtures/delphi_phi/be.phi'
    data = path.read_bytes()
    grid = VolumetricGrid.from_delphi_phi(data)
    assert grid.shape == (3, 3, 3)
    assert grid.origin == (9.5, 19.5, 29.5)
    assert grid.get(2, 1, 0) == 321
    with pytest.raises(ValueError):
        VolumetricGrid.from_delphi_phi(data, max_grid_points=26)
