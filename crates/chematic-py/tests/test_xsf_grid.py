from pathlib import Path
import pytest
from chematic import VolumetricGrid


def test_xsf_grid():
    path = Path(__file__).resolve().parents[2] / 'chematic-mol/tests/fixtures/xsf_grid/ase.xsf'
    text = path.read_text(encoding="utf-8")
    grid = VolumetricGrid.from_xsf(text)
    assert grid.shape == (2, 3, 4)
    assert grid.origin == (1., 2., 3.)
    assert grid.get(1, 2, 3) == 123.
    with pytest.raises(ValueError):
        VolumetricGrid.from_xsf(text, grid_index=1)
    with pytest.raises(ValueError):
        VolumetricGrid.from_xsf(text, max_grid_points=23)
