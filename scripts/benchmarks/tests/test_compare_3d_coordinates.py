import importlib.util
from pathlib import Path

import pytest


path = Path(__file__).resolve().parents[1] / 'compare_3d_coordinates.py'
spec = importlib.util.spec_from_file_location('compare_3d_coordinates', path)
module = importlib.util.module_from_spec(spec)
spec.loader.exec_module(module)


def test_rigid_motion_preserves_distances_but_not_raw_coordinates():
    result = module.compare([[0, 0, 0], [1, 0, 0], [0, 2, 0]],
                            [[3, 4, 0], [3, 5, 0], [1, 4, 0]])
    assert result['pair_count'] == 3
    assert result['max_absolute_component_difference'] > 0
    assert result['max_pair_distance_difference'] == 0


def test_distortion_and_reflection_are_reported_with_expected_limits():
    reference = [[0, 0, 0], [1, 0, 0]]
    assert module.compare(reference, [[0, 0, 0], [2, 0, 0]])['max_pair_distance_difference'] == 1
    assert module.compare(reference, [[0, 0, 0], [-1, 0, 0]])['max_pair_distance_difference'] == 0


@pytest.mark.parametrize('bad', [[], [[1, 2]], [[True, 0, 0]], [[float('nan'), 0, 0]], [[0, 0, float('inf')]]])
def test_invalid_coordinates_are_rejected(bad):
    with pytest.raises(ValueError):
        module.compare(bad, bad)


def test_different_atom_counts_are_rejected():
    with pytest.raises(ValueError, match='counts'):
        module.compare([[0, 0, 0]], [[0, 0, 0], [1, 0, 0]])


def test_ordered_tetrahedron_detects_mirror_and_degenerate_geometry():
    ref = [[0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1]]
    mirror = [[-x, y, z] for x, y, z in ref]
    assert module.compare_orientations(ref, ref, [[0, 1, 2, 3]])['same'] == [[0, 1, 2, 3]]
    assert module.compare_orientations(ref, mirror, [[0, 1, 2, 3]])['inverted'] == [[0, 1, 2, 3]]
    flat = [[x, y, 0] for x, y, z in ref]
    assert module.compare_orientations(ref, flat, [[0, 1, 2, 3]])['degenerate'] == [[0, 1, 2, 3]]
    for invalid in ([[0, 0, 1, 2]], [[0, 1, 2, 4]], [[True, 1, 2, 3]]):
        with pytest.raises(ValueError):
            module.compare_orientations(ref, ref, invalid)
