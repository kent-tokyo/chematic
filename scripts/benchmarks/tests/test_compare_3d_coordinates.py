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


def test_large_finite_component_avoids_square_overflow():
    result = module.compare([[0, 0, 0]], [[1e200, 0, 0]])
    assert result['unfitted_atom_rms_distance'] == 1e200
    result = module.compare([[0, 0, 0]] * 10, [[1e308, 0, 0]] * 10)
    assert result['unfitted_atom_rms_distance'] == 1e308


def test_unrepresentable_coordinate_differences_are_rejected():
    with pytest.raises(ValueError, match='overflow'):
        module.compare([[1e308, 0, 0]], [[-1e308, 0, 0]])
    with pytest.raises(ValueError, match='pair distance'):
        module.compare([[1e308, 0, 0], [-1e308, 0, 0]], [[1e308, 0, 0], [-1e308, 0, 0]])
    with pytest.raises(ValueError, match='finite'):
        module.compare([[10**1000, 0, 0]], [[0, 0, 0]])


def test_large_integers_and_tolerances_fail_cleanly():
    with pytest.raises(ValueError, match='coordinate difference overflow'):
        module.compare([[10**308, 0, 0]], [[-10**308, 0, 0]])
    tetrahedron = [[0, 0, 0], [10**200, 0, 0], [0, 10**200, 0], [0, 0, 10**200]]
    with pytest.raises(ValueError, match='signed volume'):
        module.compare_orientations(tetrahedron, tetrahedron, [[0, 1, 2, 3]])
    with pytest.raises(ValueError, match='volume tolerance'):
        module.compare_orientations(tetrahedron, tetrahedron, [], 10**1000)


def test_pairwise_comparison_has_bounded_working_memory():
    import tracemalloc
    points = [[float(i), 0.0, 0.0] for i in range(300)]
    tracemalloc.start()
    try:
        result = module.compare(points, points)
        _, peak = tracemalloc.get_traced_memory()
    finally:
        tracemalloc.stop()
    assert result['pair_count'] == 44850
    assert peak < 300_000


def test_integer_coordinate_difference_is_not_rounded_before_subtraction():
    result = module.compare([[2**53 + 1, 0, 0]], [[2**53, 0, 0]])
    assert result['max_absolute_component_difference'] == 1


def test_pair_distances_subtract_integer_coordinates_before_conversion():
    origin = 2**53
    reference = [[origin, 0, 0], [origin + 1, 0, 0]]
    candidate = [[origin, 0, 0], [origin + 2, 0, 0]]
    assert module.compare(reference, candidate)['max_pair_distance_difference'] == 1
