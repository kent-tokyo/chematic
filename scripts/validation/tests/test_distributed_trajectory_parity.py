"""Shape and numeric checks for distributed trajectory comparison."""

import math
import unittest

from scripts.validation.distributed_trajectory_parity import max_dev


class TrajectoryParityTests(unittest.TestCase):
    def test_matching_frames_and_empty_atom_lists(self):
        assert max_dev([{"positions": [[1, 2, 3]]}], [{"positions": [[1, 2, 3]]}]) == 0
        assert max_dev([{"positions": []}], [{"positions": []}]) == 0


    def test_mismatched_frame_atom_and_coordinate_counts_are_rejected(self):
        frame = {"positions": [[1, 2, 3]]}
        assert math.isinf(max_dev([frame], []))
        assert math.isinf(max_dev([frame], [{"positions": []}]))
        assert math.isinf(max_dev([frame], [{"positions": [[1, 2]]}]))
        assert math.isinf(max_dev([frame], [{"positions": [[1, 2, 3, 4]]}]))


    def test_invalid_cell_shapes_and_nonfinite_values_are_rejected(self):
        frame = {"positions": [[1, 2, 3]], "cell": [[1, 0, 0], [0, 1, 0], [0, 0, 1]]}
        assert math.isinf(max_dev([frame], [{"positions": [[1, 2, 3]], "cell": [[1, 0, 0]]}]))
        assert math.isinf(max_dev([frame], [{"positions": [[1, float("nan"), 3]], "cell": frame["cell"]}]))
        assert math.isinf(max_dev([frame], [{"positions": [[1, float("inf"), 3]], "cell": frame["cell"]}]))

    def test_nonfinite_time_is_rejected(self):
        frame = {"positions": [[1, 2, 3]], "time_ps": float("inf")}
        assert math.isinf(max_dev([frame], [frame]))

    def test_missing_positions_and_inconsistent_dynamics_are_rejected(self):
        assert math.isinf(max_dev([{}], [{}]))
        frame = {"positions": [[1, 2, 3]], "velocities": []}
        assert math.isinf(max_dev([frame], [frame]))
        frame = {"positions": [[1, 2, 3]], "forces": [[1, 2, 3], [4, 5, 6]]}
        assert math.isinf(max_dev([frame], [frame]))
