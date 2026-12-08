import math
import pytest
import chematic


def test_rmsf_streams_and_rejects_invalid_frames_atomically():
    acc = chematic.TrajectoryRmsf(2)
    with pytest.raises(ValueError):
        acc.rmsf()
    acc.push([(0., 0., 0.), (0., 1., 0.)])
    with pytest.raises(ValueError):
        acc.push([(math.nan, 0., 0.), (0., 1., 0.)])
    assert acc.frame_count == 1
    acc.push([(2., 0., 0.), (2., 1., 0.)])
    assert acc.frame_count == 2
    assert acc.rmsf() == pytest.approx([1., 1.])
    with pytest.raises(ValueError):
        acc.push([(0., 0., 0.)])
    assert acc.frame_count == 2


def test_aligned_rmsd_and_input_validation():
    reference = [(0., 0., 0.), (1., 0., 0.), (0., 1., 0.)]
    mobile = [(2., 3., 4.), (3., 3., 4.), (2., 4., 4.)]
    assert chematic.trajectory_aligned_rmsd(reference, mobile, [0, 1, 2]) < 1e-8
    with pytest.raises(ValueError):
        chematic.trajectory_aligned_rmsd(reference, mobile, [0, 0])
    with pytest.raises(ValueError):
        chematic.TrajectoryRmsf(0)


def test_existing_lammps_api_remains_registered():
    assert callable(chematic.parse_lammps_data)
    assert callable(chematic.parse_lammps_dump_all)
    assert callable(chematic.write_lammps_trajectory)
