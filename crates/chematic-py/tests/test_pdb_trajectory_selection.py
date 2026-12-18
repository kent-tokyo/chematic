from pathlib import Path

import pytest
import chematic


def test_pdb_selection_projects_explicit_frame_mapping():
    pdb = (Path(__file__).resolve().parents[3] /
           'validation/openbabel_issues/pdb-selection/rich.pdb').read_text(encoding="utf-8")
    mapping = chematic.TrajectorySelection.from_pdb(pdb, [4, 2, 0], [4, 2, 1, 0, 3, 5])
    assert mapping.frame_indices == [0, 1, 3]
    assert mapping.source_rows == [4, 2, 0]
    frame = {'positions': [[float(i), 0., 0.] for i in range(6)],
             'velocities': [[float(i * 10), 0., 0.] for i in range(6)], 'step': 3}
    result = mapping.project(frame)
    assert result['positions'] == [[0., 0., 0.], [1., 0., 0.], [3., 0., 0.]]
    assert result['velocities'] == [[0., 0., 0.], [10., 0., 0.], [30., 0., 0.]]
    assert result['step'] == 3
    with pytest.raises(ValueError, match='SelectedRowNotMapped'):
        chematic.TrajectorySelection.from_pdb(pdb, [0, 2, 4], [4, 2, 1])
    with pytest.raises(ValueError, match='duplicate'):
        chematic.TrajectorySelection.from_pdb(pdb, [0, 0], [0])
    with pytest.raises(ValueError, match='EmptySelection'):
        chematic.TrajectorySelection.from_pdb(pdb, [], [0])
