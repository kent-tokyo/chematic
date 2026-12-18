import numpy as np
import pytest
import chematic

STRUCTURE = '''data_test
loop_
_atom_site.group_PDB
_atom_site.id
_atom_site.type_symbol
_atom_site.label_atom_id
_atom_site.auth_atom_id
_atom_site.label_alt_id
_atom_site.label_comp_id
_atom_site.label_asym_id
_atom_site.auth_asym_id
_atom_site.label_seq_id
_atom_site.auth_seq_id
_atom_site.pdbx_PDB_ins_code
_atom_site.Cartn_x
_atom_site.Cartn_y
_atom_site.Cartn_z
_atom_site.pdbx_PDB_model_num
HETATM 1 C C1 C1 . LIG A A . 1 . 0 0 0 1
HETATM 2 O O1 O1 . LIG A A . 1 . 1 0 0 1
HETATM 3 N N1 N1 . LIG A A . 1 . 2 0 0 1
'''


def test_mapping_and_projection_of_numpy_frames():
    structure = chematic.MmcifStructure.from_text(STRUCTURE)
    selected = structure.selection([0, 2])
    mapping = structure.map_trajectory_selection(selected, [2, 1, 0])
    assert mapping.frame_indices == [0, 2]
    assert mapping.source_rows == [2, 0]
    frame = {'positions': np.array([[2., 0, 0], [1., 0, 0], [0., 0, 0]]),
             'velocities': np.array([[20., 0, 0], [10., 0, 0], [0., 0, 0]]),
             'time_ps': 2., 'step': 4}
    result = mapping.project(frame)
    assert result['positions'] == [[2., 0, 0], [0., 0, 0]]
    assert result['velocities'] == [[20., 0, 0], [0., 0, 0]]
    assert (result['time_ps'], result['step']) == (2., 4)
    with pytest.raises(ValueError, match='DuplicateSourceRow'):
        structure.map_trajectory_selection(selected, [2, 2])
    other = chematic.MmcifStructure.from_text(STRUCTURE)
    with pytest.raises(ValueError, match='different'):
        other.map_trajectory_selection(selected, [2, 1, 0])


def test_selected_alignment_ignores_other_atoms():
    structure = chematic.MmcifStructure.from_text(STRUCTURE)
    mapping = structure.map_trajectory_selection(structure.selection([0, 2]), [2, 1, 0])
    ref = {'positions': [[0., 0., 0.], [9., 9., 9.], [1., 0., 0.]]}
    mobile = {'positions': [[2., 1., 0.], [-9., 0., 0.], [3., 1., 0.]]}
    assert mapping.aligned_rmsd(ref, mobile) == pytest.approx(0., abs=1e-10)
    with pytest.raises(ValueError, match='AtomCountMismatch'):
        mapping.aligned_rmsd(ref, {'positions': [[0., 0., 0.]]})
