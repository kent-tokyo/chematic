use chematic_mol::{MmcifSelection, parse_mmcif_structure};
use chematic_trajectory::{
    Frame,
    topology::{MappedSelection, TopologySelectionError},
};

const STRUCTURE: &str = "data_test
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
";

#[test]
fn maps_explicit_atom_order_and_projects_all_arrays() {
    let structure = parse_mmcif_structure(STRUCTURE).unwrap();
    let selection = MmcifSelection::from_atom_indices([0, 2]);
    let map = MappedSelection::new(&structure, &[2, 1, 0], &selection).unwrap();
    assert_eq!(map.frame_indices(), &[0, 2]);
    assert_eq!(map.source_rows(), &[2, 0]);
    let frame = Frame {
        positions: vec![[2., 0., 0.], [1., 0., 0.], [0., 0., 0.]],
        velocities: Some(vec![[20., 0., 0.], [10., 0., 0.], [0., 0., 0.]]),
        forces: None,
        cell: None,
        time_ps: Some(2.),
        step: Some(4),
    };
    let selected = map.project(&frame).unwrap();
    assert_eq!(selected.positions, vec![[2., 0., 0.], [0., 0., 0.]]);
    assert_eq!(
        selected.velocities.unwrap(),
        vec![[20., 0., 0.], [0., 0., 0.]]
    );
    assert_eq!((selected.time_ps, selected.step), (Some(2.), Some(4)));
    assert_eq!(
        MappedSelection::new(&structure, &[2, 2], &selection).unwrap_err(),
        TopologySelectionError::DuplicateSourceRow(2)
    );
    assert_eq!(
        MappedSelection::new(&structure, &[2, 1], &selection).unwrap_err(),
        TopologySelectionError::SelectedRowNotMapped(0)
    );
    let mut wrong = frame.clone();
    wrong.positions.pop();
    assert_eq!(
        map.project(&wrong).unwrap_err(),
        TopologySelectionError::AtomCountMismatch
    );
}

#[test]
fn maps_pdb_selection_to_frame_order_and_checks_rows() {
    let pdb = include_str!("../../../validation/openbabel_issues/pdb-selection/rich.pdb");
    let mut selection = chematic_mol::select_pdb_atoms(pdb, Some(&[4, 2, 0]), false).unwrap();
    let map = MappedSelection::from_pdb(&selection, &[4, 2, 1, 0, 3, 5]).unwrap();
    assert_eq!(map.frame_indices(), &[0, 1, 3]);
    assert_eq!(map.source_rows(), &[4, 2, 0]);
    let frame = Frame {
        positions: (0..6).map(|i| [i as f64, 0., 0.]).collect(),
        velocities: None,
        forces: None,
        cell: None,
        time_ps: None,
        step: None,
    };
    assert_eq!(
        map.project(&frame).unwrap().positions,
        vec![[0., 0., 0.], [1., 0., 0.], [3., 0., 0.]]
    );
    assert_eq!(
        MappedSelection::from_pdb(&selection, &[4, 2, 1]).unwrap_err(),
        TopologySelectionError::SelectedRowNotMapped(0)
    );
    selection.selected_source_indices.push(0);
    assert_eq!(
        MappedSelection::from_pdb(&selection, &[4, 2, 1, 0, 3, 5]).unwrap_err(),
        TopologySelectionError::DuplicateSelectedRow(0)
    );
    selection.selected_source_indices = vec![6];
    assert_eq!(
        MappedSelection::from_pdb(&selection, &[4, 2, 1, 0, 3, 5]).unwrap_err(),
        TopologySelectionError::InvalidSourceRow(6)
    );
}

#[test]
fn rejects_invalid_rows_and_nonfinite_frame_values() {
    let structure = parse_mmcif_structure(STRUCTURE).unwrap();
    let selection = MmcifSelection::from_atom_indices([0]);
    assert_eq!(
        MappedSelection::new(&structure, &[3], &selection).unwrap_err(),
        TopologySelectionError::InvalidSourceRow(3)
    );
    assert_eq!(
        MappedSelection::new(&structure, &[0], &MmcifSelection::default()).unwrap_err(),
        TopologySelectionError::EmptySelection
    );
    let map = MappedSelection::new(&structure, &[0], &selection).unwrap();
    let mut frame = Frame {
        positions: vec![[0., 0., 0.]],
        velocities: Some(vec![]),
        forces: None,
        cell: None,
        time_ps: None,
        step: None,
    };
    assert_eq!(
        map.project(&frame).unwrap_err(),
        TopologySelectionError::AtomCountMismatch
    );
    frame.velocities = None;
    frame.positions[0][0] = f64::NAN;
    assert_eq!(
        map.project(&frame).unwrap_err(),
        TopologySelectionError::NonFiniteValue
    );
}

#[test]
fn alignment_uses_mapped_atoms_and_rejects_bad_dimensions() {
    let structure = parse_mmcif_structure(STRUCTURE).unwrap();
    let selection = MmcifSelection::from_atom_indices([0, 2]);
    let map = MappedSelection::new(&structure, &[2, 1, 0], &selection).unwrap();
    let reference = Frame {
        positions: vec![[0., 0., 0.], [9., 9., 9.], [1., 0., 0.]],
        velocities: None,
        forces: None,
        cell: None,
        time_ps: None,
        step: None,
    };
    let mobile = Frame {
        positions: vec![[2., 1., 0.], [-9., 0., 0.], [3., 1., 0.]],
        ..reference.clone()
    };
    assert!(map.aligned_rmsd(&reference, &mobile).unwrap().rmsd < 1e-10);
    let mut bad = mobile.clone();
    bad.positions.pop();
    assert_eq!(
        map.aligned_rmsd(&reference, &bad).unwrap_err(),
        TopologySelectionError::AtomCountMismatch
    );
}
