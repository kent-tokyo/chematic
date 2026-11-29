use chematic_mol::{PdbSelectionLimits, select_pdb_atoms_with_limits};

const PDB: &str = include_str!("../../../validation/openbabel_issues/pdb-selection/rich.pdb");

#[test]
fn pdb_selection_count_beyond_atom_limit_is_refused() {
    let limits = PdbSelectionLimits {
        max_atoms: 1,
        ..Default::default()
    };
    let error = select_pdb_atoms_with_limits(PDB, Some(&[0, 1]), false, &limits).unwrap_err();
    assert!(error.to_string().contains("selection count"), "{error}");
}
