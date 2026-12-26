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

#[test]
fn malformed_occupancy_and_temperature_fields_are_refused() {
    let first = PDB.lines().next().unwrap();
    let select = |line: String| {
        select_pdb_atoms_with_limits(&line, None, false, &PdbSelectionLimits::default())
    };
    let edited = format!("{} x.50{}", &first[..55], &first[60..]);
    let error = select(edited).unwrap_err().to_string();
    assert!(error.contains("invalid occupancy"), "{error}");
    let error = select(first[..58].to_string()).unwrap_err().to_string();
    assert!(error.contains("incomplete occupancy"), "{error}");
}
