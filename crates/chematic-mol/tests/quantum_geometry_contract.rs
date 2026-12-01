use chematic_mol::{write_adf_atoms, write_molpro_geometry, write_openbabel_adf};

#[test]
fn writes_water_and_rejects_invalid_coordinates() {
    let atoms = [(8, [0.0, 0.0, 0.0]), (1, [0.96, 0.0, 0.0])];
    assert_eq!(
        write_adf_atoms(&atoms).unwrap(),
        "Atoms\n  O 0 0 0\n  H 0.96 0 0\nEnd\n"
    );
    assert_eq!(
        write_molpro_geometry(&atoms).unwrap(),
        "geometry={angstrom;\nO, 0, 0, 0;\nH, 0.96, 0, 0;\n}\n"
    );
    assert!(
        write_openbabel_adf(&atoms, 0, 1)
            .unwrap()
            .contains("CHARGE 0 0")
    );
    assert!(write_openbabel_adf(&atoms, 0, 0).is_err());
    assert!(write_adf_atoms(&[(0, [0.0; 3])]).is_err());
    assert!(write_molpro_geometry(&[(1, [f64::INFINITY, 0.0, 0.0])]).is_err());
}
