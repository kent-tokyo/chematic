use chematic_mol::gro_lammps::{GroLammpsUnits, gro_to_lammps_atomic};
use chematic_mol::{CubeError, GridError, LammpsAtomStyle, write_lammps_data};

#[test]
fn writer_spells_an_out_of_profile_atom_style_keyword() {
    let row = format!(
        "{:5}{:<5}{:>5}{:5}{:8.3}{:8.3}{:8.3}",
        7, "ION", "NA", 0, -0.25, 0.5, 1.75
    );
    let text = format!("geometry\n1\n{row}\n2 3 4\n");
    let mut data = gro_to_lammps_atomic(&text, &[1], &[22.99], GroLammpsUnits::Real)
        .unwrap()
        .data;
    data.atom_style = LammpsAtomStyle::Other("sphere".into());
    assert!(write_lammps_data(&data).contains("Atoms # sphere"));
}

#[test]
fn cube_dimension_and_grid_errors_have_messages() {
    let dimension = CubeError::DimensionOutOfRange { axis: 2, value: 9 };
    assert!(
        dimension
            .to_string()
            .starts_with("shape axis 2's voxel count 9")
    );
    let grid = GridError::GridTooLarge {
        points: 10,
        limit: 1,
    };
    assert_eq!(CubeError::Grid(grid.clone()).to_string(), grid.to_string());
}
