//! A parsed HIN record keeps its validated source; GRO-to-LAMMPS unit styles
//! spell their LAMMPS names.
use chematic_mol::gro_lammps::GroLammpsUnits;
use chematic_mol::parse_hin_record;

#[test]
fn hin_record_keeps_its_source_text() {
    let source = "mol 1 \"pair\"\natom 3 N1 N N3 - -0.75 0 0 0 1 9 s\natom 9 C1 C CT - 0.75 1 2 3 1 3 s\nendmol 1\n";
    let record = parse_hin_record(source).unwrap();
    assert_eq!(record.source(), source);
}

#[test]
fn gro_lammps_unit_styles_have_lammps_names() {
    assert_eq!(GroLammpsUnits::Real.as_str(), "real");
    assert_eq!(GroLammpsUnits::Metal.as_str(), "metal");
}
