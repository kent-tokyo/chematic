//! Gaussian input and log readers refuse atomic numbers that fit in a byte but
//! name no element, and a log whose orientation table has no rows.
use chematic_core::MoleculeBuilder;
use chematic_mol::gaussian::{GaussianError, parse_gaussian_log};
use chematic_mol::{parse_gjf_geometry, write_gjf};

#[test]
fn gjf_bare_atomic_number_without_element_is_unknown() {
    let text = "# HF/STO-3G\n\nprobe\n\n0 1\n200 0.0 0.0 0.0\n\n";
    assert_eq!(
        parse_gjf_geometry(text).err().unwrap(),
        GaussianError::UnknownElement("200".into())
    );
}

#[test]
fn gaussian_log_atomic_number_without_element_is_unknown() {
    let text = " Standard orientation:\n -----\n Center Atomic Coordinates\n -----\n 1 200 0 0.0 0.0 0.0\n -----\n";
    assert_eq!(
        parse_gaussian_log(text).err().unwrap(),
        GaussianError::UnknownElement("200".into())
    );
}

#[test]
fn gaussian_log_with_empty_orientation_table_has_no_atoms() {
    let text = " Standard orientation:\n -----\n Center Atomic Coordinates\n -----\n -----\n";
    assert_eq!(
        parse_gaussian_log(text).err().unwrap(),
        GaussianError::NoAtoms
    );
}

#[test]
fn write_gjf_uses_default_route_when_method_is_empty() {
    let mut builder = MoleculeBuilder::new();
    builder.add_atom(chematic_core::Atom::new(chematic_core::Element::HE));
    let output = write_gjf(&builder.build(), &[(0.0, 0.0, 0.0)], 0, 1, "", "");
    assert!(
        output.starts_with("# B3LYP/6-31G* opt\n\nchematic\n\n0 1\n"),
        "{output}"
    );
}
