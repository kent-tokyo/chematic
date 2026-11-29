use chematic_3d::try_get_bond_angle_deg;
use chematic_core::{AtomIdx, Coords3D, Point3};

#[test]
fn coincident_second_arm_is_refused() {
    let mol = chematic_smiles::parse("CCC").unwrap();
    let mut coords = Coords3D::new_zeroed(3);
    coords.set(AtomIdx(0), Point3::new(1.0, 0.0, 0.0));
    let error = try_get_bond_angle_deg(&coords, &mol, AtomIdx(0), AtomIdx(1), AtomIdx(2))
        .unwrap_err()
        .to_string();
    assert!(!error.is_empty());
}
