use chematic_3d::generate_coords_connectivity_ordered;
use chematic_core::MoleculeBuilder;

#[test]
fn empty_molecule_yields_empty_coordinates() {
    let coords = generate_coords_connectivity_ordered(&MoleculeBuilder::new().build());
    assert_eq!(coords.atom_count(), 0);
}
