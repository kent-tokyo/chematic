//! A single atom has no principal moments, so NPR2 and the inertial shape
//! factor are refused as degenerate rather than reported as 0/0.
use chematic_3d::coords::Coords3D;
use chematic_3d::rdkit_shape_descriptors::{
    RdkitDescriptorError, rdkit_inertial_shape_factor, rdkit_npr2,
};
use chematic_core::{Atom, Element, MoleculeBuilder};

#[test]
fn single_atom_npr2_and_inertial_shape_factor_are_degenerate() {
    let mut builder = MoleculeBuilder::new();
    builder.add_atom(Atom::new(Element::AR));
    let mol = builder.build();
    let coords = Coords3D::new_zeroed(1);
    assert!(matches!(
        rdkit_npr2(&mol, &coords),
        Err(RdkitDescriptorError::DegenerateGeometry { .. })
    ));
    assert!(matches!(
        rdkit_inertial_shape_factor(&mol, &coords),
        Err(RdkitDescriptorError::DegenerateGeometry { .. })
    ));
}
