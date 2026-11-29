//! Tetrahedral regularity screening of carbon stereocentres that carry an
//! explicit hydrogen graph atom: the hydrogen must sit where the three heavy
//! directions reconstruct it.
use chematic_3d::coords::{Coords3D, Point3};
use chematic_3d::rdkit_embed::{RdkitEmbedOptions, rdkit_embed_molecule};
use chematic_3d::stereo_constraints::satisfied_tetrahedral_geometry_is_regular;

#[test]
fn explicit_hydrogen_stereocentres_are_screened() {
    let mol = chematic_chem::add_hydrogens(&chematic_smiles::parse("F[C@H](Cl)Br").unwrap());
    let coords = rdkit_embed_molecule(&mol, &RdkitEmbedOptions::default()).unwrap();
    let mut points = Coords3D {
        points: coords
            .iter()
            .map(|&[x, y, z]| Point3::new(x, y, z))
            .collect(),
    };
    assert!(satisfied_tetrahedral_geometry_is_regular(&mol, &points));
    // Move the hydrogen onto a heavy-atom side: no longer reconstructable.
    let h = mol
        .atoms()
        .find(|(_, a)| a.element.atomic_number() == 1)
        .map(|(i, _)| i.0 as usize)
        .unwrap();
    let f = points.points[0];
    points.points[h] = Point3::new(
        points.points[1].x + (f.x - points.points[1].x) * 0.5 + 0.3,
        points.points[1].y + (f.y - points.points[1].y) * 0.5,
        points.points[1].z + (f.z - points.points[1].z) * 0.5,
    );
    assert!(!satisfied_tetrahedral_geometry_is_regular(&mol, &points));
}
