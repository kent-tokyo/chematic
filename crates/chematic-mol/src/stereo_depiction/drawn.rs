//! A molecule prepared for a writer of a drawing format.

use super::{
    Molecule, layout_angstrom, needs_stereo_depiction, stereo_depiction,
    undeclared_stereo_double_bonds, without_bond_marks,
};

/// `mol` as a writer of a drawing format should store it: wedge (`Up`) and
/// hash (`Down`) bonds drawn from their stereocentre, and with no `given`
/// coordinates, chematic's own layout (Å, y up) with double bonds that
/// could carry E/Z but have none declared marked unspecified, so a reader
/// does not take the drawn geometry as a configuration. `given` 2D
/// coordinates are data: they are kept, and get wedges only.
pub(crate) fn drawn(mol: &Molecule, given: Option<&[(f64, f64)]>) -> (Molecule, Vec<(f64, f64)>) {
    let stereo = needs_stereo_depiction(mol);
    if let Some(coords) = given {
        if !stereo {
            return (mol.clone(), coords.to_vec());
        }
        let d = stereo_depiction(mol, coords);
        return (without_bond_marks(mol, &d.wedges), coords.to_vec());
    }
    let (mut m, coords, either) = if stereo {
        let d = stereo_depiction(mol, &[]);
        (
            without_bond_marks(mol, &d.wedges),
            d.coords,
            d.unspecified_double_bonds,
        )
    } else {
        (
            mol.clone(),
            layout_angstrom(mol, false),
            undeclared_stereo_double_bonds(mol),
        )
    };
    for b in either {
        m.set_bond_stereo_unspecified(b);
    }
    (m, coords)
}
