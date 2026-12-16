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
        let mut m = without_bond_marks(mol, &d.wedges);
        // File coordinates draw every double bond; one without declared
        // E/Z is written "either" so readers do not take it from the drawing.
        for b in d.unspecified_double_bonds {
            m.set_bond_stereo_unspecified(b);
        }
        return (m, coords.to_vec());
    }
    let (mut m, coords, either) = if stereo {
        let d = stereo_depiction(mol, &[]);
        // A declared E/Z the layout could not draw unambiguously is written
        // "either" too, as the MOL writers do, rather than as a guess.
        let mut either = d.unspecified_double_bonds;
        either.extend(d.unexpressed_double_bonds);
        (without_bond_marks(mol, &d.wedges), d.coords, either)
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
