//! Checked wrapper for the basic PDB writer.
use crate::xyz::checked::{
    CheckedCoordinateText, CoordinateField, CoordinateWriteError, validate_common,
};
use chematic_core::{Coords3D, Molecule};

/// Write the basic HETATM-only PDB representation with explicit loss reporting.
///
/// PDB coordinates use three decimal places. `CoordinateField::Coordinates`
/// rejects any value whose binary64 value would change after formatting and
/// parsing. PDB serial and coordinate fields must fit their fixed columns.
/// Molecule metadata not described by [`CoordinateField`] and original PDB
/// residue information held outside `Molecule` are not inspected.
pub fn write_pdb_checked(
    mol: &Molecule,
    coords: &Coords3D,
    required: &[CoordinateField],
) -> Result<CheckedCoordinateText, CoordinateWriteError> {
    if mol.atom_count() > 99_999 {
        return Err(CoordinateWriteError::TooManyPdbAtoms);
    }
    let mut losses = validate_common(mol, coords, required)?;
    let mut rounded = false;
    for (atom, point) in coords.points.iter().enumerate() {
        for (axis, value) in [point.x, point.y, point.z].into_iter().enumerate() {
            let text = format!("{value:>8.3}");
            if text.len() > 8 {
                return Err(CoordinateWriteError::PdbCoordinateOutOfRange { atom, axis });
            }
            let parsed: f64 = text.trim().parse().expect("finite formatted float");
            if parsed.to_bits() != value.to_bits() {
                if required.contains(&CoordinateField::Coordinates) {
                    return Err(CoordinateWriteError::PdbCoordinatePrecision { atom, axis });
                }
                rounded = true;
            }
        }
    }
    if rounded {
        losses.push(CoordinateField::Coordinates);
    }
    Ok(CheckedCoordinateText {
        text: super::write_pdb(mol, coords),
        losses,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use chematic_core::{Coords3D, Point3};
    use chematic_smiles::parse;

    #[test]
    fn pdb_reports_rounding_and_can_require_exact_coordinates() {
        let mol = parse("C").unwrap();
        let coords = Coords3D {
            points: vec![Point3::new(1.2345, 0.0, -0.0)],
        };
        let out = write_pdb_checked(&mol, &coords, &[]).unwrap();
        assert_eq!(out.losses, vec![CoordinateField::Coordinates]);
        assert_eq!(
            write_pdb_checked(&mol, &coords, &[CoordinateField::Coordinates]).unwrap_err(),
            CoordinateWriteError::PdbCoordinatePrecision { atom: 0, axis: 0 }
        );
        let exact = Coords3D {
            points: vec![Point3::new(1.25, 0.0, -0.0)],
        };
        let output = write_pdb_checked(&mol, &exact, &[CoordinateField::Coordinates]).unwrap();
        let atoms = crate::pdb::parse_pdb_atoms_strict(&output.text, &Default::default()).unwrap();
        assert_eq!(atoms[0].x, 1.25);
        assert_eq!(atoms[0].z.to_bits(), (-0.0f64).to_bits());
    }

    #[test]
    fn pdb_rejects_field_overflow_and_shared_loss_conditions() {
        let mol = parse("CC").unwrap();
        let mut coords = Coords3D::new_zeroed(2);
        coords.points[0].x = 10000.0;
        assert_eq!(
            write_pdb_checked(&mol, &coords, &[]).unwrap_err(),
            CoordinateWriteError::PdbCoordinateOutOfRange { atom: 0, axis: 0 }
        );
        coords.points[0].x = -999.9999;
        assert_eq!(
            write_pdb_checked(&mol, &coords, &[]).unwrap_err(),
            CoordinateWriteError::PdbCoordinateOutOfRange { atom: 0, axis: 0 }
        );
        coords.points[0].x = 0.0;
        assert_eq!(
            write_pdb_checked(&mol, &coords, &[CoordinateField::Connectivity]).unwrap_err(),
            CoordinateWriteError::RequiredFieldLost(CoordinateField::Connectivity)
        );
        assert!(write_pdb_checked(&mol, &Coords3D::default(), &[]).is_err());
    }

    #[test]
    fn pdb_rejects_serial_field_overflow_before_formatting() {
        let mut builder = chematic_core::MoleculeBuilder::new();
        for _ in 0..100_000 {
            builder.add_atom(chematic_core::Atom::new(chematic_core::Element::C));
        }
        let mol = builder.build();
        assert_eq!(
            write_pdb_checked(&mol, &Coords3D::default(), &[]).unwrap_err(),
            CoordinateWriteError::TooManyPdbAtoms
        );
    }
}
