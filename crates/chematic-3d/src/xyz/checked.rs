//! Explicit loss reporting and opt-in preservation requirements for XYZ output.
//!
//! Plain XYZ has only elements, Cartesian coordinates and a comment. This
//! module reports the listed molecular fields it cannot encode; it is not a
//! generic guarantee about metadata held outside `Molecule`.
//!
//! ```
//! use chematic_3d::xyz::{CoordinateField, write_xyz_checked};
//! use chematic_core::{Atom, Coords3D, Element, MoleculeBuilder};
//! let mut builder = MoleculeBuilder::new();
//! builder.add_atom(Atom::new(Element::C));
//! let mol = builder.build();
//! let result = write_xyz_checked(&mol, &Coords3D::new_zeroed(1), "example", &[CoordinateField::Connectivity]).unwrap();
//! assert!(result.losses.is_empty());
//! ```
use chematic_core::{Chirality, Coords3D, Molecule};
use std::fmt::Write;

/// Molecular fields absent from plain XYZ and from the basic PDB writer.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
#[non_exhaustive]
pub enum CoordinateField {
    /// Binary64 coordinate precision (PDB uses three decimal places).
    Coordinates,
    Connectivity,
    Isotopes,
    Charges,
    ExplicitHydrogenCounts,
    Aromaticity,
    AtomChirality,
    AtomMaps,
    AtomTags,
    CipLabels,
    StereoGroups,
    BondStereo,
    Atropisomers,
}

/// Reproducibly ordered categories that would not be written. Wildcards are
/// separately rejected by checked writers because XYZ/PDB cannot represent
/// their element identity using this implementation.
pub fn coordinate_format_losses(mol: &Molecule) -> Vec<CoordinateField> {
    use CoordinateField::*;
    let mut losses = Vec::new();
    if mol.bond_count() > 0 {
        losses.push(Connectivity);
    }
    if mol.atoms().any(|(_, a)| a.isotope.is_some()) {
        losses.push(Isotopes);
    }
    if mol.atoms().any(|(_, a)| a.charge != 0) {
        losses.push(Charges);
    }
    if mol.atoms().any(|(_, a)| a.hydrogen_count.is_some()) {
        losses.push(ExplicitHydrogenCounts);
    }
    if mol.atoms().any(|(_, a)| a.aromatic) {
        losses.push(Aromaticity);
    }
    if mol.atoms().any(|(_, a)| a.chirality != Chirality::None) {
        losses.push(AtomChirality);
    }
    if mol.atoms().any(|(_, a)| a.atom_map.is_some()) {
        losses.push(AtomMaps);
    }
    if mol.atoms().any(|(i, _)| mol.atom_tag(i).is_some()) {
        losses.push(AtomTags);
    }
    if mol.atoms().any(|(_, a)| a.cip_code.is_some()) {
        losses.push(CipLabels);
    }
    if !mol.stereo_groups().is_empty() {
        losses.push(StereoGroups);
    }
    if mol.bonds().any(|(i, b)| {
        matches!(
            b.order,
            chematic_core::BondOrder::Up | chematic_core::BondOrder::Down
        ) || mol.bond_direction(i).is_some()
            || mol.bond_stereo_is_unspecified(i)
    }) {
        losses.push(BondStereo);
    }
    if mol.has_atropisomers() {
        losses.push(Atropisomers);
    }
    losses
}

/// Error from checked coordinate-format writing.
#[derive(Debug, Clone, PartialEq, Eq)]
#[non_exhaustive]
pub enum CoordinateWriteError {
    CoordinateCount { expected: usize, actual: usize },
    NonFiniteCoordinate { atom: usize },
    Wildcard { atom: usize },
    InvalidComment,
    RequiredFieldLost(CoordinateField),
    TooManyPdbAtoms,
    PdbCoordinateOutOfRange { atom: usize, axis: usize },
    PdbCoordinatePrecision { atom: usize, axis: usize },
}

impl std::fmt::Display for CoordinateWriteError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::CoordinateCount { expected, actual } => {
                write!(f, "expected {expected} coordinates, got {actual}")
            }
            Self::NonFiniteCoordinate { atom } => {
                write!(f, "atom {atom} has a non-finite coordinate")
            }
            Self::Wildcard { atom } => {
                write!(f, "atom {atom} is a wildcard that cannot be represented")
            }
            Self::InvalidComment => write!(f, "XYZ comment must not contain CR, LF or NUL"),
            Self::RequiredFieldLost(field) => write!(f, "required field {field:?} would be lost"),
            Self::TooManyPdbAtoms => write!(f, "PDB serial numbers exceed five columns"),
            Self::PdbCoordinateOutOfRange { atom, axis } => write!(
                f,
                "PDB coordinate for atom {atom}, axis {axis} exceeds eight columns"
            ),
            Self::PdbCoordinatePrecision { atom, axis } => write!(
                f,
                "PDB coordinate for atom {atom}, axis {axis} would be rounded"
            ),
        }
    }
}
impl std::error::Error for CoordinateWriteError {}

/// A checked text conversion and the categories that plain XYZ cannot encode.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct CheckedCoordinateText {
    pub text: String,
    pub losses: Vec<CoordinateField>,
}

pub(crate) fn validate_common(
    mol: &Molecule,
    coords: &Coords3D,
    required: &[CoordinateField],
) -> Result<Vec<CoordinateField>, CoordinateWriteError> {
    if coords.atom_count() != mol.atom_count() {
        return Err(CoordinateWriteError::CoordinateCount {
            expected: mol.atom_count(),
            actual: coords.atom_count(),
        });
    }
    for (i, point) in coords.points.iter().enumerate() {
        if !point.is_finite() {
            return Err(CoordinateWriteError::NonFiniteCoordinate { atom: i });
        }
    }
    for (i, atom) in mol.atoms() {
        if atom.wildcard {
            return Err(CoordinateWriteError::Wildcard { atom: i.0 as usize });
        }
    }
    let losses = coordinate_format_losses(mol);
    for &field in required {
        if losses.contains(&field) {
            return Err(CoordinateWriteError::RequiredFieldLost(field));
        }
    }
    Ok(losses)
}

/// Write plain XYZ after validating coordinates and requested molecular fields.
///
/// Coordinates use enough decimal digits to round-trip finite `f64` values,
/// including signed zero. `required` names fields that must not be lost; an
/// absent field is considered preserved. This does not infer connectivity or
/// inspect properties stored outside `Molecule`. The output comment is one
/// line, but the legacy `parse_xyz` discards it on read.
pub fn write_xyz_checked(
    mol: &Molecule,
    coords: &Coords3D,
    comment: &str,
    required: &[CoordinateField],
) -> Result<CheckedCoordinateText, CoordinateWriteError> {
    if comment.contains(['\n', '\r', '\0']) {
        return Err(CoordinateWriteError::InvalidComment);
    }
    let losses = validate_common(mol, coords, required)?;
    let mut out = String::new();
    writeln!(out, "{}\n{}", mol.atom_count(), comment).expect("String formatting is infallible");
    for ((_, atom), p) in mol.atoms().zip(&coords.points) {
        writeln!(
            out,
            "{} {:.17e} {:.17e} {:.17e}",
            atom.element.symbol(),
            p.x,
            p.y,
            p.z
        )
        .expect("String formatting is infallible");
    }
    Ok(CheckedCoordinateText { text: out, losses })
}

#[cfg(test)]
mod tests {
    use super::*;
    use chematic_core::{
        AtomIdx, BondIdx, CipCode, Coords3D, Point3, StereoGroup, StereoGroupKind,
    };
    use chematic_smiles::parse;

    #[test]
    fn xyz_preserves_binary64_coordinates_and_signed_zero() {
        let mol = parse("C").unwrap();
        let coords = Coords3D {
            points: vec![Point3::new(f64::MAX, f64::from_bits(1), -0.0)],
        };
        let out =
            write_xyz_checked(&mol, &coords, "example", &[CoordinateField::Coordinates]).unwrap();
        let (roundtrip, actual) = crate::xyz::parse_xyz(&out.text).unwrap();
        assert_eq!(roundtrip.atom_count(), 1);
        assert_eq!(actual.points[0].x.to_bits(), coords.points[0].x.to_bits());
        assert_eq!(actual.points[0].y.to_bits(), coords.points[0].y.to_bits());
        assert_eq!(actual.points[0].z.to_bits(), coords.points[0].z.to_bits());
        assert!(out.losses.is_empty());
    }

    #[test]
    fn xyz_rejects_mismatched_nonfinite_and_wildcard_inputs() {
        let mol = parse("CC").unwrap();
        assert!(matches!(
            write_xyz_checked(&mol, &Coords3D::default(), "", &[]),
            Err(CoordinateWriteError::CoordinateCount {
                expected: 2,
                actual: 0
            })
        ));
        let mut coords = Coords3D::new_zeroed(2);
        coords.points[1].x = f64::NAN;
        assert_eq!(
            write_xyz_checked(&mol, &coords, "", &[]).unwrap_err(),
            CoordinateWriteError::NonFiniteCoordinate { atom: 1 }
        );
        let wildcard = parse("*").unwrap();
        assert_eq!(
            write_xyz_checked(&wildcard, &Coords3D::new_zeroed(1), "", &[]).unwrap_err(),
            CoordinateWriteError::Wildcard { atom: 0 }
        );
    }

    #[test]
    fn xyz_comment_is_exactly_one_line() {
        let mol = parse("C").unwrap();
        for comment in ["a\nb", "a\rb", "a\0b"] {
            assert_eq!(
                write_xyz_checked(&mol, &Coords3D::new_zeroed(1), comment, &[]).unwrap_err(),
                CoordinateWriteError::InvalidComment
            );
        }
        assert!(
            write_xyz_checked(&mol, &Coords3D::new_zeroed(1), "日本語", &[])
                .unwrap()
                .text
                .contains("日本語")
        );
    }

    #[test]
    fn xyz_requires_the_comment_line_even_for_zero_atoms() {
        assert!(matches!(
            crate::xyz::parse_xyz("0\n"),
            Err(crate::xyz::XyzError::InvalidLine(2))
        ));
        let (mol, coords) = crate::xyz::parse_xyz("0\n\n").unwrap();
        assert_eq!(mol.atom_count(), 0);
        assert_eq!(coords.atom_count(), 0);
    }

    #[test]
    fn each_basic_molecular_loss_can_be_required_independently() {
        let cases = [
            ("CC", CoordinateField::Connectivity),
            ("[13C]", CoordinateField::Isotopes),
            ("[Na+]", CoordinateField::Charges),
            ("[CH4]", CoordinateField::ExplicitHydrogenCounts),
            ("c1ccccc1", CoordinateField::Aromaticity),
            ("F[C@H](Cl)Br", CoordinateField::AtomChirality),
            ("[CH3:1]", CoordinateField::AtomMaps),
            ("C/C=C/C", CoordinateField::BondStereo),
        ];
        for (smiles, field) in cases {
            let mol = parse(smiles).unwrap();
            let coords = Coords3D::new_zeroed(mol.atom_count());
            let report = write_xyz_checked(&mol, &coords, "", &[]).unwrap();
            assert!(report.losses.contains(&field), "{smiles}: {field:?}");
            assert_eq!(
                write_xyz_checked(&mol, &coords, "", &[field]).unwrap_err(),
                CoordinateWriteError::RequiredFieldLost(field)
            );
        }
    }

    #[test]
    fn tags_cip_groups_and_atropisomers_are_reported() {
        let mut mol = parse("CCCC").unwrap();
        mol.set_tag(AtomIdx(0), Some(7));
        mol.set_cip_code(AtomIdx(0), Some(CipCode::R));
        mol.add_stereo_group(StereoGroup::new(
            StereoGroupKind::Absolute,
            vec![AtomIdx(0)],
        ));
        mol.set_atropisomer(
            BondIdx(1),
            chematic_core::Atropisomer {
                references: [AtomIdx(0), AtomIdx(3)],
                clockwise: true,
            },
        );
        let coords = Coords3D::new_zeroed(mol.atom_count());
        for field in [
            CoordinateField::AtomTags,
            CoordinateField::CipLabels,
            CoordinateField::StereoGroups,
            CoordinateField::Atropisomers,
        ] {
            assert_eq!(
                write_xyz_checked(&mol, &coords, "", &[field]).unwrap_err(),
                CoordinateWriteError::RequiredFieldLost(field)
            );
        }
    }

    #[test]
    fn requested_absent_field_does_not_reject() {
        let mol = parse("C").unwrap();
        let out = write_xyz_checked(
            &mol,
            &Coords3D::new_zeroed(1),
            "",
            &[CoordinateField::Charges, CoordinateField::Connectivity],
        )
        .unwrap();
        assert!(out.losses.is_empty());
    }
}
