//! Ordered collection of out-of-plane terms for an ETKDGv4 force field.
//!
//! This evaluates only planarity. It does not construct distance, chiral or
//! torsion terms and does not yet implement the all-in-one embedding preset.

use super::planarity::{self, PlanarityError};

/// RDKit 2026.09.3 all-in-one Gaussian ETKDGv4 planarity force constant.
pub const ETKDG_V4_PLANARITY_FORCE_CONSTANT: f64 = 0.001;

/// One term. The central atom is `atoms[1]`; `force_constant` uses degrees.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct PlanarityTerm {
    pub atoms: [usize; 4],
    pub force_constant: f64,
}

/// A checked construction or evaluation error; no partial result is returned.
#[derive(Clone, Debug, PartialEq)]
#[non_exhaustive]
pub enum PlanarityFieldError {
    AtomOutOfRange {
        term: usize,
        atom: usize,
        atom_count: usize,
    },
    RepeatedAtom {
        term: usize,
    },
    InvalidForceConstant {
        term: usize,
    },
    InvalidDimension {
        dimension: usize,
    },
    CoordinateCount {
        expected: usize,
        actual: usize,
    },
    CoordinateCountOverflow,
    NonFiniteCoordinate {
        index: usize,
    },
    InvalidGeometry {
        term: usize,
        source: PlanarityError,
    },
    NonFiniteSum,
}

impl std::fmt::Display for PlanarityFieldError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::AtomOutOfRange {
                term,
                atom,
                atom_count,
            } => write!(f, "term {term}: atom {atom} outside {atom_count} atoms"),
            Self::RepeatedAtom { term } => write!(f, "term {term}: repeated atom"),
            Self::InvalidForceConstant { term } => write!(
                f,
                "term {term}: force constant must be finite and nonnegative"
            ),
            Self::InvalidDimension { dimension } => {
                write!(f, "coordinate dimension must be 3 or 4, got {dimension}")
            }
            Self::CoordinateCount { expected, actual } => {
                write!(f, "expected {expected} coordinate values, got {actual}")
            }
            Self::CoordinateCountOverflow => {
                f.write_str("coordinate count exceeds addressable size")
            }
            Self::NonFiniteCoordinate { index } => write!(f, "coordinate {index} is not finite"),
            Self::InvalidGeometry { term, source } => write!(f, "term {term}: {source}"),
            Self::NonFiniteSum => f.write_str("planarity energy or gradient sum is not finite"),
        }
    }
}
impl std::error::Error for PlanarityFieldError {}

/// Total energy and derivatives in the same flattened order as the input.
#[derive(Clone, Debug, PartialEq)]
pub struct PlanarityFieldValue {
    pub energy: f64,
    pub gradient: Vec<f64>,
}

/// Validated, ordered planarity terms over a fixed atom count.
#[derive(Clone, Debug)]
pub struct PlanarityField {
    atom_count: usize,
    terms: Vec<PlanarityTerm>,
}

impl PlanarityField {
    pub fn new(atom_count: usize, terms: Vec<PlanarityTerm>) -> Result<Self, PlanarityFieldError> {
        for (term, item) in terms.iter().enumerate() {
            if !item.force_constant.is_finite() || item.force_constant < 0.0 {
                return Err(PlanarityFieldError::InvalidForceConstant { term });
            }
            for (i, &atom) in item.atoms.iter().enumerate() {
                if atom >= atom_count {
                    return Err(PlanarityFieldError::AtomOutOfRange {
                        term,
                        atom,
                        atom_count,
                    });
                }
                if item.atoms[..i].contains(&atom) {
                    return Err(PlanarityFieldError::RepeatedAtom { term });
                }
            }
        }
        Ok(Self { atom_count, terms })
    }

    /// Expand each `[neighbor0, center, neighbor1, neighbor2]` improper into
    /// the three ordered terms used by RDKit's all-in-one field. Inputs must
    /// already have the intended improper centers and atom ordering.
    pub fn from_impropers(
        atom_count: usize,
        impropers: &[[usize; 4]],
        force_constant: f64,
    ) -> Result<Self, PlanarityFieldError> {
        if !force_constant.is_finite() || force_constant < 0.0 {
            return Err(PlanarityFieldError::InvalidForceConstant { term: 0 });
        }
        let mut terms = Vec::new();
        for &[a, center, b, c] in impropers {
            for atoms in [[a, center, b, c], [a, center, c, b], [b, center, c, a]] {
                terms.push(PlanarityTerm {
                    atoms,
                    force_constant,
                });
            }
        }
        Self::new(atom_count, terms)
    }

    /// Use the ordered improper centers already collected for an ETKDG
    /// `CrystalFfDetails`. Element and oxygen metadata are not used by this
    /// planarity potential. This does not add any other force-field terms.
    pub fn from_crystal_details(
        atom_count: usize,
        details: &super::etk::CrystalFfDetails,
        force_constant: f64,
    ) -> Result<Self, PlanarityFieldError> {
        let impropers: Vec<[usize; 4]> = details
            .improper_atoms
            .iter()
            .map(|row| [row[0], row[1], row[2], row[3]])
            .collect();
        Self::from_impropers(atom_count, &impropers, force_constant)
    }

    /// Evaluate 3D or 4D flat coordinates and return derivatives. A 4D
    /// point's fourth coordinate is ignored by the term and its derivative is
    /// zero. RDKit's near-singular gradient clamps apply as in `planarity`.
    pub fn evaluate(
        &self,
        coordinates: &[f64],
        dimension: usize,
    ) -> Result<PlanarityFieldValue, PlanarityFieldError> {
        if !matches!(dimension, 3 | 4) {
            return Err(PlanarityFieldError::InvalidDimension { dimension });
        }
        let expected = self
            .atom_count
            .checked_mul(dimension)
            .ok_or(PlanarityFieldError::CoordinateCountOverflow)?;
        if coordinates.len() != expected {
            return Err(PlanarityFieldError::CoordinateCount {
                expected,
                actual: coordinates.len(),
            });
        }
        if let Some(index) = coordinates.iter().position(|v| !v.is_finite()) {
            return Err(PlanarityFieldError::NonFiniteCoordinate { index });
        }
        let mut energy = 0.0;
        let mut gradient = vec![0.0; expected];
        for (term, item) in self.terms.iter().enumerate() {
            let points = item
                .atoms
                .map(|a| std::array::from_fn(|k| coordinates[dimension * a + k]));
            let value = planarity::evaluate(points, item.force_constant)
                .map_err(|source| PlanarityFieldError::InvalidGeometry { term, source })?;
            energy += value.energy;
            for (local, &atom) in item.atoms.iter().enumerate() {
                for k in 0..3 {
                    gradient[dimension * atom + k] += value.gradient[local][k];
                }
            }
        }
        if !energy.is_finite() || gradient.iter().any(|v| !v.is_finite()) {
            return Err(PlanarityFieldError::NonFiniteSum);
        }
        Ok(PlanarityFieldValue { energy, gradient })
    }
}

#[cfg(test)]
mod tests;
