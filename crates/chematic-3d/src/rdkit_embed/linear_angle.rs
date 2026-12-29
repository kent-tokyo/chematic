//! Linear-angle terms used by the experimental ETKDGv4 all-in-one field.
//!
//! Uses the existing RDKit angle constraint arithmetic, including near-zero
//! clamps. Only xyz contributes, even when the input coordinates are 4D.

use super::bounds::BondsAndAngles;

/// RDKit 2026.09.3 ETKDGv4 Gaussian all-in-one angle force constant.
pub const ETKDG_V4_LINEAR_ANGLE_FORCE_CONSTANT: f64 = 0.1;

#[derive(Clone, Copy, Debug)]
pub struct LinearAngleTerm {
    pub atoms: [usize; 3],
    pub force_constant: f64,
}

#[derive(Debug)]
#[non_exhaustive]
pub enum LinearAngleError {
    InvalidTerm { index: usize },
    InvalidDimension,
    CoordinateCount,
    NonFiniteCoordinate,
    NonFiniteResult,
}
impl std::fmt::Display for LinearAngleError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::InvalidTerm { index } => write!(f, "invalid angle term {index}"),
            Self::InvalidDimension => f.write_str("dimension must be 3 or 4"),
            Self::CoordinateCount => f.write_str("incorrect coordinate count"),
            Self::NonFiniteCoordinate => f.write_str("coordinates must be finite"),
            Self::NonFiniteResult => f.write_str("angle energy or gradient is not finite"),
        }
    }
}
impl std::error::Error for LinearAngleError {}

#[derive(Debug)]
pub struct LinearAngleValue {
    pub energy: f64,
    pub gradient: Vec<f64>,
}

pub struct LinearAngleField {
    atom_count: usize,
    terms: Vec<LinearAngleTerm>,
}
impl LinearAngleField {
    /// Each term has distinct, in-range atom indices and nonnegative weight.
    pub fn new(atom_count: usize, terms: Vec<LinearAngleTerm>) -> Result<Self, LinearAngleError> {
        for (index, term) in terms.iter().enumerate() {
            let [a, b, c] = term.atoms;
            if a >= atom_count
                || b >= atom_count
                || c >= atom_count
                || a == b
                || a == c
                || b == c
                || !term.force_constant.is_finite()
                || term.force_constant < 0.0
            {
                return Err(LinearAngleError::InvalidTerm { index });
            }
        }
        Ok(Self { atom_count, terms })
    }

    /// Keep the flagged linear triples in `collect_bonds_and_angles` order.
    pub fn from_bonds_and_angles(
        atom_count: usize,
        bonds_angles: &BondsAndAngles,
    ) -> Result<Self, LinearAngleError> {
        let terms = bonds_angles
            .angles
            .iter()
            .filter(|a| a[3] != 0)
            .map(|a| LinearAngleTerm {
                atoms: [a[0], a[1], a[2]],
                force_constant: ETKDG_V4_LINEAR_ANGLE_FORCE_CONSTANT,
            })
            .collect();
        Self::new(atom_count, terms)
    }

    pub fn evaluate(
        &self,
        coordinates: &[f64],
        dimension: usize,
    ) -> Result<LinearAngleValue, LinearAngleError> {
        if !matches!(dimension, 3 | 4) {
            return Err(LinearAngleError::InvalidDimension);
        }
        if self.atom_count.checked_mul(dimension) != Some(coordinates.len()) {
            return Err(LinearAngleError::CoordinateCount);
        }
        if coordinates.iter().any(|x| !x.is_finite()) {
            return Err(LinearAngleError::NonFiniteCoordinate);
        }
        let mut energy = 0.0;
        let mut gradient = vec![0.0; coordinates.len()];
        for term in &self.terms {
            let points = term
                .atoms
                .map(|i| std::array::from_fn(|k| coordinates[dimension * i + k]));
            let (value, grad) = super::etk::linear_angle_value(points, term.force_constant);
            energy += value;
            for (i, &atom) in term.atoms.iter().enumerate() {
                for k in 0..3 {
                    gradient[dimension * atom + k] += grad[3 * i + k];
                }
            }
        }
        if !energy.is_finite() || gradient.iter().any(|v| !v.is_finite()) {
            return Err(LinearAngleError::NonFiniteResult);
        }
        Ok(LinearAngleValue { energy, gradient })
    }
}

#[cfg(test)]
mod tests;
