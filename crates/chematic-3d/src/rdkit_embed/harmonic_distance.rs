//! Flat-bottom harmonic distance restraints for ETKDG's all-in-one field.
//!
//! This is a standalone contribution, not a complete ETKDGv4 embedding.
//! RDKit 2026.09.3 evaluates distance in all dimensions but its aggregate
//! harmonic restraint updates only the XYZ gradient. `AllDimensions` instead
//! includes the fourth derivative. Both retain RDKit's small-distance clamp.
//! The source reference and license are listed in THIRD_PARTY_NOTICES.md.

/// A flat-bottom distance interval and nonnegative harmonic force constant.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct HarmonicDistanceTerm {
    pub atoms: [usize; 2],
    pub lower: f64,
    pub upper: f64,
    pub force_constant: f64,
}

/// Controls whether a 4D restraint differentiates the fourth coordinate.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum HarmonicGradientMode {
    /// Reproduce RDKit 2026.09.3's aggregate restraint: only XYZ is updated.
    RdkitCompatible,
    /// Update all coordinate components, including the fourth when present.
    AllDimensions,
}

/// Invalid terms, coordinates or non-finite arithmetic.
#[derive(Clone, Debug, PartialEq)]
#[non_exhaustive]
pub enum HarmonicDistanceError {
    AtomOutOfRange {
        term: usize,
        atom: usize,
        atom_count: usize,
    },
    RepeatedAtom {
        term: usize,
    },
    InvalidBounds {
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
    NonFiniteResult,
}

impl std::fmt::Display for HarmonicDistanceError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::AtomOutOfRange {
                term,
                atom,
                atom_count,
            } => write!(f, "term {term}: atom {atom} outside {atom_count} atoms"),
            Self::RepeatedAtom { term } => write!(f, "term {term}: repeated atom"),
            Self::InvalidBounds { term } => write!(
                f,
                "term {term}: bounds must be finite, nonnegative and ordered"
            ),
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
            Self::NonFiniteResult => {
                f.write_str("harmonic distance energy or gradient is not finite")
            }
        }
    }
}
impl std::error::Error for HarmonicDistanceError {}

/// Total energy and energy derivatives in input coordinate order.
#[derive(Clone, Debug, PartialEq)]
pub struct HarmonicDistanceValue {
    pub energy: f64,
    pub gradient: Vec<f64>,
}

/// Validated ordered harmonic restraints over a fixed atom count.
#[derive(Clone, Debug)]
pub struct HarmonicDistanceField {
    atom_count: usize,
    terms: Vec<HarmonicDistanceTerm>,
}

impl HarmonicDistanceField {
    pub fn new(
        atom_count: usize,
        terms: Vec<HarmonicDistanceTerm>,
    ) -> Result<Self, HarmonicDistanceError> {
        for (term, value) in terms.iter().enumerate() {
            for &atom in &value.atoms {
                if atom >= atom_count {
                    return Err(HarmonicDistanceError::AtomOutOfRange {
                        term,
                        atom,
                        atom_count,
                    });
                }
            }
            if value.atoms[0] == value.atoms[1] {
                return Err(HarmonicDistanceError::RepeatedAtom { term });
            }
            if !value.lower.is_finite()
                || !value.upper.is_finite()
                || value.lower < 0.0
                || value.lower > value.upper
            {
                return Err(HarmonicDistanceError::InvalidBounds { term });
            }
            if !value.force_constant.is_finite() || value.force_constant < 0.0 {
                return Err(HarmonicDistanceError::InvalidForceConstant { term });
            }
        }
        Ok(Self { atom_count, terms })
    }

    /// Evaluate energy and gradient for flat 3D or 4D coordinates.
    ///
    /// For a nonzero distance of at least `1e-8`, `AllDimensions` is the
    /// derivative of the reported energy in every component. At shorter
    /// distances the denominator is clamped to `1e-8`, as in RDKit; the
    /// result there need not be the exact derivative. `RdkitCompatible`
    /// intentionally omits the fourth component in 4D.
    pub fn evaluate(
        &self,
        coordinates: &[f64],
        dimension: usize,
        mode: HarmonicGradientMode,
    ) -> Result<HarmonicDistanceValue, HarmonicDistanceError> {
        if !matches!(dimension, 3 | 4) {
            return Err(HarmonicDistanceError::InvalidDimension { dimension });
        }
        let expected = self
            .atom_count
            .checked_mul(dimension)
            .ok_or(HarmonicDistanceError::CoordinateCountOverflow)?;
        if coordinates.len() != expected {
            return Err(HarmonicDistanceError::CoordinateCount {
                expected,
                actual: coordinates.len(),
            });
        }
        if let Some(index) = coordinates.iter().position(|v| !v.is_finite()) {
            return Err(HarmonicDistanceError::NonFiniteCoordinate { index });
        }
        let mut energy = 0.0;
        let mut gradient = vec![0.0; expected];
        for term in &self.terms {
            let [i, j] = term.atoms;
            let mut squared = 0.0;
            for k in 0..dimension {
                let d = coordinates[dimension * i + k] - coordinates[dimension * j + k];
                squared += d * d;
            }
            if !squared.is_finite() {
                return Err(HarmonicDistanceError::NonFiniteResult);
            }
            let distance = squared.sqrt();
            let delta = if squared < term.lower * term.lower {
                distance - term.lower
            } else if squared > term.upper * term.upper {
                distance - term.upper
            } else {
                continue;
            };
            energy += 0.5 * term.force_constant * delta * delta;
            let factor = term.force_constant * delta / distance.max(1e-8);
            let active = if mode == HarmonicGradientMode::RdkitCompatible {
                3
            } else {
                dimension
            };
            for k in 0..active {
                let d = coordinates[dimension * i + k] - coordinates[dimension * j + k];
                let g = factor * d;
                gradient[dimension * i + k] += g;
                gradient[dimension * j + k] -= g;
            }
        }
        if !energy.is_finite() || gradient.iter().any(|v| !v.is_finite()) {
            return Err(HarmonicDistanceError::NonFiniteResult);
        }
        Ok(HarmonicDistanceValue { energy, gradient })
    }
}

#[cfg(test)]
mod tests;
