//! Base distance and stereochemical terms for RDKit's all-in-one ETKDGv4.
//!
//! This field includes topological 1–2/1–3 harmonic restraints, other
//! distance bounds, and (in 4D) chiral-volume and fourth-dimension penalties.
//! It does not include linear-angle, planarity or torsion terms, minimization,
//! stereo acceptance, or a complete embedding API.

use super::dg::{BoundsMatrix, ChiralSet, DgField};
use super::harmonic_distance::{HarmonicDistanceField, HarmonicDistanceTerm, HarmonicGradientMode};

/// Select wheel-compatible or energy-consistent base-field derivatives.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum AioGradientMode {
    /// Preserve RDKit's harmonic, chiral and fourth-term gradient conventions.
    RdkitCompatible,
    /// Differentiate the fourth harmonic component and apply the factor of two
    /// to chiral and fourth-penalty gradients. The harmonic short-distance
    /// clamp still applies below 1e-8.
    Corrected,
}
use chematic_core::Molecule;

/// Base-field validation or numerical failure.
#[derive(Clone, Debug, PartialEq)]
#[non_exhaustive]
pub enum AioBaseFieldError {
    AtomCountMismatch { molecule: usize, bounds: usize },
    InvalidDimension { dimension: usize },
    InvalidScale,
    InvalidBond { bond: usize },
    DuplicateBond { atom1: usize, atom2: usize },
    InvalidBounds { atom1: usize, atom2: usize },
    InvalidChiralSet { index: usize },
    CoordinateCount { expected: usize, actual: usize },
    CoordinateCountOverflow,
    NonFiniteCoordinate { index: usize },
    NonFiniteResult,
}

impl std::fmt::Display for AioBaseFieldError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::AtomCountMismatch { molecule, bounds } => {
                write!(f, "molecule has {molecule} atoms but bounds have {bounds}")
            }
            Self::InvalidDimension { dimension } => {
                write!(f, "coordinate dimension must be 3 or 4, got {dimension}")
            }
            Self::InvalidScale => f.write_str("distance scale must be finite and nonnegative"),
            Self::InvalidBond { bond } => write!(f, "bond {bond} has invalid endpoints"),
            Self::DuplicateBond { atom1, atom2 } => {
                write!(f, "duplicate bond between {atom1} and {atom2}")
            }
            Self::InvalidBounds { atom1, atom2 } => {
                write!(f, "invalid bounds for atoms {atom1} and {atom2}")
            }
            Self::InvalidChiralSet { index } => write!(f, "invalid chiral set {index}"),
            Self::CoordinateCount { expected, actual } => {
                write!(f, "expected {expected} coordinate values, got {actual}")
            }
            Self::CoordinateCountOverflow => {
                f.write_str("coordinate count exceeds addressable size")
            }
            Self::NonFiniteCoordinate { index } => write!(f, "coordinate {index} is not finite"),
            Self::NonFiniteResult => f.write_str("base-field energy or gradient is not finite"),
        }
    }
}
impl std::error::Error for AioBaseFieldError {}

/// The total energy and accumulated gradient in input coordinate order.
#[derive(Clone, Debug, PartialEq)]
pub struct AioBaseValue {
    pub energy: f64,
    pub gradient: Vec<f64>,
}

/// Prepared base terms, with no angle, planarity or torsion contributions.
pub struct AioBaseField {
    atom_count: usize,
    dimension: usize,
    distance_geometry: DgField,
    harmonic: HarmonicDistanceField,
}

impl AioBaseField {
    pub(super) fn dimension(&self) -> usize {
        self.dimension
    }

    /// Construct with RDKit 2026.09.3 all-in-one Gaussian force constants:
    /// 2.15 times `distance_scale` for long-range bounds, 10 for short
    /// harmonic bounds, and in 4D chiral weight 1 and fourth weight 2.15.
    /// Chiral sets must already be prepared in the molecule's atom order.
    pub fn new(
        molecule: &Molecule,
        bounds: &BoundsMatrix,
        chiral_sets: &[ChiralSet],
        dimension: usize,
        distance_scale: f64,
    ) -> Result<Self, AioBaseFieldError> {
        let n = molecule.atom_count();
        if n != bounds.num_rows() {
            return Err(AioBaseFieldError::AtomCountMismatch {
                molecule: n,
                bounds: bounds.num_rows(),
            });
        }
        if !matches!(dimension, 3 | 4) {
            return Err(AioBaseFieldError::InvalidDimension { dimension });
        }
        if !distance_scale.is_finite()
            || distance_scale < 0.0
            || !(2.15 * distance_scale).is_finite()
        {
            return Err(AioBaseFieldError::InvalidScale);
        }
        n.checked_mul(dimension)
            .ok_or(AioBaseFieldError::CoordinateCountOverflow)?;
        let short = short_pairs(molecule)?;
        for i in 1..n {
            for j in 0..i {
                let lo = bounds.lower(i, j);
                let hi = bounds.upper(i, j);
                if !lo.is_finite() || !hi.is_finite() || lo < 0.0 || hi <= 0.0 || lo > hi {
                    return Err(AioBaseFieldError::InvalidBounds { atom1: j, atom2: i });
                }
            }
        }
        for (index, set) in chiral_sets.iter().enumerate() {
            if set.idx.iter().any(|&i| i >= n)
                || !set.vol_lower.is_finite()
                || !set.vol_upper.is_finite()
                || set.vol_lower > set.vol_upper
                || (0..4).any(|i| set.idx[1..1 + i].contains(&set.idx[1 + i]))
            {
                return Err(AioBaseFieldError::InvalidChiralSet { index });
            }
        }
        let terms = short
            .iter()
            .map(|&(i, j)| HarmonicDistanceTerm {
                atoms: [i, j],
                lower: bounds.lower(i, j),
                upper: bounds.upper(i, j),
                force_constant: 10.0,
            })
            .collect();
        let harmonic =
            HarmonicDistanceField::new(n, terms).map_err(|_| AioBaseFieldError::NonFiniteResult)?;
        let distance_geometry =
            DgField::new_all_in_one(bounds, dimension, chiral_sets, &short, distance_scale);
        Ok(Self {
            atom_count: n,
            dimension,
            distance_geometry,
            harmonic,
        })
    }

    /// Evaluate the selected gradient mode. `Corrected` differentiates all
    /// included energy terms except for the harmonic short-distance clamp.
    /// Summation order differs from the reference, so bit identity is not
    /// promised even in `RdkitCompatible` mode.
    pub fn evaluate(
        &self,
        coordinates: &[f64],
        mode: AioGradientMode,
    ) -> Result<AioBaseValue, AioBaseFieldError> {
        let expected = self
            .atom_count
            .checked_mul(self.dimension)
            .ok_or(AioBaseFieldError::CoordinateCountOverflow)?;
        if coordinates.len() != expected {
            return Err(AioBaseFieldError::CoordinateCount {
                expected,
                actual: coordinates.len(),
            });
        }
        if let Some(index) = coordinates.iter().position(|x| !x.is_finite()) {
            return Err(AioBaseFieldError::NonFiniteCoordinate { index });
        }
        let harmonic_mode = match mode {
            AioGradientMode::RdkitCompatible => HarmonicGradientMode::RdkitCompatible,
            AioGradientMode::Corrected => HarmonicGradientMode::AllDimensions,
        };
        let short = self
            .harmonic
            .evaluate(coordinates, self.dimension, harmonic_mode)
            .map_err(|_| AioBaseFieldError::NonFiniteResult)?;
        let energy = self.distance_geometry.energy(coordinates) + short.energy;
        let mut gradient = vec![0.0; expected];
        match mode {
            AioGradientMode::RdkitCompatible => {
                self.distance_geometry.grad(coordinates, &mut gradient)
            }
            AioGradientMode::Corrected => self
                .distance_geometry
                .grad_corrected(coordinates, &mut gradient),
        }
        for (a, b) in gradient.iter_mut().zip(short.gradient) {
            *a += b;
        }
        if !energy.is_finite() || gradient.iter().any(|v| !v.is_finite()) {
            return Err(AioBaseFieldError::NonFiniteResult);
        }
        Ok(AioBaseValue { energy, gradient })
    }
}

fn short_pairs(molecule: &Molecule) -> Result<Vec<(usize, usize)>, AioBaseFieldError> {
    let n = molecule.atom_count();
    let mut neighbors = vec![Vec::new(); n];
    let mut bonds = std::collections::HashSet::new();
    for (bond, entry) in molecule.bonds() {
        let a = entry.atom1.0 as usize;
        let b = entry.atom2.0 as usize;
        if a >= n || b >= n || a == b {
            return Err(AioBaseFieldError::InvalidBond {
                bond: bond.0 as usize,
            });
        }
        let pair = (a.min(b), a.max(b));
        if !bonds.insert(pair) {
            return Err(AioBaseFieldError::DuplicateBond {
                atom1: pair.0,
                atom2: pair.1,
            });
        }
        neighbors[a].push(b);
        neighbors[b].push(a);
    }
    let mut short = Vec::new();
    for a in 0..n {
        for &b in &neighbors[a] {
            short.push((a.min(b), a.max(b)));
            for &c in &neighbors[b] {
                if c != a {
                    short.push((a.min(c), a.max(c)));
                }
            }
        }
    }
    short.sort_unstable();
    short.dedup();
    Ok(short)
}

#[cfg(test)]
mod tests;
