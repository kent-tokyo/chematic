//! Experimental composition and minimization of ETKDGv4 field components.
//!
//! This does not select molecular parameters,
//! embed coordinates, or implement the complete RDKit all-in-one preset.

use std::cell::Cell;

use super::aio_base_field::{AioBaseField, AioBaseFieldError, AioGradientMode};
use super::gaussian_torsion_field::{GaussianTorsionField, GaussianTorsionFieldError};
use super::linear_angle::{LinearAngleError, LinearAngleField};
use super::planarity_field::{PlanarityField, PlanarityFieldError};

/// Errors are returned before exposing a partial result or modifying coordinates.
#[derive(Debug)]
#[non_exhaustive]
pub enum CombinedFieldError {
    InvalidDimension,
    InvalidOptions,
    Base(AioBaseFieldError),
    Planarity(PlanarityFieldError),
    LinearAngle(LinearAngleError),
    Torsion(GaussianTorsionFieldError),
    NonFiniteSum,
    OptimizationFailed,
}

impl std::fmt::Display for CombinedFieldError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::InvalidDimension => f.write_str("dimension must be 3 or 4"),
            Self::InvalidOptions => f.write_str(
                "force tolerance must be finite and positive and iteration limit must be positive",
            ),
            Self::Base(e) => write!(f, "base field: {e}"),
            Self::Planarity(e) => write!(f, "planarity field: {e}"),
            Self::LinearAngle(e) => write!(f, "linear angle field: {e}"),
            Self::Torsion(e) => write!(f, "torsion field: {e}"),
            Self::NonFiniteSum => f.write_str("combined field is not finite"),
            Self::OptimizationFailed => f.write_str("optimization failed"),
        }
    }
}
impl std::error::Error for CombinedFieldError {}

/// Total energy and accumulated gradient in flat atom-coordinate order.
#[derive(Clone, Debug)]
pub struct CombinedValue {
    pub energy: f64,
    pub gradient: Vec<f64>,
}

/// BFGS result. Status 0 means convergence and 1 means iteration limit.
#[derive(Clone, Debug)]
pub struct CombinedMinimum {
    pub status: i32,
    pub initial_energy: f64,
    pub final_energy: f64,
}

/// Two-stage optimizer diagnostics, before molecular geometry and stereo checks.
#[derive(Clone, Debug)]
pub struct StagedMinimum {
    pub initial_energy: f64,
    pub final_energy: f64,
    pub first_status: i32,
    pub final_status: i32,
    pub final_runs: u32,
    pub accepted_energy: bool,
}

/// Fields must have been constructed for the same atom ordering and count.
/// Every evaluation checks their coordinate counts. Torsions and planarity use
/// only xyz, including for 4D positions. The base mode does not change the
/// independently interpolated Gaussian torsion derivative or planarity clamps.
pub struct CombinedField<'a> {
    pub base: &'a AioBaseField,
    pub linear_angle: &'a LinearAngleField,
    pub planarity: &'a PlanarityField,
    pub torsion: &'a GaussianTorsionField,
    pub dimension: usize,
    pub base_gradient: AioGradientMode,
}

impl CombinedField<'_> {
    pub fn evaluate(&self, coordinates: &[f64]) -> Result<CombinedValue, CombinedFieldError> {
        if !matches!(self.dimension, 3 | 4) || self.base.dimension() != self.dimension {
            return Err(CombinedFieldError::InvalidDimension);
        }
        let base = self
            .base
            .evaluate(coordinates, self.base_gradient)
            .map_err(CombinedFieldError::Base)?;
        let angle = self
            .linear_angle
            .evaluate(coordinates, self.dimension)
            .map_err(CombinedFieldError::LinearAngle)?;
        let planar = self
            .planarity
            .evaluate(coordinates, self.dimension)
            .map_err(CombinedFieldError::Planarity)?;
        let points: Vec<[f64; 3]> = coordinates
            .chunks(self.dimension)
            .map(|p| [p[0], p[1], p[2]])
            .collect();
        let torsion = self
            .torsion
            .evaluate(&points)
            .map_err(CombinedFieldError::Torsion)?;
        let energy = base.energy + angle.energy + planar.energy + torsion.energy;
        let mut gradient = base.gradient;
        for (dst, src) in gradient.iter_mut().zip(angle.gradient) {
            *dst += src;
        }
        for (dst, src) in gradient.iter_mut().zip(planar.gradient) {
            *dst += src;
        }
        for (i, xyz) in torsion.gradient.iter().enumerate() {
            for k in 0..3 {
                gradient[self.dimension * i + k] += xyz[k];
            }
        }
        if !energy.is_finite() || gradient.iter().any(|v| !v.is_finite()) {
            return Err(CombinedFieldError::NonFiniteSum);
        }
        Ok(CombinedValue { energy, gradient })
    }

    /// Evaluate only the base and linear-angle terms used in the first stage.
    pub fn evaluate_first_stage(
        &self,
        coordinates: &[f64],
    ) -> Result<CombinedValue, CombinedFieldError> {
        if !matches!(self.dimension, 3 | 4) || self.base.dimension() != self.dimension {
            return Err(CombinedFieldError::InvalidDimension);
        }
        let base = self
            .base
            .evaluate(coordinates, self.base_gradient)
            .map_err(CombinedFieldError::Base)?;
        let angle = self
            .linear_angle
            .evaluate(coordinates, self.dimension)
            .map_err(CombinedFieldError::LinearAngle)?;
        let energy = base.energy + angle.energy;
        let mut gradient = base.gradient;
        for (dst, src) in gradient.iter_mut().zip(angle.gradient) {
            *dst += src;
        }
        if !energy.is_finite() || gradient.iter().any(|v| !v.is_finite()) {
            return Err(CombinedFieldError::NonFiniteSum);
        }
        Ok(CombinedValue { energy, gradient })
    }

    /// Apply the two all-in-one minimization stages. The final energy test is
    /// reported separately and does not replace stereo or geometry checks.
    pub fn minimize_staged(
        &self,
        coordinates: &mut [f64],
        force_tolerance: f64,
        heavy_atoms: u32,
    ) -> Result<StagedMinimum, CombinedFieldError> {
        if coordinates.is_empty()
            || !force_tolerance.is_finite()
            || force_tolerance <= 0.0
            || heavy_atoms == 0
        {
            return Err(CombinedFieldError::InvalidOptions);
        }
        let mut candidate = coordinates.to_vec();
        let initial_energy = self.evaluate_first_stage(&candidate)?.energy;
        let first_status = if initial_energy > 1e-5 {
            run_stage(&mut candidate, force_tolerance, heavy_atoms, |p| {
                self.evaluate_first_stage(p)
            })?
        } else {
            0
        };
        let mut final_energy = self.evaluate(&candidate)?.energy;
        let mut status = 0;
        let mut runs = 0;
        if final_energy > 1e-5 {
            status = 1;
            while status == 1 && runs < 8 {
                status = run_stage(&mut candidate, force_tolerance, 100, |p| self.evaluate(p))?;
                runs += 1;
            }
            final_energy = self.evaluate(&candidate)?.energy;
        }
        let atom_count = candidate.len() / self.dimension;
        let accepted_energy = final_energy / (atom_count as f64) < 0.1;
        coordinates.copy_from_slice(&candidate);
        Ok(StagedMinimum {
            initial_energy,
            final_energy,
            first_status,
            final_status: status,
            final_runs: runs,
            accepted_energy,
        })
    }

    /// Minimize a local copy and commit coordinates only on a finite result.
    /// This is an experimental component optimizer, not an embedding API.
    pub fn minimize(
        &self,
        coordinates: &mut [f64],
        force_tolerance: f64,
        max_iterations: u32,
    ) -> Result<CombinedMinimum, CombinedFieldError> {
        if coordinates.is_empty()
            || !force_tolerance.is_finite()
            || force_tolerance <= 0.0
            || max_iterations == 0
        {
            return Err(CombinedFieldError::InvalidOptions);
        }
        let initial_energy = self.evaluate(coordinates)?.energy;
        let mut candidate = coordinates.to_vec();
        let failed = Cell::new(false);
        let status = chematic_ff::rdkit_bfgs::bfgs_minimize(
            &mut candidate,
            force_tolerance,
            max_iterations,
            |p| match self.evaluate(p) {
                Ok(v) => v.energy,
                Err(_) => {
                    failed.set(true);
                    1e100
                }
            },
            |p, g| match self.evaluate(p) {
                Ok(v) => {
                    g.copy_from_slice(&v.gradient);
                    chematic_ff::rdkit_bfgs::scale_gradient(g)
                }
                Err(_) => {
                    failed.set(true);
                    g.fill(0.0);
                    1.0
                }
            },
        );
        if failed.get() || status < 0 || !candidate.iter().all(|v| v.is_finite()) {
            return Err(CombinedFieldError::OptimizationFailed);
        }
        let final_energy = self.evaluate(&candidate)?.energy;
        coordinates.copy_from_slice(&candidate);
        Ok(CombinedMinimum {
            status,
            initial_energy,
            final_energy,
        })
    }
}

fn run_stage(
    coordinates: &mut [f64],
    tolerance: f64,
    iterations: u32,
    evaluate: impl Fn(&[f64]) -> Result<CombinedValue, CombinedFieldError>,
) -> Result<i32, CombinedFieldError> {
    let failed = Cell::new(false);
    let status = chematic_ff::rdkit_bfgs::bfgs_minimize(
        coordinates,
        tolerance,
        iterations,
        |p| match evaluate(p) {
            Ok(value) => value.energy,
            Err(_) => {
                failed.set(true);
                1e100
            }
        },
        |p, gradient| match evaluate(p) {
            Ok(value) => {
                gradient.copy_from_slice(&value.gradient);
                chematic_ff::rdkit_bfgs::scale_gradient(gradient)
            }
            Err(_) => {
                failed.set(true);
                gradient.fill(0.0);
                1.0
            }
        },
    );
    if failed.get() || status < 0 || coordinates.iter().any(|v| !v.is_finite()) {
        return Err(CombinedFieldError::OptimizationFailed);
    }
    Ok(status)
}

#[cfg(test)]
mod tests;
