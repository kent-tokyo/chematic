//! Out-of-plane planarity term used by RDKit's all-in-one ETKDGv4 field.
//!
//! This is a standalone four-atom energy and gradient, not a complete
//! all-in-one embedding implementation. Geometry is expressed in XYZ; when a
//! caller has four-dimensional points the fourth coordinates do not contribute.
//!
//! The calculation follows RDKit `PlanarityContribs` from Release_2026_09_3;
//! see THIRD_PARTY_NOTICES.md for the source and license.

use std::f64::consts::PI;

/// Energy and Cartesian energy derivatives, in input atom order.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct PlanarityValue {
    pub energy: f64,
    pub gradient: [[f64; 3]; 4],
}

/// Invalid parameters, undefined geometry, or non-finite output.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum PlanarityError {
    InvalidForceConstant,
    NonFiniteCoordinates,
    DegenerateGeometry,
    NonFiniteResult,
}

impl std::fmt::Display for PlanarityError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(match self {
            Self::InvalidForceConstant => "force constant must be finite and nonnegative",
            Self::NonFiniteCoordinates => "coordinates must be finite",
            Self::DegenerateGeometry => {
                "planarity requires noncoincident atoms and a defined plane"
            }
            Self::NonFiniteResult => "planarity energy or gradient is not finite",
        })
    }
}
impl std::error::Error for PlanarityError {}

type Vec3 = [f64; 3];
fn sub(a: Vec3, b: Vec3) -> Vec3 {
    std::array::from_fn(|i| a[i] - b[i])
}
fn dot(a: Vec3, b: Vec3) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}
fn cross(a: Vec3, b: Vec3) -> Vec3 {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}
fn unit(v: Vec3) -> Result<(Vec3, f64), PlanarityError> {
    let length = dot(v, v).sqrt();
    if !length.is_finite() {
        return Err(PlanarityError::NonFiniteResult);
    }
    if length < 1e-10 {
        return Err(PlanarityError::DegenerateGeometry);
    }
    Ok((v.map(|x| x / length), length))
}

/// Compute one out-of-plane term around `points[1]`.
///
/// The angular penalty is `0.5 * force_constant * chi_degrees^2`, where
/// `chi` is the signed angle of atom 3 above the plane of atoms 0, 1 and 2.
/// Invalid or near-degenerate geometry returns an error instead of a NaN.
/// The returned vectors are energy derivatives, not physical forces.
/// RDKit's near-singular gradient clamps are preserved; close to singularity
/// this gradient need not equal an unclamped numerical derivative.
pub fn evaluate(
    points: [[f64; 3]; 4],
    force_constant: f64,
) -> Result<PlanarityValue, PlanarityError> {
    if !force_constant.is_finite() || force_constant < 0.0 {
        return Err(PlanarityError::InvalidForceConstant);
    }
    if points.iter().flatten().any(|x| !x.is_finite()) {
        return Err(PlanarityError::NonFiniteCoordinates);
    }
    let (a, la) = unit(sub(points[0], points[1]))?;
    let (b, lb) = unit(sub(points[2], points[1]))?;
    let (c, lc) = unit(sub(points[3], points[1]))?;
    let (normal, _) = unit(cross(a, b))?;
    let sine = dot(normal, c).clamp(-1.0, 1.0);
    let degrees = sine.asin() * 180.0 / PI;
    let energy = 0.5 * force_constant * degrees * degrees;

    // The reference evaluates the gradient with the opposite normal; the
    // resulting sign is included in its cross-product expressions.
    let sin_chi = -sine;
    let cos_chi = (1.0 - sin_chi * sin_chi).max(0.0).sqrt().max(1e-8);
    let chi = sin_chi.asin() * 180.0 / PI;
    let cos_theta = dot(a, b).clamp(-1.0, 1.0);
    let sin_theta_sq = (1.0 - cos_theta * cos_theta).max(1e-8);
    let sin_theta = sin_theta_sq.sqrt().max(1e-8);
    let scale = force_constant * chi * 180.0 / PI;
    let t1 = cross(c, b);
    let t2 = cross(a, c);
    let t3 = cross(b, a);
    let denom = cos_chi * sin_theta;
    let correction = sin_chi / (cos_chi * sin_theta_sq);
    let g1: Vec3 =
        std::array::from_fn(|k| (t1[k] / denom - (a[k] - b[k] * cos_theta) * correction) / la);
    let g3: Vec3 =
        std::array::from_fn(|k| (t2[k] / denom - (b[k] - a[k] * cos_theta) * correction) / lb);
    let g4: Vec3 = std::array::from_fn(|k| (t3[k] / denom - c[k] * sin_chi / cos_chi) / lc);
    let gradient = std::array::from_fn(|atom| {
        std::array::from_fn(|k| match atom {
            0 => scale * g1[k],
            1 => -scale * (g1[k] + g3[k] + g4[k]),
            2 => scale * g3[k],
            _ => scale * g4[k],
        })
    });
    if !energy.is_finite() || gradient.iter().flatten().any(|x| !x.is_finite()) {
        return Err(PlanarityError::NonFiniteResult);
    }
    Ok(PlanarityValue { energy, gradient })
}

#[cfg(test)]
mod tests;
