//! Gaussian torsion profiles used by RDKit's experimental ETversion 4.
//!
//! This module implements the scalar profile, its 180-point interpolated
//! table and individual four-atom Cartesian gradients; it does not select
//! SMARTS patterns or enable ETKDGv4 embedding.
//! The equations and grid follow RDKit 2026.09.3's CrystalFF implementation
//! (Copyright 2026 ETH Zurich and RDKit contributors, BSD-3-Clause).

use std::f64::consts::{PI, TAU};

/// Number of angular samples used by the RDKit lookup table on `[0, pi]`.
pub const GAUSSIAN_TORSION_GRID_SIZE: usize = 180;

/// One Gaussian component. Angles and widths are in radians.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct GaussianPeak {
    pub height: f64,
    pub position: f64,
    pub width: f64,
}

/// A malformed or numerically unevaluable Gaussian profile.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub enum GaussianTorsionError {
    EmptyProfile,
    InvalidPeak,
    InvalidAngle,
    InvalidCoordinates,
    DegenerateGeometry,
    NonFiniteResult,
}

impl std::fmt::Display for GaussianTorsionError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(match self {
            Self::EmptyProfile => "Gaussian torsion profile has no positive peaks",
            Self::InvalidPeak => "Gaussian torsion peak must have finite nonnegative height and finite position and positive width",
            Self::InvalidAngle => "Gaussian torsion angle must be finite and between 0 and pi",
            Self::InvalidCoordinates => "Gaussian torsion coordinates must be finite",
            Self::DegenerateGeometry => "Gaussian torsion geometry is collinear or coincident",
            Self::NonFiniteResult => "Gaussian torsion profile is not numerically evaluable",
        })
    }
}

impl std::error::Error for GaussianTorsionError {}

/// Energy and derivative with respect to the unsigned dihedral angle.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct GaussianTorsionValue {
    pub energy: f64,
    pub derivative: f64,
}

/// Energy and its Cartesian derivatives, in the supplied four-atom order.
/// Physical forces are the negatives of these derivatives.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct GaussianTorsionCartesianValue {
    pub energy: f64,
    pub gradient: [[f64; 3]; 4],
}

/// Validated Gaussian profile.
#[derive(Clone, Debug)]
pub struct GaussianTorsionProfile {
    peaks: Vec<GaussianPeak>,
}

impl GaussianTorsionProfile {
    pub fn new(peaks: Vec<GaussianPeak>) -> Result<Self, GaussianTorsionError> {
        if peaks.iter().any(|p| {
            !p.height.is_finite()
                || p.height < 0.0
                || !p.position.is_finite()
                || !p.width.is_finite()
                || p.width <= 0.0
        }) {
            return Err(GaussianTorsionError::InvalidPeak);
        }
        if !peaks.iter().any(|p| p.height > 0.0) {
            return Err(GaussianTorsionError::EmptyProfile);
        }
        Ok(Self { peaks })
    }

    /// Evaluate the periodic Gaussian mixture and its derivative at `phi`.
    pub fn evaluate(&self, phi: f64) -> Result<GaussianTorsionValue, GaussianTorsionError> {
        if !phi.is_finite() || !(0.0..=PI).contains(&phi) {
            return Err(GaussianTorsionError::InvalidAngle);
        }
        let mut density = 0.0;
        let mut inner_derivatives = 0.0;
        for peak in &self.peaks {
            let inv_width_sq = 1.0 / (peak.width * peak.width);
            let d1 = phi - peak.position;
            let d2 = TAU - (phi + peak.position);
            let d3 = TAU + d1;
            let d4 = TAU + d2;
            let t1 = (-d1 * d1 * inv_width_sq).exp();
            let t2 = (-d2 * d2 * inv_width_sq).exp();
            let t3 = (-d3 * d3 * inv_width_sq).exp();
            let t4 = (-d4 * d4 * inv_width_sq).exp();
            density += peak.height * (t1 + t2 + t3 + t4);
            inner_derivatives +=
                peak.height * inv_width_sq * (-t1 * d1 + t2 * d2 - t3 * d3 + t4 * d4);
        }
        if density.is_finite() && density >= f64::MIN_POSITIVE && inner_derivatives.is_finite() {
            let value = GaussianTorsionValue {
                energy: -density.ln(),
                derivative: -2.0 * inner_derivatives / density,
            };
            if value.energy.is_finite() && value.derivative.is_finite() {
                return Ok(value);
            }
        }
        // Keep rare tails and large weights evaluable without changing the
        // rounding of the ordinary path: rescale the Gaussian mixture by its
        // largest log term before calculating energy and its derivative.
        let terms = self
            .peaks
            .iter()
            .filter(|p| p.height > 0.0)
            .flat_map(|p| {
                let inv_width_sq = 1.0 / (p.width * p.width);
                let d1 = phi - p.position;
                let d2 = TAU - (phi + p.position);
                [(d1, -1.0), (d2, 1.0), (TAU + d1, -1.0), (TAU + d2, 1.0)]
                    .into_iter()
                    .map(move |(d, sign)| {
                        (
                            p.height.ln() - d * d * inv_width_sq,
                            sign * d * inv_width_sq,
                        )
                    })
            })
            .collect::<Vec<_>>();
        let largest = terms
            .iter()
            .map(|(log_weight, _)| *log_weight)
            .fold(f64::NEG_INFINITY, f64::max);
        if !largest.is_finite() {
            return Err(GaussianTorsionError::NonFiniteResult);
        }
        let (mut scaled_density, mut scaled_derivative) = (0.0, 0.0);
        for (log_weight, slope) in terms {
            let weight = (log_weight - largest).exp();
            scaled_density += weight;
            scaled_derivative += weight * slope;
        }
        let value = GaussianTorsionValue {
            energy: -largest - scaled_density.ln(),
            derivative: -2.0 * scaled_derivative / scaled_density,
        };
        if value.energy.is_finite() && value.derivative.is_finite() {
            Ok(value)
        } else {
            Err(GaussianTorsionError::NonFiniteResult)
        }
    }

    /// Precompute the same angular grid used by RDKit 2026.09.3.
    pub fn lookup_table(&self) -> Result<GaussianTorsionTable, GaussianTorsionError> {
        let mut values = [GaussianTorsionValue {
            energy: 0.0,
            derivative: 0.0,
        }; GAUSSIAN_TORSION_GRID_SIZE];
        for (i, value) in values.iter_mut().enumerate() {
            let angle = i as f64 * PI / (GAUSSIAN_TORSION_GRID_SIZE - 1) as f64;
            *value = self.evaluate(angle)?;
        }
        Ok(GaussianTorsionTable { values })
    }
}

/// An independently linearly interpolated energy and derivative table.
#[derive(Clone, Debug)]
pub struct GaussianTorsionTable {
    values: [GaussianTorsionValue; GAUSSIAN_TORSION_GRID_SIZE],
}

impl GaussianTorsionTable {
    pub fn evaluate(&self, phi: f64) -> Result<GaussianTorsionValue, GaussianTorsionError> {
        if !phi.is_finite() || !(0.0..=PI).contains(&phi) {
            return Err(GaussianTorsionError::InvalidAngle);
        }
        let norm = phi * (GAUSSIAN_TORSION_GRID_SIZE - 1) as f64 / PI;
        let index = (norm as usize).min(GAUSSIAN_TORSION_GRID_SIZE - 2);
        let t = norm - index as f64;
        let left = self.values[index];
        let right = self.values[index + 1];
        Ok(GaussianTorsionValue {
            energy: left.energy * (1.0 - t) + right.energy * t,
            derivative: left.derivative * (1.0 - t) + right.derivative * t,
        })
    }

    /// Evaluate the table and its Cartesian gradient for a four-atom torsion.
    ///
    /// The supplied derivative table is interpolated independently from the
    /// energy table, matching RDKit's Gaussian contribution; consequently
    /// this gradient is not exactly the derivative of piecewise-linear table
    /// energy. Collinear or coincident inputs return an error because their
    /// torsion angle is undefined. They must not be interpreted as certified
    /// zero-force geometries.
    pub fn evaluate_cartesian(
        &self,
        points: [[f64; 3]; 4],
    ) -> Result<GaussianTorsionCartesianValue, GaussianTorsionError> {
        use super::etk::{cross, div, dot, length, sub, torsion_cos_phi, torsion_grad};
        if !points.iter().flatten().all(|x| x.is_finite()) {
            return Err(GaussianTorsionError::InvalidCoordinates);
        }
        let [i, j, k, l] = points;
        let r = [sub(i, j), sub(k, j), sub(j, k), sub(l, k)];
        let mut normals = [cross(r[0], r[1]), cross(r[2], r[3])];
        let lengths = [length(normals[0]), length(normals[1])];
        if !lengths.iter().all(|x| x.is_finite()) {
            return Err(GaussianTorsionError::NonFiniteResult);
        }
        if lengths.iter().any(|&x| x < 1e-10) {
            return Err(GaussianTorsionError::DegenerateGeometry);
        }
        let energy_cosine = torsion_cos_phi(i, j, k, l);
        if !energy_cosine.is_finite() {
            return Err(GaussianTorsionError::NonFiniteResult);
        }
        let energy = self.evaluate(energy_cosine.acos())?.energy;
        normals[0] = div(normals[0], lengths[0]);
        normals[1] = div(normals[1], lengths[1]);
        let cosine = dot(normals[0], normals[1]).clamp(-1.0, 1.0);
        let value = self.evaluate(cosine.acos())?;
        let sine = (1.0 - cosine * cosine).max(0.0).sqrt();
        let mut gradient = [0.0; 12];
        let factor = -value.derivative / sine.max(1e-8);
        torsion_grad(
            &r,
            &normals,
            &lengths,
            [0, 1, 2, 3],
            &mut gradient,
            factor,
            cosine,
        );
        if !gradient.iter().all(|x| x.is_finite()) {
            return Err(GaussianTorsionError::NonFiniteResult);
        }
        Ok(GaussianTorsionCartesianValue {
            energy,
            gradient: std::array::from_fn(|i| std::array::from_fn(|j| gradient[3 * i + j])),
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn fixture_profile(row: &serde_json::Value) -> GaussianTorsionProfile {
        let data = &row["profile"];
        let array = |name: &str| {
            data[name]
                .as_array()
                .unwrap()
                .iter()
                .map(|x| x.as_f64().unwrap())
                .collect::<Vec<_>>()
        };
        let heights = array("heights");
        let positions = array("positions");
        let widths = array("widths");
        GaussianTorsionProfile::new(
            heights
                .iter()
                .zip(positions)
                .zip(widths)
                .map(|((&height, position), width)| GaussianPeak {
                    height,
                    position,
                    width,
                })
                .collect(),
        )
        .unwrap()
    }

    fn close(actual: f64, expected: f64) {
        assert!(
            (actual - expected).abs() <= 2e-12 * (1.0 + expected.abs()),
            "actual {actual}, expected {expected}"
        );
    }

    #[test]
    fn scalar_and_lookup_match_pinned_rdkit_wheel() {
        let fixture: serde_json::Value = serde_json::from_str(include_str!(
            "../../tests/fixtures/gaussian-torsion/rdkit-2026.09.3-macos-arm64.json"
        ))
        .unwrap();
        let rows = fixture["rows"].as_array().unwrap();
        assert_eq!(rows.len(), 44);
        for row in rows {
            let profile = fixture_profile(row);
            let phi = row["phi"].as_f64().unwrap();
            let direct = profile.evaluate(phi).unwrap();
            let interpolated = profile.lookup_table().unwrap().evaluate(phi).unwrap();
            close(direct.energy, row["direct"][0].as_f64().unwrap());
            close(direct.derivative, row["direct"][1].as_f64().unwrap());
            close(interpolated.energy, row["lookup"][0].as_f64().unwrap());
            close(interpolated.derivative, row["lookup"][1].as_f64().unwrap());
        }
    }

    #[test]
    fn all_pinned_v4_profiles_match_wheel_samples_and_have_finite_tables() {
        let fixture: serde_json::Value = serde_json::from_str(include_str!(
            "../../tests/fixtures/gaussian-torsion/rdkit-v4-all-profiles.json"
        ))
        .unwrap();
        let rows = fixture["rows"].as_array().unwrap();
        assert_eq!(rows.len(), 365 + 101 + 367);
        for row in rows {
            let profile = fixture_profile(row);
            let table = profile.lookup_table().unwrap();
            for sample in row["samples"].as_array().unwrap() {
                let sample = sample.as_array().unwrap();
                let phi = sample[0].as_f64().unwrap();
                let direct = profile.evaluate(phi).unwrap();
                let interpolated = table.evaluate(phi).unwrap();
                close(direct.energy, sample[1].as_f64().unwrap());
                close(direct.derivative, sample[2].as_f64().unwrap());
                close(interpolated.energy, sample[3].as_f64().unwrap());
                close(interpolated.derivative, sample[4].as_f64().unwrap());
            }
        }
    }

    #[test]
    #[allow(clippy::approx_constant)] // 3.142 is the literal parameter in the RDKit table.
    fn analytical_derivative_agrees_with_finite_differences() {
        let profile = GaussianTorsionProfile::new(vec![
            GaussianPeak {
                height: 0.149,
                position: 1.113,
                width: 0.624,
            },
            GaussianPeak {
                height: 0.782,
                position: 3.142,
                width: 0.225,
            },
        ])
        .unwrap();
        for phi in [0.1, 0.37, 1.0, 1.9, 2.4, 3.0] {
            let step = 1e-6;
            let numerical = (profile.evaluate(phi + step).unwrap().energy
                - profile.evaluate(phi - step).unwrap().energy)
                / (2.0 * step);
            let analytic = profile.evaluate(phi).unwrap().derivative;
            assert!((analytic - numerical).abs() < 1e-6 * (1.0 + numerical.abs()));
        }
    }

    #[test]
    fn invalid_and_unevaluable_inputs_are_explicit_errors() {
        assert!(matches!(
            GaussianTorsionProfile::new(vec![]),
            Err(GaussianTorsionError::EmptyProfile)
        ));
        for peak in [
            GaussianPeak {
                height: -1.0,
                position: 0.0,
                width: 1.0,
            },
            GaussianPeak {
                height: 1.0,
                position: f64::NAN,
                width: 1.0,
            },
            GaussianPeak {
                height: 1.0,
                position: 0.0,
                width: 0.0,
            },
        ] {
            assert!(matches!(
                GaussianTorsionProfile::new(vec![peak]),
                Err(GaussianTorsionError::InvalidPeak)
            ));
        }
        let profile = GaussianTorsionProfile::new(vec![GaussianPeak {
            height: 1.0,
            position: 0.0,
            width: 0.2,
        }])
        .unwrap();
        let table = profile.lookup_table().unwrap();
        for angle in [f64::NAN, f64::INFINITY, -0.1, PI + 0.1] {
            assert!(matches!(
                profile.evaluate(angle),
                Err(GaussianTorsionError::InvalidAngle)
            ));
            assert!(matches!(
                table.evaluate(angle),
                Err(GaussianTorsionError::InvalidAngle)
            ));
        }
        let narrow = GaussianTorsionProfile::new(vec![GaussianPeak {
            height: 1.0,
            position: 0.0,
            width: 0.001,
        }])
        .unwrap();
        let far_tail = narrow.evaluate(PI).unwrap();
        assert!(far_tail.energy.is_finite() && far_tail.derivative.is_finite());
        assert!(narrow.lookup_table().is_ok());
        let middle_tail = narrow.evaluate(1.0).unwrap();
        let step = 1e-6;
        let numerical = (narrow.evaluate(1.0 + step).unwrap().energy
            - narrow.evaluate(1.0 - step).unwrap().energy)
            / (2.0 * step);
        assert!((middle_tail.derivative - numerical).abs() < 1e-6 * numerical.abs());
        let huge = GaussianTorsionProfile::new(vec![
            GaussianPeak {
                height: 1e308,
                position: 0.0,
                width: 1.0,
            },
            GaussianPeak {
                height: 1e308,
                position: 0.0,
                width: 1.0,
            },
        ])
        .unwrap()
        .evaluate(0.0)
        .unwrap();
        assert!(huge.energy.is_finite() && huge.derivative.is_finite());
        let unrepresentable = GaussianTorsionProfile::new(vec![GaussianPeak {
            height: 1.0,
            position: 0.0,
            width: f64::MIN_POSITIVE,
        }])
        .unwrap();
        assert!(matches!(
            unrepresentable.evaluate(1.0),
            Err(GaussianTorsionError::NonFiniteResult)
        ));
    }
}

#[cfg(test)]
mod cartesian_tests {
    use super::*;

    fn profile(term: &serde_json::Value) -> GaussianTorsionProfile {
        let heights = term["heights"].as_array().unwrap();
        let positions = term["positions"].as_array().unwrap();
        let widths = term["widths"].as_array().unwrap();
        assert_eq!(heights.len(), positions.len());
        assert_eq!(heights.len(), widths.len());
        GaussianTorsionProfile::new(
            heights
                .iter()
                .zip(positions)
                .zip(widths)
                .map(|((h, p), w)| GaussianPeak {
                    height: h.as_f64().unwrap(),
                    position: p.as_f64().unwrap(),
                    width: w.as_f64().unwrap(),
                })
                .collect(),
        )
        .unwrap()
    }

    fn points(row: &serde_json::Value) -> [[f64; 3]; 4] {
        std::array::from_fn(|i| std::array::from_fn(|j| row["points"][i][j].as_f64().unwrap()))
    }

    fn close(actual: f64, expected: f64) {
        assert!(
            (actual - expected).abs() <= 2e-10 * (1.0 + expected.abs()),
            "actual {actual}, expected {expected}"
        );
    }

    #[test]
    fn cartesian_matches_wheel_on_regular_small_and_macrocycle_terms() {
        let fixture: serde_json::Value = serde_json::from_str(include_str!(
            "../../tests/fixtures/gaussian-torsion-cartesian/rdkit-2026.09.3-macos-arm64.json"
        ))
        .unwrap();
        let rows = fixture["rows"].as_array().unwrap();
        assert_eq!(rows.len(), 164);
        assert_eq!(
            rows.iter().filter(|r| r["category"] == "regular").count(),
            60
        );
        assert_eq!(rows.iter().filter(|r| r["category"] == "small").count(), 60);
        assert_eq!(rows.iter().filter(|r| r["category"] == "macro").count(), 36);
        assert_eq!(
            rows.iter().filter(|r| r["category"] == "synthetic").count(),
            8
        );
        let (mut max_energy_delta, mut max_gradient_delta) = (0.0_f64, 0.0_f64);
        for row in rows {
            let result = profile(&row["term"])
                .lookup_table()
                .unwrap()
                .evaluate_cartesian(points(row))
                .unwrap();
            let expected_energy = row["energy"].as_f64().unwrap();
            close(result.energy, expected_energy);
            max_energy_delta = max_energy_delta.max((result.energy - expected_energy).abs());
            for atom in 0..4 {
                for axis in 0..3 {
                    let expected = row["gradient"][atom][axis].as_f64().unwrap();
                    close(result.gradient[atom][axis], expected);
                    max_gradient_delta =
                        max_gradient_delta.max((result.gradient[atom][axis] - expected).abs());
                }
            }
        }
        println!(
            "max energy delta: {max_energy_delta:e}; max gradient delta: {max_gradient_delta:e}"
        );
    }

    #[test]
    #[allow(clippy::approx_constant)] // 3.142 is the literal RDKit table parameter.
    fn gradient_obeys_geometry_and_direct_profile_finite_difference() {
        let profile = GaussianTorsionProfile::new(vec![
            GaussianPeak {
                height: 0.149,
                position: 1.113,
                width: 0.624,
            },
            GaussianPeak {
                height: 0.782,
                position: 3.142,
                width: 0.225,
            },
        ])
        .unwrap();
        let table = profile.lookup_table().unwrap();
        let geometry = [
            [0.9, 0.2, 0.4],
            [0.0, 0.0, 0.0],
            [0.1, 1.0, 0.2],
            [0.4, 1.2, 1.1],
        ];
        let value = table.evaluate_cartesian(geometry).unwrap();
        for axis in 0..3 {
            close(value.gradient.iter().map(|v| v[axis]).sum(), 0.0);
        }
        let direct_energy = |p: [[f64; 3]; 4]| {
            let phi = super::super::etk::torsion_cos_phi(p[0], p[1], p[2], p[3]).acos();
            profile.evaluate(phi).unwrap().energy
        };
        for atom in 0..4 {
            for axis in 0..3 {
                let mut a = geometry;
                let mut b = geometry;
                a[atom][axis] += 1e-6;
                b[atom][axis] -= 1e-6;
                let numeric = (direct_energy(a) - direct_energy(b)) / (2e-6);
                // The reference interpolates its gradient table separately;
                // it is only approximately the direct profile derivative.
                assert!(
                    (value.gradient[atom][axis] - numeric).abs() < 5e-3 * (1.0 + numeric.abs())
                );
            }
        }
        let translated = geometry.map(|p| [p[0] + 10.0, p[1] - 4.0, p[2] + 3.0]);
        let other = table.evaluate_cartesian(translated).unwrap();
        close(value.energy, other.energy);
        for (a, b) in value
            .gradient
            .iter()
            .flatten()
            .zip(other.gradient.iter().flatten())
        {
            close(*a, *b);
        }
        let reflected = geometry.map(|p| [-p[0], p[1], p[2]]);
        let mirror = table.evaluate_cartesian(reflected).unwrap();
        close(value.energy, mirror.energy);
        for atom in 0..4 {
            close(-value.gradient[atom][0], mirror.gradient[atom][0]);
            close(value.gradient[atom][1], mirror.gradient[atom][1]);
            close(value.gradient[atom][2], mirror.gradient[atom][2]);
        }
    }

    #[test]
    fn invalid_coordinates_and_undefined_torsions_are_not_reported_as_zero_force() {
        let table = GaussianTorsionProfile::new(vec![GaussianPeak {
            height: 1.0,
            position: 0.0,
            width: 1.0,
        }])
        .unwrap()
        .lookup_table()
        .unwrap();
        assert!(matches!(
            table.evaluate_cartesian([[0.0; 3]; 4]),
            Err(GaussianTorsionError::DegenerateGeometry)
        ));
        assert!(matches!(
            table.evaluate_cartesian([
                [1.0, 0.0, 0.0],
                [0.0, 0.0, 0.0],
                [0.0, 1.0, 0.0],
                [0.0, 2.0, 0.0],
            ]),
            Err(GaussianTorsionError::DegenerateGeometry)
        ));
        let mut invalid = [[0.0; 3]; 4];
        invalid[0][0] = f64::NAN;
        assert!(matches!(
            table.evaluate_cartesian(invalid),
            Err(GaussianTorsionError::InvalidCoordinates)
        ));
    }
}
