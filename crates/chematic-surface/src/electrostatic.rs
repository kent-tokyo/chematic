//! Classical point-charge electrostatic potential sampled on a regular grid.
//!
//! This model uses supplied partial charges, not an electron density or a
//! quantum-mechanical electrostatic potential. No periodic images, screening,
//! or dielectric boundary effects are included.
use chematic_mol::{GridUnits, VolumetricGrid};

/// A point charge in elementary-charge units at a position in Ångström.
#[derive(Debug, Clone, Copy)]
pub struct ChargeSite {
    pub position: [f64; 3],
    pub charge_e: f64,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum PotentialError {
    EmptyShape,
    InvalidInput,
    ResourceLimit,
    CoincidentPoint {
        grid_index: usize,
        site_index: usize,
    },
    NumericOverflow,
}

/// Evaluate `sum(q / (4*pi*epsilon0*epsilon_r*r))` in volts on a regular grid.
/// Positions and axis step vectors are in Å; charges are in elementary charge.
/// `epsilon_r` is a positive, dimensionless uniform relative permittivity.
/// `max_points` and `max_interactions` bound allocation and computation.
/// Exact coincidence with any site returns an error. Output atoms are empty
/// because partial charges are not Cube's effective nuclear-charge fields.
pub fn point_charge_potential_grid(
    sites: &[ChargeSite],
    origin: [f64; 3],
    axes: [[f64; 3]; 3],
    shape: [usize; 3],
    epsilon_r: f64,
    max_points: usize,
    max_interactions: usize,
) -> Result<VolumetricGrid, PotentialError> {
    if shape.contains(&0) {
        return Err(PotentialError::EmptyShape);
    }
    if !epsilon_r.is_finite()
        || epsilon_r <= 0.0
        || origin
            .iter()
            .chain(axes.iter().flatten())
            .any(|v| !v.is_finite())
        || sites
            .iter()
            .any(|s| !s.charge_e.is_finite() || s.position.iter().any(|v| !v.is_finite()))
    {
        return Err(PotentialError::InvalidInput);
    }
    let points = shape
        .iter()
        .try_fold(1usize, |n, &v| n.checked_mul(v))
        .ok_or(PotentialError::ResourceLimit)?;
    if points > max_points
        || points
            .checked_mul(sites.len())
            .is_none_or(|n| n > max_interactions)
    {
        return Err(PotentialError::ResourceLimit);
    }
    // e / (4*pi*epsilon_0*angstrom), in volts (CODATA 2018 constants).
    const E_PER_ANGSTROM_IN_VOLTS: f64 = 14.399_645_478_425_5;
    let mut values = Vec::with_capacity(points);
    for i in 0..shape[0] {
        for j in 0..shape[1] {
            for k in 0..shape[2] {
                let p = std::array::from_fn::<_, 3, _>(|d| {
                    origin[d]
                        + i as f64 * axes[0][d]
                        + j as f64 * axes[1][d]
                        + k as f64 * axes[2][d]
                });
                if p.iter().any(|x| !x.is_finite()) {
                    return Err(PotentialError::NumericOverflow);
                }
                let mut total = 0.0;
                for (site_index, site) in sites.iter().enumerate() {
                    let d = (p[0] - site.position[0])
                        .hypot(p[1] - site.position[1])
                        .hypot(p[2] - site.position[2]);
                    if d == 0.0 {
                        return Err(PotentialError::CoincidentPoint {
                            grid_index: values.len(),
                            site_index,
                        });
                    }
                    total += site.charge_e / d;
                }
                let value = total * (E_PER_ANGSTROM_IN_VOLTS / epsilon_r);
                if !value.is_finite() {
                    return Err(PotentialError::NumericOverflow);
                }
                values.push(value);
            }
        }
    }
    Ok(VolumetricGrid {
        origin,
        axes,
        shape,
        values,
        atoms: vec![],
        units: GridUnits::Angstrom,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    const AXES: [[f64; 3]; 3] = [[1., 0., 0.], [0., 1., 0.], [0., 0., 1.]];
    #[test]
    fn coulomb_potential_and_superposition() {
        let sites = [ChargeSite {
            position: [0., 0., 0.],
            charge_e: 1.0,
        }];
        let grid =
            point_charge_potential_grid(&sites, [1., 0., 0.], AXES, [2, 1, 1], 2., 2, 2).unwrap();
        assert!((grid.values[0] - 7.19982273921275).abs() < 1e-12);
        assert!((grid.values[1] - 3.599911369606375).abs() < 1e-12);
        grid.validate().unwrap();
        let encoded = chematic_mol::cube::write_cube(&grid).unwrap();
        let decoded = chematic_mol::cube::parse_cube(&encoded).unwrap();
        assert_eq!(decoded.shape, grid.shape);
        for (a, b) in decoded.values.iter().zip(&grid.values) {
            assert!((a - b).abs() < 1e-5);
        }
        let dipole = [
            sites[0],
            ChargeSite {
                position: [2., 0., 0.],
                charge_e: -1.0,
            },
        ];
        let grid =
            point_charge_potential_grid(&dipole, [1., 0., 0.], AXES, [1, 1, 1], 1., 1, 2).unwrap();
        assert_eq!(grid.values[0], 0.0);
    }
    #[test]
    fn refuses_singular_nonfinite_and_large_inputs() {
        let sites = [ChargeSite {
            position: [0., 0., 0.],
            charge_e: 1.,
        }];
        assert!(matches!(
            point_charge_potential_grid(&sites, [0.; 3], AXES, [1, 1, 1], 1., 1, 1),
            Err(PotentialError::CoincidentPoint { .. })
        ));
        assert_eq!(
            point_charge_potential_grid(&sites, [1.; 3], AXES, [2, 2, 2], 1., 7, 20).unwrap_err(),
            PotentialError::ResourceLimit
        );
        assert_eq!(
            point_charge_potential_grid(&sites, [1.; 3], AXES, [1, 1, 1], f64::NAN, 1, 1)
                .unwrap_err(),
            PotentialError::InvalidInput
        );
    }
}
