//! Angles, torsions and bonded reconstruction under fully periodic boundaries.
use crate::periodic::{PeriodicError, minimum_image};
use chematic_core::{AtomIdx, BondOrder, Molecule};
use std::collections::VecDeque;

#[derive(Debug)]
pub enum PeriodicGeometryError {
    Periodic(PeriodicError),
    Degenerate,
    NumericOverflow,
    AtomCountMismatch,
    InvalidTolerance,
    Limit,
    UnsupportedBond,
    InconsistentCycle,
}
impl From<PeriodicError> for PeriodicGeometryError {
    fn from(value: PeriodicError) -> Self {
        Self::Periodic(value)
    }
}
fn dot(a: [f64; 3], b: [f64; 3]) -> f64 {
    (0..3).map(|i| a[i] * b[i]).sum()
}
fn cross(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}
fn unit(v: [f64; 3]) -> Result<[f64; 3], PeriodicGeometryError> {
    let n = v[0].hypot(v[1]).hypot(v[2]);
    if !n.is_finite() {
        return Err(PeriodicGeometryError::NumericOverflow);
    }
    if n == 0. {
        return Err(PeriodicGeometryError::Degenerate);
    }
    Ok(v.map(|x| x / n))
}

/// Angle ABC in radians, using minimum-image vectors BA and BC.
pub fn angle(
    cell: [[f64; 3]; 3],
    a: [f64; 3],
    b: [f64; 3],
    c: [f64; 3],
) -> Result<f64, PeriodicGeometryError> {
    let ba = unit(minimum_image(cell, b, a)?)?;
    let bc = unit(minimum_image(cell, b, c)?)?;
    Ok(dot(ba, bc).clamp(-1., 1.).acos())
}

/// Signed torsion A-B-C-D in radians in [-π, π], using minimum-image
/// successive bond vectors. Collinear adjacent bonds are rejected.
pub fn torsion(
    cell: [[f64; 3]; 3],
    a: [f64; 3],
    b: [f64; 3],
    c: [f64; 3],
    d: [f64; 3],
) -> Result<f64, PeriodicGeometryError> {
    let ba = unit(minimum_image(cell, b, a)?)?;
    let bc = unit(minimum_image(cell, b, c)?)?;
    let cd = unit(minimum_image(cell, c, d)?)?;
    let v = unit(std::array::from_fn(|i| ba[i] - dot(ba, bc) * bc[i]))?;
    let w = unit(std::array::from_fn(|i| cd[i] - dot(cd, bc) * bc[i]))?;
    Ok(dot(cross(bc, v), w).atan2(dot(v, w)))
}

/// Reconstruct each bonded component from minimum-image bonds. Each component
/// retains its first atom's original position. The topology must contain
/// physical bonds, and the nearest image of every bond must be unambiguous.
/// Cycles whose minimum-image bonds cannot close within `tolerance` fail.
/// No relative placement between disconnected components is inferred.
pub fn reconstruct_molecules(
    cell: [[f64; 3]; 3],
    positions: &[[f64; 3]],
    molecule: &Molecule,
    tolerance: f64,
    max_atoms: usize,
    max_bonds: usize,
) -> Result<Vec<[f64; 3]>, PeriodicGeometryError> {
    if !tolerance.is_finite() || tolerance < 0. {
        return Err(PeriodicGeometryError::InvalidTolerance);
    }
    if positions.len() != molecule.atom_count() {
        return Err(PeriodicGeometryError::AtomCountMismatch);
    }
    if positions.len() > max_atoms || molecule.bond_count() > max_bonds {
        return Err(PeriodicGeometryError::Limit);
    }
    if positions.iter().flatten().any(|x| !x.is_finite()) {
        return Err(PeriodicGeometryError::Periodic(
            PeriodicError::NonFiniteCoordinate,
        ));
    }
    chematic_crystal::Lattice::from_matrix(cell)
        .map_err(|_| PeriodicGeometryError::Periodic(PeriodicError::InvalidCell))?;
    if molecule.bonds().any(|(_, b)| {
        matches!(
            b.order,
            BondOrder::Zero
                | BondOrder::QueryAny
                | BondOrder::QuerySingleOrDouble
                | BondOrder::QuerySingleOrAromatic
                | BondOrder::QueryDoubleOrAromatic
        )
    }) {
        return Err(PeriodicGeometryError::UnsupportedBond);
    }
    let mut result = vec![[0.; 3]; positions.len()];
    let mut seen = vec![false; positions.len()];
    let mut queue = VecDeque::new();
    for start in 0..positions.len() {
        if seen[start] {
            continue;
        }
        seen[start] = true;
        result[start] = positions[start];
        queue.push_back(start);
        while let Some(i) = queue.pop_front() {
            for (neighbor, _) in molecule.neighbors(AtomIdx(i as u32)) {
                let j = neighbor.0 as usize;
                let delta = minimum_image(cell, positions[i], positions[j])?;
                let candidate = std::array::from_fn(|k| result[i][k] + delta[k]);
                if candidate.iter().any(|x: &f64| !x.is_finite()) {
                    return Err(PeriodicGeometryError::NumericOverflow);
                }
                if seen[j] {
                    let d: [f64; 3] = std::array::from_fn(|k| candidate[k] - result[j][k]);
                    if d[0].hypot(d[1]).hypot(d[2]) > tolerance {
                        return Err(PeriodicGeometryError::InconsistentCycle);
                    }
                } else {
                    seen[j] = true;
                    result[j] = candidate;
                    queue.push_back(j);
                }
            }
        }
    }
    Ok(result)
}
