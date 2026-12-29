//! Sampling and geometry operations on volumetric grids.
#![forbid(unsafe_code)]
use chematic_mol::{GridError, VolumetricGrid};
mod classic_table;
pub mod electrostatic;
pub mod mesh;

#[derive(Debug)]
#[non_exhaustive]
pub enum SurfaceError {
    Grid(GridError),
    DegenerateAxes,
    NonFinitePoint,
    OutsideGrid,
    NumericOverflow,
    InvalidLevel,
    AmbiguousCell,
    TriangleLimit,
    InvalidMesh,
    OpenOrInconsistentMesh,
    InvalidSlice,
    PointLimit,
}

/// Reusable trilinear sampler. Coordinates use the grid's own units.
pub struct GridSampler<'a> {
    grid: &'a VolumetricGrid,
    reciprocal: [[f64; 3]; 3],
}

/// Grid-aligned slice; the second remaining axis varies fastest.
#[derive(Debug, Clone)]
pub struct GridSlice {
    pub shape: [usize; 2],
    pub positions: Vec<[f64; 3]>,
    pub values: Vec<f64>,
}

/// Extract samples at one integer grid plane, preserving the original units.
pub fn grid_slice(
    grid: &VolumetricGrid,
    axis: usize,
    index: usize,
) -> Result<GridSlice, SurfaceError> {
    let _validated = GridSampler::new(grid)?;
    if axis >= 3 || index >= grid.shape[axis] {
        return Err(SurfaceError::InvalidSlice);
    }
    let remaining: Vec<_> = (0..3).filter(|&a| a != axis).collect();
    let shape = [grid.shape[remaining[0]], grid.shape[remaining[1]]];
    let capacity = shape[0]
        .checked_mul(shape[1])
        .ok_or(SurfaceError::NumericOverflow)?;
    let mut positions = Vec::with_capacity(capacity);
    let mut values = Vec::with_capacity(capacity);
    for a in 0..shape[0] {
        for b in 0..shape[1] {
            let mut idx = [0usize; 3];
            idx[axis] = index;
            idx[remaining[0]] = a;
            idx[remaining[1]] = b;
            let point = std::array::from_fn(|d| {
                grid.origin[d] + (0..3).map(|k| grid.axes[k][d] * idx[k] as f64).sum::<f64>()
            });
            if point.iter().any(|v: &f64| !v.is_finite()) {
                return Err(SurfaceError::NumericOverflow);
            }
            positions.push(point);
            values.push(grid.get(idx[0], idx[1], idx[2]).expect("validated grid"));
        }
    }
    Ok(GridSlice {
        shape,
        positions,
        values,
    })
}
fn cross(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}
fn dot(a: [f64; 3], b: [f64; 3]) -> f64 {
    a.iter().zip(b).map(|(x, y)| x * y).sum()
}
impl<'a> GridSampler<'a> {
    /// Validates the grid and its full three-dimensional axis basis once.
    pub fn new(grid: &'a VolumetricGrid) -> Result<Self, SurfaceError> {
        grid.validate().map_err(SurfaceError::Grid)?;
        let [a, b, c] = grid.axes;
        let cross_bc = cross(b, c);
        let determinant = dot(a, cross_bc);
        let norms = [a, b, c].map(|v| dot(v, v).sqrt());
        let scale = norms[0] * norms[1] * norms[2];
        if !determinant.is_finite()
            || !scale.is_finite()
            || scale == 0.
            || determinant.abs() <= scale * 1e-12
        {
            return Err(SurfaceError::DegenerateAxes);
        }
        let reciprocal = [cross_bc, cross(c, a), cross(a, b)].map(|v| v.map(|x| x / determinant));
        if reciprocal.iter().flatten().any(|x| !x.is_finite()) {
            return Err(SurfaceError::DegenerateAxes);
        }
        Ok(Self { grid, reciprocal })
    }

    /// Trilinear interpolation on the closed sampled domain. No extrapolation.
    pub fn sample(&self, point: [f64; 3]) -> Result<f64, SurfaceError> {
        if point.iter().any(|v| !v.is_finite()) {
            return Err(SurfaceError::NonFinitePoint);
        }
        let delta = std::array::from_fn(|i| point[i] - self.grid.origin[i]);
        let mut fractional = self.reciprocal.map(|r| dot(delta, r));
        if fractional.iter().any(|v| !v.is_finite()) {
            return Err(SurfaceError::NumericOverflow);
        }
        let mut lo = [0usize; 3];
        let mut hi = [0usize; 3];
        let mut t = [0.; 3];
        for axis in 0..3 {
            let maximum = (self.grid.shape[axis] - 1) as f64;
            let tolerance = 1e-12 * maximum.max(1.0);
            if fractional[axis] < -tolerance || fractional[axis] > maximum + tolerance {
                return Err(SurfaceError::OutsideGrid);
            }
            fractional[axis] = fractional[axis].clamp(0.0, maximum);
            lo[axis] = fractional[axis].floor() as usize;
            hi[axis] = (lo[axis] + 1).min(self.grid.shape[axis] - 1);
            t[axis] = fractional[axis] - lo[axis] as f64;
        }
        let mut result = 0.;
        for x in 0..2 {
            for y in 0..2 {
                for z in 0..2 {
                    let p = [x, y, z];
                    let index: [usize; 3] =
                        std::array::from_fn(|i| if p[i] == 0 { lo[i] } else { hi[i] });
                    let weight: f64 = (0..3)
                        .map(|i| if p[i] == 0 { 1. - t[i] } else { t[i] })
                        .product();
                    result += weight
                        * self
                            .grid
                            .get(index[0], index[1], index[2])
                            .expect("validated grid");
                }
            }
        }
        if !result.is_finite() {
            return Err(SurfaceError::NumericOverflow);
        }
        Ok(result)
    }

    /// Sample points in input order, such as vertices of another grid's mesh.
    /// Coordinates must use this grid's units. No unit conversion is inferred.
    /// The operation returns an error without a partial result if any point is
    /// invalid or outside the sampled domain.
    pub fn sample_points(
        &self,
        points: &[[f64; 3]],
        max_points: usize,
    ) -> Result<Vec<f64>, SurfaceError> {
        if points.len() > max_points {
            return Err(SurfaceError::PointLimit);
        }
        points.iter().map(|&point| self.sample(point)).collect()
    }
}
