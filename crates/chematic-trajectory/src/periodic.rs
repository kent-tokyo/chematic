//! Checked minimum-image displacement for fully periodic cells.
use chematic_crystal::{CartesianCoord, FractionalCoord, Lattice};

#[derive(Debug, Clone, PartialEq, Eq)]
#[non_exhaustive]
pub enum PeriodicError {
    InvalidCell,
    NonFiniteCoordinate,
    SearchLimit,
    AtomCountMismatch,
}

/// Wrap a Cartesian position into a fully periodic cell relative to `origin`.
pub fn wrap(
    cell: [[f64; 3]; 3],
    origin: [f64; 3],
    position: [f64; 3],
) -> Result<[f64; 3], PeriodicError> {
    if origin.iter().chain(position.iter()).any(|v| !v.is_finite()) {
        return Err(PeriodicError::NonFiniteCoordinate);
    }
    let lattice = Lattice::from_matrix(cell).map_err(|_| PeriodicError::InvalidCell)?;
    let delta = std::array::from_fn(|i| position[i] - origin[i]);
    let frac = lattice.cart_to_frac(CartesianCoord(delta)).0;
    if frac.iter().any(|v| !v.is_finite() || v.abs() > 1e9) {
        return Err(PeriodicError::SearchLimit);
    }
    let cart = lattice
        .frac_to_cart(FractionalCoord(frac.map(|v| v.rem_euclid(1.0))))
        .0;
    let result = std::array::from_fn(|i| cart[i] + origin[i]);
    if result.iter().any(|v| !v.is_finite()) {
        return Err(PeriodicError::NonFiniteCoordinate);
    }
    Ok(result)
}

/// Incrementally unwrap atom positions in a fixed, fully periodic cell.
///
/// Each step uses the nearest image of each atom relative to its previous
/// wrapped position. The physical displacement between saved frames must be
/// unambiguous under that assumption. This does not reconstruct bonded
/// molecules or infer motion greater than half a cell between samples.
pub struct Unwrapper {
    cell: [[f64; 3]; 3],
    previous: Option<Vec<[f64; 3]>>,
    unwrapped: Vec<[f64; 3]>,
}

impl Unwrapper {
    pub fn new(cell: [[f64; 3]; 3]) -> Result<Self, PeriodicError> {
        Lattice::from_matrix(cell).map_err(|_| PeriodicError::InvalidCell)?;
        Ok(Self {
            cell,
            previous: None,
            unwrapped: Vec::new(),
        })
    }

    /// Returns the unwrapped frame. Failed updates leave state unchanged.
    pub fn push(&mut self, positions: &[[f64; 3]]) -> Result<&[[f64; 3]], PeriodicError> {
        if positions.iter().flatten().any(|v| !v.is_finite()) {
            return Err(PeriodicError::NonFiniteCoordinate);
        }
        if let Some(previous) = &self.previous {
            if previous.len() != positions.len() {
                return Err(PeriodicError::AtomCountMismatch);
            }
            let mut next = Vec::with_capacity(positions.len());
            for ((old, current), accumulated) in previous.iter().zip(positions).zip(&self.unwrapped)
            {
                let delta = minimum_image(self.cell, *old, *current)?;
                let point = std::array::from_fn(|i| accumulated[i] + delta[i]);
                if point.iter().any(|v| !v.is_finite()) {
                    return Err(PeriodicError::NonFiniteCoordinate);
                }
                next.push(point);
            }
            self.unwrapped = next;
        } else {
            self.unwrapped = positions.to_vec();
        }
        self.previous = Some(positions.to_vec());
        Ok(&self.unwrapped)
    }
}

/// Return the shortest Cartesian displacement from `from` to an image of `to`.
/// Cell rows are lattice vectors in Å. All three directions are periodic.
/// Ill-conditioned cells and excessive image searches fail explicitly.
pub fn minimum_image(
    cell: [[f64; 3]; 3],
    from: [f64; 3],
    to: [f64; 3],
) -> Result<[f64; 3], PeriodicError> {
    minimum_image_impl(cell, from, to, false).map(|(point, _)| point)
}

/// The ambiguity flag uses a relative squared-distance tolerance to account
/// for floating-point rounding. It describes geometric ties only.
pub(crate) fn minimum_image_with_ambiguity(
    cell: [[f64; 3]; 3],
    from: [f64; 3],
    to: [f64; 3],
) -> Result<([f64; 3], bool), PeriodicError> {
    minimum_image_impl(cell, from, to, true)
}

fn image_search_bounds(
    lattice: &Lattice,
    base: [f64; 3],
    radius: f64,
) -> Result<[(i32, i32); 3], PeriodicError> {
    let reciprocal = lattice.reciprocal_matrix();
    let mut bounds = [(0i32, 0i32); 3];
    let mut candidates = 1u64;
    for i in 0..3 {
        let norm = reciprocal[i].iter().map(|x| x * x).sum::<f64>().sqrt();
        let extent = radius * norm;
        if !extent.is_finite() || extent > 1000.0 {
            return Err(PeriodicError::SearchLimit);
        }
        let lo = (-extent - base[i]).floor() as i32 - 1;
        let hi = (extent - base[i]).ceil() as i32 + 1;
        candidates = candidates
            .checked_mul((hi - lo + 1) as u64)
            .ok_or(PeriodicError::SearchLimit)?;
        if candidates > 1_000_000 {
            return Err(PeriodicError::SearchLimit);
        }
        bounds[i] = (lo, hi);
    }
    Ok(bounds)
}

fn minimum_image_impl(
    cell: [[f64; 3]; 3],
    from: [f64; 3],
    to: [f64; 3],
    detect_ambiguity: bool,
) -> Result<([f64; 3], bool), PeriodicError> {
    if from.iter().chain(to.iter()).any(|x| !x.is_finite()) {
        return Err(PeriodicError::NonFiniteCoordinate);
    }
    let lattice = Lattice::from_matrix(cell).map_err(|_| PeriodicError::InvalidCell)?;
    let delta = std::array::from_fn(|i| to[i] - from[i]);
    if delta.iter().any(|x: &f64| !x.is_finite()) {
        return Err(PeriodicError::NonFiniteCoordinate);
    }
    let frac = lattice.cart_to_frac(CartesianCoord(delta)).0;
    // Large fractional components lose fractional precision under reduction.
    if frac.iter().any(|x| !x.is_finite() || x.abs() > 1e9) {
        return Err(PeriodicError::SearchLimit);
    }
    let base = frac.map(|x| x - x.round());
    let initial = lattice.frac_to_cart(FractionalCoord(base)).0;
    let radius = initial.iter().map(|x| x * x).sum::<f64>().sqrt();
    if !radius.is_finite() {
        return Err(PeriodicError::SearchLimit);
    }
    let bounds = image_search_bounds(&lattice, base, radius)?;
    // For a diagonal cell the axes are independent, so component-wise
    // fractional reduction is already the nearest image. Keep a margin near
    // half-cell ties, where the existing floating-point tie choice
    // is observable, and for every non-diagonal cell. The checks above still
    // enforce the same search limits before taking this fast path.
    if !detect_ambiguity
        && cell[0][1] == 0.0
        && cell[0][2] == 0.0
        && cell[1][0] == 0.0
        && cell[1][2] == 0.0
        && cell[2][0] == 0.0
        && cell[2][1] == 0.0
        && base.iter().all(|v| v.abs() < 0.49)
    {
        return Ok((initial, false));
    }
    let mut best = initial;
    let mut best_sq = radius * radius;
    let mut ambiguous = false;
    for a in bounds[0].0..=bounds[0].1 {
        for b in bounds[1].0..=bounds[1].1 {
            for c in bounds[2].0..=bounds[2].1 {
                if a == 0 && b == 0 && c == 0 {
                    continue;
                }
                let p = lattice
                    .frac_to_cart(FractionalCoord([
                        base[0] + f64::from(a),
                        base[1] + f64::from(b),
                        base[2] + f64::from(c),
                    ]))
                    .0;
                let sq = p.iter().map(|x| x * x).sum::<f64>();
                let margin = if detect_ambiguity {
                    32.0 * f64::EPSILON * sq.max(best_sq)
                } else {
                    0.0
                };
                if sq < best_sq - margin {
                    best = p;
                    best_sq = sq;
                    ambiguous = false;
                } else if (sq - best_sq).abs() <= margin {
                    ambiguous = true;
                    if sq < best_sq {
                        best = p;
                        best_sq = sq;
                    }
                }
            }
        }
    }
    Ok((best, ambiguous))
}
