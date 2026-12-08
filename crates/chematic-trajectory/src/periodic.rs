//! Checked minimum-image displacement for fully periodic cells.
use chematic_crystal::{CartesianCoord, FractionalCoord, Lattice};

#[derive(Debug, Clone, PartialEq, Eq)]
pub enum PeriodicError {
    InvalidCell,
    NonFiniteCoordinate,
    SearchLimit,
}

/// Return the shortest Cartesian displacement from `from` to an image of `to`.
/// Cell rows are lattice vectors in Å. All three directions are periodic.
/// Ill-conditioned cells and excessive image searches fail explicitly.
pub fn minimum_image(
    cell: [[f64; 3]; 3],
    from: [f64; 3],
    to: [f64; 3],
) -> Result<[f64; 3], PeriodicError> {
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
    let mut best = initial;
    let mut best_sq = radius * radius;
    for a in bounds[0].0..=bounds[0].1 {
        for b in bounds[1].0..=bounds[1].1 {
            for c in bounds[2].0..=bounds[2].1 {
                let p = lattice
                    .frac_to_cart(FractionalCoord([
                        base[0] + f64::from(a),
                        base[1] + f64::from(b),
                        base[2] + f64::from(c),
                    ]))
                    .0;
                let sq = p.iter().map(|x| x * x).sum::<f64>();
                if sq < best_sq {
                    best = p;
                    best_sq = sq;
                }
            }
        }
    }
    Ok(best)
}
