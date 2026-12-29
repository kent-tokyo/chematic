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
    search: ImageSearch,
    previous: Option<Vec<[f64; 3]>>,
    unwrapped: Vec<[f64; 3]>,
}

impl Unwrapper {
    pub fn new(cell: [[f64; 3]; 3]) -> Result<Self, PeriodicError> {
        Ok(Self {
            search: ImageSearch::new(cell)?,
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
                let delta = self.search.minimum_image(*old, *current)?;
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

fn image_search_bounds(
    reciprocal_norms: [f64; 3],
    base: [f64; 3],
    radius: f64,
) -> Result<[(i32, i32); 3], PeriodicError> {
    let mut bounds = [(0i32, 0i32); 3];
    let mut candidates = 1u64;
    for i in 0..3 {
        let extent = radius * reciprocal_norms[i];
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

/// Return the shortest Cartesian displacement from `from` to an image of `to`.
/// Cell rows are lattice vectors in Å. All three directions are periodic.
/// Ill-conditioned cells and excessive image searches fail explicitly.
pub fn minimum_image(
    cell: [[f64; 3]; 3],
    from: [f64; 3],
    to: [f64; 3],
) -> Result<[f64; 3], PeriodicError> {
    // Coordinate errors take precedence over an invalid cell.
    require_finite(from, to)?;
    ImageSearch::new(cell)?.minimum_image(from, to)
}

/// The ambiguity flag uses a relative squared-distance tolerance to account
/// for floating-point rounding. It describes geometric ties only.
pub(crate) fn minimum_image_with_ambiguity(
    cell: [[f64; 3]; 3],
    from: [f64; 3],
    to: [f64; 3],
) -> Result<([f64; 3], bool), PeriodicError> {
    require_finite(from, to)?;
    let search = ImageSearch::new(cell)?;
    let reduced = search.reduce(from, to)?;
    search.search_images(&reduced, true)
}

fn require_finite(from: [f64; 3], to: [f64; 3]) -> Result<(), PeriodicError> {
    if from.iter().chain(to.iter()).any(|x| !x.is_finite()) {
        return Err(PeriodicError::NonFiniteCoordinate);
    }
    Ok(())
}

/// Fractional components this close to a half-cell tie always take the full
/// image search, because rounding can decide which image is nearest there.
const TIE_MARGIN: f64 = 1e-7;

/// Minimum-image searches in one cell, with the cell constants computed once.
pub(crate) struct ImageSearch {
    lattice: Lattice,
    reciprocal_norms: [f64; 3],
    diagonal: bool,
    /// No pair in this cell can exceed the image-search limits.
    within_limits: bool,
    /// Every lattice translation is at least this long.
    min_height: f64,
}

/// A displacement reduced to fractional components in [-0.5, 0.5].
struct Reduced {
    base: [f64; 3],
    cart: [f64; 3],
    sq: f64,
}

impl ImageSearch {
    pub(crate) fn new(cell: [[f64; 3]; 3]) -> Result<Self, PeriodicError> {
        let lattice = Lattice::from_matrix(cell).map_err(|_| PeriodicError::InvalidCell)?;
        let reciprocal_norms = lattice
            .reciprocal_matrix()
            .map(|row| row.iter().map(|x| x * x).sum::<f64>().sqrt());
        let diagonal = cell[0][1] == 0.0
            && cell[0][2] == 0.0
            && cell[1][0] == 0.0
            && cell[1][2] == 0.0
            && cell[2][0] == 0.0
            && cell[2][1] == 0.0;
        // A reduced displacement is at most half the sum of the cell lengths.
        let max_radius = cell
            .iter()
            .map(|row| row[0].hypot(row[1]).hypot(row[2]))
            .sum::<f64>();
        let within_limits = max_radius < 1e100
            && reciprocal_norms
                .iter()
                // The searched span is below 2 * extent + 5 images per axis.
                .all(|norm| 2.0 * max_radius * norm + 5.0 < 100.0);
        let min_height = reciprocal_norms
            .iter()
            .map(|norm| 1.0 / norm)
            .fold(f64::INFINITY, f64::min);
        Ok(Self {
            lattice,
            reciprocal_norms,
            diagonal,
            within_limits,
            min_height,
        })
    }

    fn reduce(&self, from: [f64; 3], to: [f64; 3]) -> Result<Reduced, PeriodicError> {
        require_finite(from, to)?;
        let delta: [f64; 3] = std::array::from_fn(|i| to[i] - from[i]);
        if delta.iter().any(|x| !x.is_finite()) {
            return Err(PeriodicError::NonFiniteCoordinate);
        }
        let frac = self.lattice.cart_to_frac(CartesianCoord(delta)).0;
        // Large fractional components lose fractional precision under reduction.
        if frac.iter().any(|x| !x.is_finite() || x.abs() > 1e9) {
            return Err(PeriodicError::SearchLimit);
        }
        let base = frac.map(|x| x - x.round());
        let cart = self.lattice.frac_to_cart(FractionalCoord(base)).0;
        let sq = cart.iter().map(|x| x * x).sum::<f64>();
        if !sq.is_finite() {
            return Err(PeriodicError::SearchLimit);
        }
        if !self.within_limits {
            image_search_bounds(self.reciprocal_norms, base, sq.sqrt())?;
        }
        Ok(Reduced { base, cart, sq })
    }

    /// Shortest displacement from `from` to an image of `to`.
    pub(crate) fn minimum_image(
        &self,
        from: [f64; 3],
        to: [f64; 3],
    ) -> Result<[f64; 3], PeriodicError> {
        let reduced = self.reduce(from, to)?;
        self.nearest(&reduced)
    }

    /// Like [`Self::minimum_image`], or `None` when the nearest image is
    /// certainly farther than `cutoff`. A returned displacement can still be
    /// slightly beyond the cutoff; the caller makes the final comparison.
    pub(crate) fn minimum_image_within(
        &self,
        from: [f64; 3],
        to: [f64; 3],
        cutoff: f64,
    ) -> Result<Option<[f64; 3]>, PeriodicError> {
        let reduced = self.reduce(from, to)?;
        // Any other image has a fractional component beyond 0.5 + TIE_MARGIN,
        // so it is farther than (0.5 + TIE_MARGIN) * min_height.
        if reduced.sq > cutoff * cutoff * (1.0 + 1e-9)
            && cutoff <= 0.5 * self.min_height
            && cutoff > 1e-100
            && reduced.base.iter().all(|v| v.abs() < 0.5 - TIE_MARGIN)
        {
            return Ok(None);
        }
        self.nearest(&reduced).map(Some)
    }

    fn nearest(&self, reduced: &Reduced) -> Result<[f64; 3], PeriodicError> {
        // For a diagonal cell the axes are independent, so component-wise
        // fractional reduction is already the nearest image. Keep a margin
        // near half-cell ties, where the existing floating-point tie choice
        // is observable, and for every non-diagonal cell.
        if self.diagonal && reduced.base.iter().all(|v| v.abs() < 0.49) {
            return Ok(reduced.cart);
        }
        // Another image differs by a lattice translation of at least
        // `min_height`, so none is nearer than a displacement below half of it.
        let safe = 0.49 * self.min_height;
        if reduced.sq < safe * safe {
            return Ok(reduced.cart);
        }
        self.search_images(reduced, false).map(|(point, _)| point)
    }

    fn search_images(
        &self,
        reduced: &Reduced,
        detect_ambiguity: bool,
    ) -> Result<([f64; 3], bool), PeriodicError> {
        let base = reduced.base;
        let bounds = image_search_bounds(self.reciprocal_norms, base, reduced.sq.sqrt())?;
        let radius = reduced.sq.sqrt();
        let mut best = reduced.cart;
        let mut best_sq = radius * radius;
        let mut ambiguous = false;
        for a in bounds[0].0..=bounds[0].1 {
            for b in bounds[1].0..=bounds[1].1 {
                for c in bounds[2].0..=bounds[2].1 {
                    if a == 0 && b == 0 && c == 0 {
                        continue;
                    }
                    let p = self
                        .lattice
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
}

#[cfg(test)]
mod image_search_tests {
    use super::*;

    #[test]
    fn cutoff_shortcut_agrees_with_the_full_search() {
        let mut state = 3_u64;
        let mut next = move || {
            state = state
                .wrapping_mul(6_364_136_223_846_793_005)
                .wrapping_add(1);
            (state >> 11) as f64 / (1_u64 << 53) as f64
        };
        let cells = [
            [[10.0, 0.0, 0.0], [0.0, 11.0, 0.0], [0.0, 0.0, 12.0]],
            [[10.0, 0.0, 0.0], [3.0, 9.0, 0.0], [1.0, 2.0, 8.0]],
            [[10.0, 0.0, 0.0], [9.0, 2.0, 0.0], [4.0, 1.0, 3.0]],
        ];
        for cell in cells {
            let search = ImageSearch::new(cell).unwrap();
            for _ in 0..2_000 {
                let from = std::array::from_fn(|_| (next() - 0.5) * 40.0);
                let to = std::array::from_fn(|_| (next() - 0.5) * 40.0);
                let full = minimum_image(cell, from, to).unwrap();
                assert_eq!(search.minimum_image(from, to).unwrap(), full);
                let distance = full[0].hypot(full[1]).hypot(full[2]);
                for cutoff in [0.5, 2.0, 4.0, distance, 20.0] {
                    match search.minimum_image_within(from, to, cutoff).unwrap() {
                        Some(found) => assert_eq!(found, full),
                        None => assert!(distance > cutoff, "{distance} {cutoff}"),
                    }
                }
            }
        }
    }
}
