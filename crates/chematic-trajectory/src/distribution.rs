//! Streaming histograms of explicit distance pairs or angle triples.
use crate::{Frame, periodic};

#[derive(Debug)]
#[non_exhaustive]
pub enum DistributionError {
    InvalidConfiguration,
    InvalidSelection,
    AtomCountMismatch,
    MissingCell,
    NonFiniteCoordinate,
    DegenerateAngle,
    NumericOverflow,
    Periodic(periodic::PeriodicError),
}
impl From<periodic::PeriodicError> for DistributionError {
    fn from(value: periodic::PeriodicError) -> Self {
        Self::Periodic(value)
    }
}

/// The middle index of each angle triple is its vertex. Repeated tuples count
/// repeatedly, allowing explicit caller-defined weighting.
#[derive(Debug, Clone)]
pub enum Observables {
    Distances(Vec<[usize; 2]>),
    Angles(Vec<[usize; 3]>),
}

/// Histogram counts, not a normalized probability density. Distance is in Å;
/// angle is in radians. Bins are half-open, including the first lower edge and
/// excluding the final upper edge. Out-of-range values are counted separately.
/// Floating-point rounding can affect which bin receives a value near an edge.
pub struct Distribution {
    atom_count: usize,
    observables: Observables,
    periodic: bool,
    lower: f64,
    upper: f64,
    counts: Vec<u64>,
    outside: u64,
    frames: u64,
}
impl Distribution {
    pub fn new(
        atom_count: usize,
        observables: Observables,
        periodic: bool,
        lower: f64,
        upper: f64,
        bins: usize,
        max_observables: usize,
    ) -> Result<Self, DistributionError> {
        if !lower.is_finite()
            || !upper.is_finite()
            || lower >= upper
            || !(upper - lower).is_finite()
            || bins == 0
            || bins > 100_000
        {
            return Err(DistributionError::InvalidConfiguration);
        }
        let valid = match &observables {
            Observables::Distances(rows) => {
                !rows.is_empty()
                    && rows.len() <= max_observables
                    && rows
                        .iter()
                        .all(|r| r[0] < atom_count && r[1] < atom_count && r[0] != r[1])
            }
            Observables::Angles(rows) => {
                !rows.is_empty()
                    && rows.len() <= max_observables
                    && rows.iter().all(|r| {
                        r.iter().all(|&i| i < atom_count)
                            && r[0] != r[1]
                            && r[1] != r[2]
                            && r[0] != r[2]
                    })
            }
        };
        if !valid {
            return Err(DistributionError::InvalidSelection);
        }
        Ok(Self {
            atom_count,
            observables,
            periodic,
            lower,
            upper,
            counts: vec![0; bins],
            outside: 0,
            frames: 0,
        })
    }
    pub fn counts(&self) -> &[u64] {
        &self.counts
    }
    pub fn outside(&self) -> u64 {
        self.outside
    }
    pub fn frames(&self) -> u64 {
        self.frames
    }
    /// Add a frame atomically: an invalid observation leaves all counts intact.
    pub fn push(&mut self, frame: &Frame) -> Result<(), DistributionError> {
        if frame.positions.len() != self.atom_count {
            return Err(DistributionError::AtomCountMismatch);
        }
        if frame.positions.iter().flatten().any(|v| !v.is_finite()) {
            return Err(DistributionError::NonFiniteCoordinate);
        }
        let cell = if self.periodic {
            Some(frame.cell.ok_or(DistributionError::MissingCell)?)
        } else {
            None
        };
        let vector = |from: usize, to: usize| -> Result<[f64; 3], DistributionError> {
            let a = frame.positions[from];
            let b = frame.positions[to];
            if let Some(cell) = cell {
                Ok(periodic::minimum_image(cell, a, b)?)
            } else {
                let v = std::array::from_fn(|i| b[i] - a[i]);
                if v.iter().any(|n| !n.is_finite()) {
                    return Err(DistributionError::NumericOverflow);
                }
                Ok(v)
            }
        };
        let mut next = self.counts.clone();
        let mut outside = self.outside;
        let mut record = |value: f64| -> Result<(), DistributionError> {
            if !value.is_finite() {
                return Err(DistributionError::NumericOverflow);
            }
            let count = if value < self.lower || value >= self.upper {
                &mut outside
            } else {
                let bin = (((value - self.lower) / (self.upper - self.lower)) * next.len() as f64)
                    as usize;
                let last = next.len() - 1;
                &mut next[bin.min(last)]
            };
            *count = count
                .checked_add(1)
                .ok_or(DistributionError::NumericOverflow)?;
            Ok(())
        };
        match &self.observables {
            Observables::Distances(rows) => {
                for &[a, b] in rows {
                    let v = vector(a, b)?;
                    record(v[0].hypot(v[1]).hypot(v[2]))?;
                }
            }
            Observables::Angles(rows) => {
                for &[a, b, c] in rows {
                    let x = vector(b, a)?;
                    let y = vector(b, c)?;
                    let nx = x[0].hypot(x[1]).hypot(x[2]);
                    let ny = y[0].hypot(y[1]).hypot(y[2]);
                    if !nx.is_finite() || !ny.is_finite() {
                        return Err(DistributionError::NumericOverflow);
                    }
                    if nx == 0.0 || ny == 0.0 {
                        return Err(DistributionError::DegenerateAngle);
                    }
                    let cosine: f64 = (0..3).map(|i| (x[i] / nx) * (y[i] / ny)).sum();
                    record(cosine.clamp(-1.0, 1.0).acos())?;
                }
            }
        }
        let frames = self
            .frames
            .checked_add(1)
            .ok_or(DistributionError::NumericOverflow)?;
        self.counts = next;
        self.outside = outside;
        self.frames = frames;
        Ok(())
    }
}
