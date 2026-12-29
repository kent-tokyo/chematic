//! Streaming radial distribution for fully periodic, three-dimensional cells.
use crate::{Frame, periodic};
use chematic_crystal::Lattice;
use std::collections::HashSet;

#[derive(Debug, Clone, PartialEq, Eq)]
#[non_exhaustive]
pub enum RdfError {
    InvalidConfiguration,
    InvalidSelection,
    TooManyPairs,
    AtomCountMismatch,
    MissingCell,
    InvalidCell,
    CutoffTooLarge,
    NonFiniteCoordinate,
    PeriodicSearch,
    NumericOverflow,
    NoFrames,
}

/// Per-bin RDF and cumulative mean number of selected B neighbors per A atom.
#[derive(Debug)]
pub struct RdfResult {
    pub bin_edges: Vec<f64>,
    pub counts: Vec<u64>,
    pub rdf: Vec<f64>,
    pub coordination: Vec<f64>,
    pub frame_count: u64,
}

/// Counts ordered A→B pairs, excluding self-pairs even when selections overlap.
/// Uses a per-frame ideal-gas normalization, accounting for varying cell volume.
/// Bins are [lower, upper); the cutoff itself is excluded. The caller must
/// ensure fixed atom correspondence and an appropriate homogeneous system.
pub struct RdfAccumulator {
    atom_count: usize,
    a: Vec<usize>,
    b: Vec<usize>,
    pair_count: usize,
    cutoff: f64,
    counts: Vec<u64>,
    frames: u64,
    pair_density_sum: f64,
}
impl RdfAccumulator {
    pub fn new(
        atom_count: usize,
        a: &[usize],
        b: &[usize],
        cutoff: f64,
        bins: usize,
        max_pairs_per_frame: usize,
    ) -> Result<Self, RdfError> {
        if !cutoff.is_finite() || cutoff <= 0. || bins == 0 || bins > 100_000 {
            return Err(RdfError::InvalidConfiguration);
        }
        let a_set: HashSet<_> = a.iter().copied().collect();
        let b_set: HashSet<_> = b.iter().copied().collect();
        if a.is_empty()
            || b.is_empty()
            || a_set.len() != a.len()
            || b_set.len() != b.len()
            || a.iter().chain(b).any(|&i| i >= atom_count)
        {
            return Err(RdfError::InvalidSelection);
        }
        let pair_count = a
            .len()
            .checked_mul(b.len())
            .and_then(|n| n.checked_sub(a_set.intersection(&b_set).count()))
            .ok_or(RdfError::NumericOverflow)?;
        if pair_count == 0 {
            return Err(RdfError::InvalidSelection);
        }
        if pair_count > max_pairs_per_frame {
            return Err(RdfError::TooManyPairs);
        }
        Ok(Self {
            atom_count,
            a: a.to_vec(),
            b: b.to_vec(),
            pair_count,
            cutoff,
            counts: vec![0; bins],
            frames: 0,
            pair_density_sum: 0.,
        })
    }

    /// Add a frame transactionally. A conservative cell-height bound ensures
    /// spherical shells through the cutoff fit within the minimum-image domain,
    /// including for skewed triclinic cells.
    pub fn push(&mut self, frame: &Frame) -> Result<(), RdfError> {
        if frame.positions.len() != self.atom_count {
            return Err(RdfError::AtomCountMismatch);
        }
        if frame.positions.iter().flatten().any(|v| !v.is_finite()) {
            return Err(RdfError::NonFiniteCoordinate);
        }
        let cell = frame.cell.ok_or(RdfError::MissingCell)?;
        let lattice = Lattice::from_matrix(cell).map_err(|_| RdfError::InvalidCell)?;
        let volume = lattice.volume();
        let reciprocal = lattice.reciprocal_matrix();
        let min_height = reciprocal
            .iter()
            .map(|r| 1. / r[0].hypot(r[1]).hypot(r[2]))
            .fold(f64::INFINITY, f64::min);
        if !volume.is_finite() || volume <= 0. || !min_height.is_finite() || min_height <= 0. {
            return Err(RdfError::InvalidCell);
        }
        if self.cutoff > min_height / 2. {
            return Err(RdfError::CutoffTooLarge);
        }
        let search = periodic::ImageSearch::new(cell).map_err(|_| RdfError::PeriodicSearch)?;
        let mut next = self.counts.clone();
        for &i in &self.a {
            for &j in &self.b {
                if i == j {
                    continue;
                }
                let Some(d) = search
                    .minimum_image_within(frame.positions[i], frame.positions[j], self.cutoff)
                    .map_err(|_| RdfError::PeriodicSearch)?
                else {
                    continue;
                };
                let distance = d[0].hypot(d[1]).hypot(d[2]);
                if distance < self.cutoff {
                    let bin = ((distance / self.cutoff) * self.counts.len() as f64) as usize;
                    if bin >= next.len() {
                        return Err(RdfError::NumericOverflow);
                    }
                    next[bin] = next[bin].checked_add(1).ok_or(RdfError::NumericOverflow)?;
                }
            }
        }
        let frames = self
            .frames
            .checked_add(1)
            .ok_or(RdfError::NumericOverflow)?;
        let density = self.pair_density_sum + self.pair_count as f64 / volume;
        if !density.is_finite() || density <= 0. {
            return Err(RdfError::NumericOverflow);
        }
        self.counts = next;
        self.frames = frames;
        self.pair_density_sum = density;
        Ok(())
    }
    pub fn result(&self) -> Result<RdfResult, RdfError> {
        if self.frames == 0 {
            return Err(RdfError::NoFrames);
        }
        let n = self.counts.len();
        let edges: Vec<f64> = (0..=n)
            .map(|i| self.cutoff * (i as f64 / n as f64))
            .collect();
        let mut rdf = Vec::with_capacity(n);
        let mut coordination = Vec::with_capacity(n);
        let mut cumulative = 0u64;
        for (i, &count) in self.counts.iter().enumerate() {
            let volume =
                (4. / 3.) * std::f64::consts::PI * (edges[i + 1].powi(3) - edges[i].powi(3));
            let expected = volume * self.pair_density_sum;
            if !expected.is_finite() || expected <= 0. {
                return Err(RdfError::NumericOverflow);
            }
            let value = count as f64 / expected;
            if !value.is_finite() {
                return Err(RdfError::NumericOverflow);
            }
            rdf.push(value);
            cumulative = cumulative
                .checked_add(count)
                .ok_or(RdfError::NumericOverflow)?;
            coordination.push(cumulative as f64 / self.frames as f64 / self.a.len() as f64);
        }
        Ok(RdfResult {
            bin_edges: edges,
            counts: self.counts.clone(),
            rdf,
            coordination,
            frame_count: self.frames,
        })
    }
}
