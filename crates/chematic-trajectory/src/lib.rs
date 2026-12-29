//! Streaming analysis of ordered molecular trajectory frames.
//!
//! Coordinates are in Å and time is in ps. Atom correspondence and any
//! periodic unwrapping are the caller's responsibility.
#![forbid(unsafe_code)]

pub mod bytes_io;
pub mod dcd;
pub mod dcd_index;
pub mod dcd_write;
pub mod distribution;
pub mod dlpoly;
pub mod dlpoly_stream;
pub mod gro;
pub mod gro_write;
pub mod lammps;
pub mod periodic;
pub mod periodic_contacts;
pub mod periodic_geometry;
pub mod rdf;
pub mod selection;
pub mod stream;
pub mod topology;
pub mod trr;
pub mod trr_index;
pub mod trr_write;
pub mod xdr;
pub mod xtc;
pub mod xtc_index;
pub mod xtc_write;
pub mod xyz;

/// One ordered frame. Positions and cell vectors are in Å, velocities in
/// Å/ps, and forces in kJ/(mol Å). Arrays follow the same atom ordering.
#[derive(Debug, Clone)]
pub struct Frame {
    pub positions: Vec<[f64; 3]>,
    pub velocities: Option<Vec<[f64; 3]>>,
    pub forces: Option<Vec<[f64; 3]>>,
    pub cell: Option<[[f64; 3]; 3]>,
    pub time_ps: Option<f64>,
    pub step: Option<i64>,
}

impl TryFrom<&chematic_3d::MDFrame> for Frame {
    type Error = Error;
    fn try_from(source: &chematic_3d::MDFrame) -> Result<Self, Error> {
        let positions: Vec<_> = source
            .coords
            .points
            .iter()
            .map(|p| [p.x, p.y, p.z])
            .collect();
        if positions.iter().flatten().any(|x| !x.is_finite()) {
            return Err(Error::NonFiniteCoordinate);
        }
        Ok(Self {
            positions,
            velocities: None,
            forces: None,
            cell: None,
            time_ps: None,
            step: Some(i64::try_from(source.step).map_err(|_| Error::NumericOverflow)?),
        })
    }
}

/// Rejected input for a trajectory analysis.
#[derive(Debug, Clone, PartialEq, Eq)]
#[non_exhaustive]
pub enum Error {
    EmptySelection,
    AtomCountMismatch,
    InvalidSelection,
    NonFiniteCoordinate,
    NoFrames,
    NumericOverflow,
    InvalidWeights,
}

fn validate(coords: &[[f64; 3]], count: usize, selection: &[usize]) -> Result<(), Error> {
    if coords.len() != count {
        return Err(Error::AtomCountMismatch);
    }
    if selection.is_empty() {
        return Err(Error::EmptySelection);
    }
    let mut seen = std::collections::HashSet::new();
    if selection.iter().any(|&i| i >= count || !seen.insert(i)) {
        return Err(Error::InvalidSelection);
    }
    if coords.iter().flatten().any(|x| !x.is_finite()) {
        return Err(Error::NonFiniteCoordinate);
    }
    Ok(())
}

/// RMSD after proper-rotation alignment on selected atoms. The returned
/// alignment can be applied to all coordinates with `chematic_3d`.
pub fn aligned_rmsd(
    reference: &[[f64; 3]],
    mobile: &[[f64; 3]],
    selection: &[usize],
) -> Result<chematic_3d::AlignResult, Error> {
    validate(reference, reference.len(), selection)?;
    validate(mobile, reference.len(), selection)?;
    let a: Vec<_> = selection.iter().map(|&i| reference[i]).collect();
    let b: Vec<_> = selection.iter().map(|&i| mobile[i]).collect();
    let result = chematic_3d::align_coords(&a, &b);
    if !result.rmsd.is_finite()
        || result.rotation.iter().flatten().any(|v| !v.is_finite())
        || result.translation.iter().any(|v| !v.is_finite())
    {
        return Err(Error::NumericOverflow);
    }
    Ok(result)
}

/// Weighted alignment on the selected atoms. `weights` are in selection
/// order and must be finite and strictly positive.
pub fn weighted_aligned_rmsd(
    reference: &[[f64; 3]],
    mobile: &[[f64; 3]],
    selection: &[usize],
    weights: &[f64],
) -> Result<chematic_3d::AlignResult, Error> {
    validate(reference, reference.len(), selection)?;
    validate(mobile, reference.len(), selection)?;
    if weights.len() != selection.len() || weights.iter().any(|w| !w.is_finite() || *w <= 0.) {
        return Err(Error::InvalidWeights);
    }
    let a: Vec<_> = selection.iter().map(|&i| reference[i]).collect();
    let b: Vec<_> = selection.iter().map(|&i| mobile[i]).collect();
    chematic_3d::align::align_coords_weighted(&a, &b, weights).map_err(|e| match e {
        chematic_3d::align::WeightedAlignError::InvalidWeight
        | chematic_3d::align::WeightedAlignError::LengthMismatch => Error::InvalidWeights,
        chematic_3d::align::WeightedAlignError::NonFiniteCoordinate => Error::NonFiniteCoordinate,
        chematic_3d::align::WeightedAlignError::Empty => Error::EmptySelection,
        chematic_3d::align::WeightedAlignError::NumericOverflow => Error::NumericOverflow,
        _ => Error::InvalidWeights,
    })
}

/// Fit on `fit_selection`, then measure RMSD on `measure_selection`.
/// Selections refer to the same ordered atoms in both coordinate arrays.
pub fn fitted_selection_rmsd(
    reference: &[[f64; 3]],
    mobile: &[[f64; 3]],
    fit_selection: &[usize],
    measure_selection: &[usize],
) -> Result<f64, Error> {
    validate(reference, reference.len(), measure_selection)?;
    validate(mobile, reference.len(), measure_selection)?;
    let alignment = aligned_rmsd(reference, mobile, fit_selection)?;
    let selected: Vec<_> = measure_selection.iter().map(|&i| mobile[i]).collect();
    let aligned = chematic_3d::apply_alignment(&selected, &alignment);
    let targets: Vec<_> = measure_selection.iter().map(|&i| reference[i]).collect();
    let value = chematic_3d::rmsd_no_align(&targets, &aligned);
    if !value.is_finite() {
        return Err(Error::NumericOverflow);
    }
    Ok(value)
}

/// Online per-atom positional fluctuations. Frames must already be aligned
/// or unwrapped as appropriate for the intended physical interpretation.
pub struct RmsfAccumulator {
    count: u64,
    mean: Vec<[f64; 3]>,
    m2: Vec<f64>,
}

impl RmsfAccumulator {
    pub fn new(atom_count: usize) -> Self {
        Self {
            count: 0,
            mean: vec![[0.0; 3]; atom_count],
            m2: vec![0.0; atom_count],
        }
    }
    /// Add a complete frame. Rejected frames do not alter the accumulator.
    pub fn push(&mut self, positions: &[[f64; 3]]) -> Result<(), Error> {
        if positions.len() != self.mean.len() {
            return Err(Error::AtomCountMismatch);
        }
        if positions.iter().flatten().any(|x| !x.is_finite()) {
            return Err(Error::NonFiniteCoordinate);
        }
        let n = self.count.checked_add(1).ok_or(Error::NumericOverflow)?;
        let mut mean = self.mean.clone();
        let mut m2 = self.m2.clone();
        for (i, p) in positions.iter().enumerate() {
            for (axis, &value) in p.iter().enumerate() {
                let delta = value - mean[i][axis];
                mean[i][axis] += delta / n as f64;
                m2[i] += delta * (value - mean[i][axis]);
            }
        }
        if mean.iter().flatten().any(|x| !x.is_finite()) || m2.iter().any(|x| !x.is_finite()) {
            return Err(Error::NumericOverflow);
        }
        self.mean = mean;
        self.m2 = m2;
        self.count = n;
        Ok(())
    }
    pub fn frame_count(&self) -> u64 {
        self.count
    }
    /// Mean of the input frames in their supplied coordinate system. Align or
    /// unwrap frames first when that is required for physical interpretation.
    pub fn mean_positions(&self) -> Result<&[[f64; 3]], Error> {
        if self.count == 0 {
            return Err(Error::NoFrames);
        }
        Ok(&self.mean)
    }
    /// Population RMSF, in the same units as the input coordinates.
    pub fn rmsf(&self) -> Result<Vec<f64>, Error> {
        if self.count == 0 {
            return Err(Error::NoFrames);
        }
        Ok(self
            .m2
            .iter()
            .map(|v| (v / self.count as f64).max(0.0).sqrt())
            .collect())
    }
}
