//! Atom-index projection of individual frames and frame streams.

use crate::{Error, Frame};
use std::collections::HashSet;

/// A validated, ordered selection against a fixed number of input atoms.
///
/// Indices are zero-based and output atoms follow the order supplied here.
/// The caller must ensure the same atom ordering in every input frame; this
/// type does not establish chemical identity or unwrap periodic coordinates.
#[derive(Debug, Clone)]
pub struct AtomSelection {
    atom_count: usize,
    indices: Vec<usize>,
}

impl AtomSelection {
    pub fn new(atom_count: usize, indices: Vec<usize>) -> Result<Self, Error> {
        if indices.is_empty() {
            return Err(Error::EmptySelection);
        }
        let mut seen = HashSet::with_capacity(indices.len());
        if indices.iter().any(|&i| i >= atom_count || !seen.insert(i)) {
            return Err(Error::InvalidSelection);
        }
        Ok(Self {
            atom_count,
            indices,
        })
    }

    pub fn indices(&self) -> &[usize] {
        &self.indices
    }

    /// Project all per-atom arrays in the same order, retaining cell, time,
    /// and step. Malformed lengths or non-finite frame values are rejected.
    pub fn project(&self, frame: &Frame) -> Result<Frame, Error> {
        project_frame(frame, self.atom_count, &self.indices).map_err(|fault| match fault {
            ProjectionFault::AtomCount => Error::AtomCountMismatch,
            ProjectionFault::NonFinite => Error::NonFiniteCoordinate,
        })
    }

    /// Project one input frame at a time without collecting the trajectory.
    /// Input and projection errors remain distinguishable. The iterator does
    /// not stop automatically after an error; the caller decides whether the
    /// input reader can safely continue.
    pub fn frames<I, E>(self, input: I) -> SelectedFrames<I>
    where
        I: Iterator<Item = Result<Frame, E>>,
    {
        SelectedFrames {
            selection: self,
            input,
        }
    }
}

#[derive(Debug, PartialEq, Eq)]
#[non_exhaustive]
pub enum SelectionStreamError<E> {
    Input(E),
    Projection(Error),
}

pub struct SelectedFrames<I> {
    selection: AtomSelection,
    input: I,
}

impl<I, E> Iterator for SelectedFrames<I>
where
    I: Iterator<Item = Result<Frame, E>>,
{
    type Item = Result<Frame, SelectionStreamError<E>>;

    fn next(&mut self) -> Option<Self::Item> {
        self.input.next().map(|frame| {
            let frame = frame.map_err(SelectionStreamError::Input)?;
            self.selection
                .project(&frame)
                .map_err(SelectionStreamError::Projection)
        })
    }
}

pub(crate) enum ProjectionFault {
    AtomCount,
    NonFinite,
}

/// Reorder the per-atom arrays of a frame by `indices`, checking cell and time,
/// then positions, velocities and forces. `count` is the required atom count.
pub(crate) fn project_frame(
    frame: &Frame,
    count: usize,
    indices: &[usize],
) -> Result<Frame, ProjectionFault> {
    let select = |data: &[[f64; 3]]| -> Result<Vec<[f64; 3]>, ProjectionFault> {
        if data.len() != count {
            return Err(ProjectionFault::AtomCount);
        }
        if data.iter().flatten().any(|value| !value.is_finite()) {
            return Err(ProjectionFault::NonFinite);
        }
        Ok(indices.iter().map(|&i| data[i]).collect())
    };
    if frame
        .cell
        .is_some_and(|cell| cell.iter().flatten().any(|x| !x.is_finite()))
        || frame.time_ps.is_some_and(|time| !time.is_finite())
    {
        return Err(ProjectionFault::NonFinite);
    }
    Ok(Frame {
        positions: select(&frame.positions)?,
        velocities: frame.velocities.as_deref().map(select).transpose()?,
        forces: frame.forces.as_deref().map(select).transpose()?,
        cell: frame.cell,
        time_ps: frame.time_ps,
        step: frame.step,
    })
}
