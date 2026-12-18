//! Explicit mapping from mmCIF atom rows to trajectory frame positions.
use crate::Frame;
use chematic_mol::{MmcifSelection, MmcifStructure};
use std::collections::HashSet;

#[derive(Debug, Clone, PartialEq, Eq)]
pub enum TopologySelectionError {
    EmptySelection,
    InvalidSourceRow(usize),
    DuplicateSourceRow(usize),
    SelectedRowNotMapped(usize),
    AtomCountMismatch,
    NonFiniteValue,
    Analysis(crate::Error),
}

/// Validated mapping of a source selection into frame indices. `frame_to_row`
/// maps every frame atom to a zero-based `_atom_site` row in the supplied
/// structure. It may describe a subset of the structure but must not repeat
/// a row. This checks the mapping's shape, not chemical identity or whether
/// a trajectory actually has the asserted atom order.
#[derive(Debug, Clone)]
pub struct MappedSelection {
    frame_count: usize,
    source_rows: Vec<usize>,
    frame_indices: Vec<usize>,
}

impl MappedSelection {
    pub fn new(
        structure: &MmcifStructure,
        frame_to_row: &[usize],
        selection: &MmcifSelection,
    ) -> Result<Self, TopologySelectionError> {
        let source_count = structure.document().atom_ids.len();
        if selection.is_empty() {
            return Err(TopologySelectionError::EmptySelection);
        }
        let mut seen = HashSet::with_capacity(frame_to_row.len());
        for &row in frame_to_row {
            if row >= source_count {
                return Err(TopologySelectionError::InvalidSourceRow(row));
            }
            if !seen.insert(row) {
                return Err(TopologySelectionError::DuplicateSourceRow(row));
            }
        }
        for &row in selection.atom_indices() {
            if row >= source_count {
                return Err(TopologySelectionError::InvalidSourceRow(row));
            }
            if !seen.contains(&row) {
                return Err(TopologySelectionError::SelectedRowNotMapped(row));
            }
        }
        let (frame_indices, source_rows) = frame_to_row
            .iter()
            .copied()
            .enumerate()
            .filter(|(_, row)| selection.contains(*row))
            .unzip();
        Ok(Self {
            frame_count: frame_to_row.len(),
            source_rows,
            frame_indices,
        })
    }
    /// Selected indices in the order they appear in the frame.
    pub fn frame_indices(&self) -> &[usize] {
        &self.frame_indices
    }
    /// Corresponding mmCIF source rows, in frame order.
    pub fn source_rows(&self) -> &[usize] {
        &self.source_rows
    }

    /// Fit and score selected atoms between two full frames, returning the
    /// proper-rotation alignment and RMSD in Å. Atom order must be the same
    /// mapping for both frames; callers must unwrap periodic motion first.
    pub fn aligned_rmsd(
        &self,
        reference: &Frame,
        mobile: &Frame,
    ) -> Result<chematic_3d::AlignResult, TopologySelectionError> {
        if reference.positions.len() != self.frame_count
            || mobile.positions.len() != self.frame_count
        {
            return Err(TopologySelectionError::AtomCountMismatch);
        }
        crate::aligned_rmsd(&reference.positions, &mobile.positions, &self.frame_indices)
            .map_err(TopologySelectionError::Analysis)
    }

    /// Project a frame, preserving cell, step and time. Positions, velocities
    /// and forces are reordered consistently. No periodic unwrapping is done.
    pub fn project(&self, frame: &Frame) -> Result<Frame, TopologySelectionError> {
        fn project_vectors(
            data: &[[f64; 3]],
            count: usize,
            indices: &[usize],
        ) -> Result<Vec<[f64; 3]>, TopologySelectionError> {
            if data.len() != count {
                return Err(TopologySelectionError::AtomCountMismatch);
            }
            if data.iter().flatten().any(|v| !v.is_finite()) {
                return Err(TopologySelectionError::NonFiniteValue);
            }
            Ok(indices.iter().map(|&i| data[i]).collect())
        }
        if frame
            .cell
            .is_some_and(|cell| cell.iter().flatten().any(|x| !x.is_finite()))
            || frame.time_ps.is_some_and(|x| !x.is_finite())
        {
            return Err(TopologySelectionError::NonFiniteValue);
        }
        Ok(Frame {
            positions: project_vectors(&frame.positions, self.frame_count, &self.frame_indices)?,
            velocities: frame
                .velocities
                .as_deref()
                .map(|v| project_vectors(v, self.frame_count, &self.frame_indices))
                .transpose()?,
            forces: frame
                .forces
                .as_deref()
                .map(|v| project_vectors(v, self.frame_count, &self.frame_indices))
                .transpose()?,
            cell: frame.cell,
            time_ps: frame.time_ps,
            step: frame.step,
        })
    }
}
