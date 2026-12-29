//! LAMMPS dump adapter with explicit length units and atom-ID ordering.
use crate::Frame;
use chematic_mol::{LammpsDumpError, LammpsDumpFrame, LammpsDumpParseLimits, LammpsDumpReader};
use std::io::BufRead;

#[derive(Debug)]
#[non_exhaustive]
pub enum LammpsTrajectoryError {
    Parse(LammpsDumpError),
    MissingId,
    InvalidId,
    AtomIdsChanged,
    MissingCoordinates,
    InvalidUnits,
    NonFiniteCoordinate,
}

/// Original metadata and columns remain available, in original file order.
pub struct LammpsTrajectoryFrame {
    pub frame: Frame,
    pub source: LammpsDumpFrame,
    /// IDs corresponding to the common frame's coordinates, in ascending order.
    pub atom_ids: Vec<u64>,
}

pub struct LammpsTrajectoryReader<R: BufRead> {
    reader: LammpsDumpReader<R>,
    length_to_angstrom: f64,
    ids: Option<Vec<u64>>,
    done: bool,
}

impl<R: BufRead> LammpsTrajectoryReader<R> {
    /// LAMMPS unit styles are not encoded in dumps. Supply the conversion
    /// from the input length unit to Å explicitly.
    pub fn new(
        reader: R,
        limits: LammpsDumpParseLimits,
        length_to_angstrom: f64,
    ) -> Result<Self, LammpsTrajectoryError> {
        if !length_to_angstrom.is_finite() || length_to_angstrom <= 0.0 {
            return Err(LammpsTrajectoryError::InvalidUnits);
        }
        Ok(Self {
            reader: LammpsDumpReader::with_limits(reader, limits),
            length_to_angstrom,
            ids: None,
            done: false,
        })
    }

    fn convert(
        &mut self,
        source: LammpsDumpFrame,
    ) -> Result<LammpsTrajectoryFrame, LammpsTrajectoryError> {
        let ids = source
            .column("id")
            .ok_or(LammpsTrajectoryError::MissingId)?;
        let positions = source
            .cartesian_positions()
            .ok_or(LammpsTrajectoryError::MissingCoordinates)?;
        let mut order = Vec::with_capacity(ids.len());
        for (index, id) in ids.into_iter().enumerate() {
            if !id.is_finite() || id < 1.0 || id >= 9_007_199_254_740_992.0 || id.fract() != 0.0 {
                return Err(LammpsTrajectoryError::InvalidId);
            }
            order.push((id as u64, index));
        }
        order.sort_unstable();
        if order.windows(2).any(|w| w[0].0 == w[1].0) {
            return Err(LammpsTrajectoryError::InvalidId);
        }
        let ids: Vec<_> = order.iter().map(|x| x.0).collect();
        if self.ids.as_ref().is_some_and(|prior| prior != &ids) {
            return Err(LammpsTrajectoryError::AtomIdsChanged);
        }
        let positions: Vec<[f64; 3]> = order
            .iter()
            .map(|&(_, i)| positions[i].map(|x| x * self.length_to_angstrom))
            .collect();
        if positions.iter().flatten().any(|x| !x.is_finite()) {
            return Err(LammpsTrajectoryError::NonFiniteCoordinate);
        }
        let b = &source.box_bounds;
        let [xy, xz, yz] = b.tilt.unwrap_or([0.; 3]);
        let s = self.length_to_angstrom;
        let cell = [
            [(b.hi[0] - b.lo[0]) * s, 0., 0.],
            [xy * s, (b.hi[1] - b.lo[1]) * s, 0.],
            [xz * s, yz * s, (b.hi[2] - b.lo[2]) * s],
        ];
        if cell.iter().flatten().any(|x| !x.is_finite()) {
            return Err(LammpsTrajectoryError::NonFiniteCoordinate);
        }
        self.ids = Some(ids.clone());
        Ok(LammpsTrajectoryFrame {
            frame: Frame {
                positions,
                velocities: None,
                forces: None,
                cell: Some(cell),
                time_ps: None,
                step: Some(source.timestep),
            },
            source,
            atom_ids: ids,
        })
    }
}

impl<R: BufRead> Iterator for LammpsTrajectoryReader<R> {
    type Item = Result<LammpsTrajectoryFrame, LammpsTrajectoryError>;
    fn next(&mut self) -> Option<Self::Item> {
        if self.done {
            return None;
        }
        let result = match self.reader.next()? {
            Ok(frame) => self.convert(frame),
            Err(e) => Err(LammpsTrajectoryError::Parse(e)),
        };
        if result.is_err() {
            self.done = true;
        }
        Some(result)
    }
}
