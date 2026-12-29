//! Bounded little-endian CHARMM-style DCD output.
use crate::dcd::{CellAngles, DcdFrame};
use std::io::{self, Write};

#[derive(Debug)]
#[non_exhaustive]
pub enum DcdWriteError {
    Invalid(&'static str),
    Limit,
    FrameCount,
    Io(io::Error),
    Failed,
}
/// Required output metadata and resource limits.
#[derive(Debug, Clone, Copy)]
pub struct DcdWriteOptions {
    pub atoms: usize,
    pub expected_frames: usize,
    pub has_cell: bool,
    pub first_step: i32,
    pub stride: i32,
    /// Simulation timestep in AKMA units (not ps).
    pub delta_akma: f32,
    pub max_atoms: usize,
    pub max_frames: usize,
    pub max_frame_bytes: usize,
}
/// A streaming writer with a declared frame count. Call `finish` to ensure
/// that count was written. An I/O error can leave partial output and poisons
/// the writer. Positions are rounded to f32; cell angles are cosine-encoded.
pub struct DcdWriter<W> {
    output: W,
    atoms: usize,
    expected: usize,
    frames: usize,
    has_cell: bool,
    max_frame_bytes: usize,
    failed: bool,
}
impl<W: Write> DcdWriter<W> {
    /// `delta_akma` is the simulation timestep in DCD's AKMA time unit;
    /// `stride` is the number of simulation steps between frames. No
    /// conversion from ps or physical time is inferred.
    pub fn new(mut output: W, options: DcdWriteOptions) -> Result<Self, DcdWriteError> {
        let DcdWriteOptions {
            atoms,
            expected_frames: expected,
            has_cell,
            first_step,
            stride,
            delta_akma,
            max_atoms,
            max_frames,
            max_frame_bytes,
        } = options;
        if atoms == 0
            || atoms > max_atoms
            || expected == 0
            || expected > max_frames
            || i32::try_from(atoms).is_err()
            || i32::try_from(expected).is_err()
        {
            return Err(DcdWriteError::Limit);
        }
        if stride <= 0 || first_step < 0 || !delta_akma.is_finite() || delta_akma <= 0. {
            return Err(DcdWriteError::Invalid("time metadata"));
        }
        let bytes = atoms.checked_mul(4).ok_or(DcdWriteError::Limit)?;
        let frame_len = bytes
            .checked_add(8)
            .and_then(|v| v.checked_mul(3))
            .and_then(|v| v.checked_add(if has_cell { 56 } else { 0 }))
            .ok_or(DcdWriteError::Limit)?;
        if bytes > i32::MAX as usize || frame_len > max_frame_bytes {
            return Err(DcdWriteError::Limit);
        }
        let mut header = Vec::with_capacity(196);
        fn int(data: &mut Vec<u8>, n: i32) {
            data.extend_from_slice(&n.to_le_bytes());
        }
        int(&mut header, 84);
        header.extend_from_slice(b"CORD");
        let mut words = [0i32; 20];
        words[0] = expected as i32;
        words[1] = first_step;
        words[2] = stride;
        words[9] = i32::from_le_bytes(delta_akma.to_le_bytes());
        words[10] = i32::from(has_cell);
        words[19] = 24;
        for w in words {
            int(&mut header, w);
        }
        int(&mut header, 84);
        int(&mut header, 84);
        int(&mut header, 1);
        let mut title = [b' '; 80];
        let label = b"Created by chematic";
        title[..label.len()].copy_from_slice(label);
        header.extend_from_slice(&title);
        int(&mut header, 84);
        int(&mut header, 4);
        int(&mut header, atoms as i32);
        int(&mut header, 4);
        debug_assert_eq!(header.len(), 196);
        output.write_all(&header).map_err(DcdWriteError::Io)?;
        Ok(Self {
            output,
            atoms,
            expected,
            frames: 0,
            has_cell,
            max_frame_bytes,
            failed: false,
        })
    }
    /// Write one frame. Invalid input is rejected before any frame bytes are
    /// written. The supplied raw cell, if present, uses cosine angles.
    pub fn write_frame(&mut self, frame: &DcdFrame) -> Result<(), DcdWriteError> {
        if self.failed {
            return Err(DcdWriteError::Failed);
        }
        if self.frames >= self.expected {
            return Err(DcdWriteError::FrameCount);
        }
        if frame.positions.len() != self.atoms || frame.raw_cell.is_some() != self.has_cell {
            return Err(DcdWriteError::Invalid("frame shape or cell presence"));
        }
        if self.has_cell {
            frame
                .cell_matrix(CellAngles::Cosines)
                .map_err(|_| DcdWriteError::Invalid("cell geometry"))?;
        }
        let size = self.atoms * 4;
        let capacity = (size + 8) * 3 + if self.has_cell { 56 } else { 0 };
        if capacity > self.max_frame_bytes {
            return Err(DcdWriteError::Limit);
        }
        let mut data = Vec::with_capacity(capacity);
        if let Some(cell) = frame.raw_cell {
            data.extend_from_slice(&48i32.to_le_bytes());
            for value in cell {
                data.extend_from_slice(&value.to_le_bytes());
            }
            data.extend_from_slice(&48i32.to_le_bytes());
        }
        for axis in 0..3 {
            data.extend_from_slice(&(size as i32).to_le_bytes());
            for point in &frame.positions {
                let v = point[axis] as f32;
                if !point[axis].is_finite() || !v.is_finite() {
                    return Err(DcdWriteError::Invalid("coordinate"));
                }
                data.extend_from_slice(&v.to_le_bytes());
            }
            data.extend_from_slice(&(size as i32).to_le_bytes());
        }
        if let Err(err) = self.output.write_all(&data) {
            self.failed = true;
            return Err(DcdWriteError::Io(err));
        }
        self.frames += 1;
        Ok(())
    }
    /// Validate the declared frame count and return the output; does not flush.
    pub fn finish(self) -> Result<W, DcdWriteError> {
        if self.failed {
            return Err(DcdWriteError::Failed);
        }
        if self.frames != self.expected {
            return Err(DcdWriteError::FrameCount);
        }
        Ok(self.output)
    }
}
