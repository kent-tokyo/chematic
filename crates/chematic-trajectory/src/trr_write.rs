//! Bounded TRR output in single or double precision.
use crate::trr::TrrFrame;
use std::io::{self, Write};

#[derive(Debug, Clone, Copy)]
pub enum Precision {
    Single,
    Double,
}
impl Precision {
    fn width(self) -> usize {
        match self {
            Self::Single => 4,
            Self::Double => 8,
        }
    }
}
#[derive(Debug)]
pub enum TrrWriteError {
    Invalid(&'static str),
    Limit,
    AtomCountChanged,
    Io(io::Error),
    Failed,
}

/// Writes full frames to `output`. Invalid frames do not write bytes. An I/O
/// error can leave a partial frame and permanently disables this writer.
/// Input units follow `TrrFrame`; coordinate and cell values are converted from
/// Å to nm. Single precision rounds to f32 and rejects nonfinite conversions.
pub struct TrrWriter<W> {
    output: W,
    precision: Precision,
    max_atoms: usize,
    max_frames: usize,
    max_frame_bytes: usize,
    max_total_bytes: u64,
    bytes: u64,
    frames: usize,
    atom_count: Option<usize>,
    failed: bool,
}
impl<W: Write> TrrWriter<W> {
    pub fn new(
        output: W,
        precision: Precision,
        max_atoms: usize,
        max_frames: usize,
        max_frame_bytes: usize,
        max_total_bytes: u64,
    ) -> Self {
        Self {
            output,
            precision,
            max_atoms,
            max_frames,
            max_frame_bytes,
            max_total_bytes,
            bytes: 0,
            frames: 0,
            atom_count: None,
            failed: false,
        }
    }
    /// Recover the underlying writer after the caller has handled any errors.
    pub fn into_inner(self) -> W {
        self.output
    }
    fn frame_atoms(&self, frame: &TrrFrame) -> Result<usize, TrrWriteError> {
        let vectors = [&frame.positions, &frame.velocities, &frame.forces];
        let atoms = vectors
            .iter()
            .find_map(|v| v.as_ref().map(Vec::len))
            .ok_or(TrrWriteError::Invalid("no atom vectors"))?;
        if atoms == 0 || atoms > self.max_atoms {
            return Err(TrrWriteError::Limit);
        }
        if self.atom_count.is_some_and(|n| n != atoms) {
            return Err(TrrWriteError::AtomCountChanged);
        }
        if vectors
            .iter()
            .filter_map(|v| v.as_ref())
            .any(|v| v.len() != atoms)
        {
            return Err(TrrWriteError::Invalid("vector lengths"));
        }
        Ok(atoms)
    }

    fn block_sizes(&self, frame: &TrrFrame, atoms: usize) -> Result<[usize; 10], TrrWriteError> {
        let width = self.precision.width();
        let matrix_bytes = 9 * width;
        let vector_bytes = atoms
            .checked_mul(3)
            .and_then(|v| v.checked_mul(width))
            .ok_or(TrrWriteError::Limit)?;
        let size = |present: bool, bytes: usize| if present { bytes } else { 0 };
        Ok([
            0,
            0,
            size(frame.cell.is_some(), matrix_bytes),
            size(frame.virial.is_some(), matrix_bytes),
            size(frame.pressure.is_some(), matrix_bytes),
            0,
            0,
            size(frame.positions.is_some(), vector_bytes),
            size(frame.velocities.is_some(), vector_bytes),
            size(frame.forces.is_some(), vector_bytes),
        ])
    }

    pub fn write_frame(&mut self, frame: &TrrFrame) -> Result<(), TrrWriteError> {
        if self.failed {
            return Err(TrrWriteError::Failed);
        }
        if self.frames >= self.max_frames {
            return Err(TrrWriteError::Limit);
        }
        let atoms = self.frame_atoms(frame)?;
        let width = self.precision.width();
        let blocks = self.block_sizes(frame, atoms)?;
        let length = blocks
            .iter()
            .try_fold(76 + 2 * width, |a: usize, &b| a.checked_add(b))
            .ok_or(TrrWriteError::Limit)?;
        let bytes = self
            .bytes
            .checked_add(u64::try_from(length).map_err(|_| TrrWriteError::Limit)?)
            .ok_or(TrrWriteError::Limit)?;
        if length > self.max_frame_bytes
            || bytes > self.max_total_bytes
            || i32::try_from(atoms).is_err()
            || blocks.iter().any(|&v| i32::try_from(v).is_err())
        {
            return Err(TrrWriteError::Limit);
        }
        let data = encode_frame(frame, &blocks, atoms, length, self.precision)?;
        if let Err(err) = self.output.write_all(&data) {
            self.failed = true;
            return Err(TrrWriteError::Io(err));
        }
        self.bytes = bytes;
        self.frames += 1;
        self.atom_count = Some(atoms);
        Ok(())
    }
}

fn encode_frame(
    frame: &TrrFrame,
    blocks: &[usize; 10],
    atoms: usize,
    length: usize,
    precision: Precision,
) -> Result<Vec<u8>, TrrWriteError> {
        let mut data = Vec::with_capacity(length);
        fn integer(out: &mut Vec<u8>, value: i32) {
            out.extend_from_slice(&value.to_be_bytes());
        }
        fn real(out: &mut Vec<u8>, v: f64, precision: Precision) -> Result<(), TrrWriteError> {
            if !v.is_finite() {
                return Err(TrrWriteError::Invalid("nonfinite value"));
            }
            match precision {
                Precision::Single => {
                    let v = v as f32;
                    if !v.is_finite() {
                        return Err(TrrWriteError::Invalid("single precision overflow"));
                    }
                    out.extend_from_slice(&v.to_be_bytes());
                }
                Precision::Double => out.extend_from_slice(&v.to_be_bytes()),
            }
            Ok(())
        }
        integer(&mut data, 1993);
        integer(&mut data, 13);
        integer(&mut data, 12);
        data.extend_from_slice(b"GMX_trn_file");
        for &size in blocks {
            integer(&mut data, size as i32);
        }
        integer(&mut data, atoms as i32);
        integer(&mut data, frame.step);
        integer(&mut data, 0);
        real(&mut data, frame.time_ps, precision)?;
        real(&mut data, frame.lambda, precision)?;
        for (matrix, scale) in [
            (&frame.cell, 0.1),
            (&frame.virial, 1.),
            (&frame.pressure, 1.),
        ] {
            if let Some(matrix) = matrix {
                for row in matrix {
                    for &v in row {
                        real(&mut data, v * scale, precision)?;
                    }
                }
            }
        }
        for (vector, scale) in [
            (&frame.positions, 0.1),
            (&frame.velocities, 0.1),
            (&frame.forces, 1.),
        ] {
            if let Some(vector) = vector {
                for row in vector {
                    for &v in row {
                        real(&mut data, v * scale, precision)?;
                    }
                }
            }
        }
        debug_assert_eq!(data.len(), length);
        Ok(data)
}
