//! Streaming GROMACS TRR frames. See GROMACS `trrio.cpp` and the XDR format.
use crate::xdr::{XdrError, XdrReader};
use std::io::Read;

#[derive(Debug)]
#[non_exhaustive]
pub enum TrrError {
    Xdr(XdrError),
    Invalid(&'static str),
    Limit,
    AtomCountChanged,
}
impl From<XdrError> for TrrError {
    fn from(value: XdrError) -> Self {
        Self::Xdr(value)
    }
}

/// Units are Å, Å/ps and kJ/(mol nm) for positions, velocities and forces.
/// Virial and pressure are retained in the units stored by GROMACS.
#[derive(Debug)]
pub struct TrrFrame {
    pub positions: Option<Vec<[f64; 3]>>,
    pub velocities: Option<Vec<[f64; 3]>>,
    pub forces: Option<Vec<[f64; 3]>>,
    pub cell: Option<[[f64; 3]; 3]>,
    pub virial: Option<[[f64; 3]; 3]>,
    pub pressure: Option<[[f64; 3]; 3]>,
    pub step: i32,
    pub time_ps: f64,
    pub lambda: f64,
}

impl TrrFrame {
    /// Convert a common positional frame to TRR units. A step and time are
    /// required; `lambda` is supplied explicitly because the common frame does
    /// not contain it. Virial and pressure are absent because the common frame
    /// does not carry them. Force components change from kJ/(mol Å) to
    /// kJ/(mol nm). The caller retains the original frame on failure.
    pub fn from_frame(frame: &crate::Frame, lambda: f64) -> Result<Self, TrrError> {
        let n = frame.positions.len();
        if n == 0 {
            return Err(TrrError::Invalid("empty positions"));
        }
        let step = frame
            .step
            .and_then(|value| i32::try_from(value).ok())
            .ok_or(TrrError::Invalid("missing or out-of-range step"))?;
        let time_ps = frame
            .time_ps
            .filter(|value| value.is_finite())
            .ok_or(TrrError::Invalid("missing or nonfinite time"))?;
        if !lambda.is_finite() {
            return Err(TrrError::Invalid("nonfinite lambda"));
        }
        for values in [&frame.velocities, &frame.forces].into_iter().flatten() {
            if values.len() != n {
                return Err(TrrError::Invalid("vector lengths"));
            }
        }
        if frame
            .positions
            .iter()
            .flatten()
            .any(|value| !value.is_finite())
            || frame
                .velocities
                .iter()
                .flatten()
                .flatten()
                .any(|value| !value.is_finite())
            || frame
                .cell
                .iter()
                .flatten()
                .flatten()
                .any(|value| !value.is_finite())
        {
            return Err(TrrError::Invalid("nonfinite coordinate, velocity or cell"));
        }
        let forces = frame.forces.as_ref().map(|values| {
            values
                .iter()
                .map(|row| row.map(|value| value * 10.0))
                .collect::<Vec<_>>()
        });
        if forces
            .iter()
            .flatten()
            .flatten()
            .any(|value| !value.is_finite())
        {
            return Err(TrrError::Invalid("nonfinite or overflowed force"));
        }
        Ok(Self {
            positions: Some(frame.positions.clone()),
            velocities: frame.velocities.clone(),
            forces,
            cell: frame.cell,
            virial: None,
            pressure: None,
            step,
            time_ps,
            lambda,
        })
    }

    /// Project positional frames to the common representation. Convert forces
    /// from kJ/(mol nm) to kJ/(mol Å); virial, pressure and lambda remain on
    /// the original TRR frame.
    pub fn to_frame(&self) -> Option<crate::Frame> {
        Some(crate::Frame {
            positions: self.positions.clone()?,
            velocities: self.velocities.clone(),
            forces: self.forces.as_ref().map(|values| {
                values
                    .iter()
                    .map(|v| [v[0] * 0.1, v[1] * 0.1, v[2] * 0.1])
                    .collect()
            }),
            cell: self.cell,
            time_ps: Some(self.time_ps),
            step: Some(i64::from(self.step)),
        })
    }
}

fn validate_layout(sizes: [usize; 10], atoms: usize, budget: u64) -> Result<usize, TrrError> {
    if [sizes[0], sizes[1], sizes[5], sizes[6]]
        .iter()
        .any(|&s| s != 0)
    {
        return Err(TrrError::Invalid("unsupported legacy blocks"));
    }
    let scalar_count = atoms.checked_mul(3).ok_or(TrrError::Limit)?;
    let width = if sizes[2] != 0 {
        sizes[2] / 9
    } else {
        [sizes[7], sizes[8], sizes[9]]
            .into_iter()
            .find(|&s| s != 0)
            .ok_or(TrrError::Invalid("missing precision"))?
            / scalar_count
    };
    if ![4, 8].contains(&width) {
        return Err(TrrError::Invalid("precision"));
    }
    let vector_size = atoms
        .checked_mul(3)
        .and_then(|x| x.checked_mul(width))
        .ok_or(TrrError::Limit)?;
    if sizes[2..5].iter().any(|&s| s != 0 && s != 9 * width)
        || sizes[7..10].iter().any(|&s| s != 0 && s != vector_size)
    {
        return Err(TrrError::Invalid("inconsistent block size"));
    }
    let data_bytes = sizes
        .iter()
        .try_fold(0usize, |a, &b| a.checked_add(b))
        .ok_or(TrrError::Limit)?;
    let required = data_bytes
        .checked_add(8 + 2 * width)
        .ok_or(TrrError::Limit)?;
    if required as u64 > budget {
        return Err(TrrError::Limit);
    }
    Ok(width)
}

pub struct TrrReader<R> {
    xdr: XdrReader<R>,
    max_atoms: usize,
    max_frames: usize,
    frames: usize,
    atom_count: Option<usize>,
    last_precision_bytes: Option<usize>,
    done: bool,
}
impl<R: Read> TrrReader<R> {
    pub fn new(reader: R, max_bytes: u64, max_atoms: usize, max_frames: usize) -> Self {
        Self {
            xdr: XdrReader::new(reader, max_bytes),
            max_atoms,
            max_frames,
            frames: 0,
            atom_count: None,
            last_precision_bytes: None,
            done: false,
        }
    }
    /// Number of bytes consumed since construction.
    pub fn consumed(&self) -> u64 {
        self.xdr.consumed()
    }
    /// Width of real numbers in the last successfully read frame: 4 or 8.
    /// Before the first frame, this returns `None`.
    pub fn last_precision_bytes(&self) -> Option<usize> {
        self.last_precision_bytes
    }
    fn header(&mut self, magic: i32) -> Result<([usize; 10], usize, usize), TrrError> {
        if magic != 1993 {
            return Err(TrrError::Invalid("magic"));
        }
        let string_capacity = self.xdr.i32()?;
        let length = self.xdr.i32()?;
        if string_capacity != 13 || length != 12 || self.xdr.opaque(12, 256)? != b"GMX_trn_file" {
            return Err(TrrError::Invalid("version"));
        }
        let mut sizes = [0usize; 10];
        for size in &mut sizes {
            *size = usize::try_from(self.xdr.i32()?)
                .map_err(|_| TrrError::Invalid("negative block size"))?;
        }
        let atoms = usize::try_from(self.xdr.i32()?)
            .map_err(|_| TrrError::Invalid("negative atom count"))?;
        if atoms == 0 || atoms > self.max_atoms {
            return Err(TrrError::Limit);
        }
        if self.atom_count.is_some_and(|n| n != atoms) {
            return Err(TrrError::AtomCountChanged);
        }
        let width = validate_layout(sizes, atoms, self.xdr.remaining_budget())?;
        Ok((sizes, atoms, width))
    }
    fn frame(&mut self, magic: i32) -> Result<TrrFrame, TrrError> {
        let (sizes, atoms, width) = self.header(magic)?;
        let step = self.xdr.i32()?;
        let _nre = self.xdr.i32()?;
        let time_ps = self.xdr.real(width)?;
        let lambda = self.xdr.real(width)?;
        if !time_ps.is_finite() || !lambda.is_finite() {
            return Err(TrrError::Invalid("nonfinite metadata"));
        }
        let mut block = |n: usize, scale: f64| -> Result<Option<Vec<[f64; 3]>>, TrrError> {
            if n == 0 {
                return Ok(None);
            }
            let mut values = Vec::with_capacity(n);
            for _ in 0..n {
                let mut v = [0.; 3];
                for x in &mut v {
                    *x = self.xdr.real(width)? * scale;
                    if !x.is_finite() {
                        return Err(TrrError::Invalid("nonfinite value"));
                    }
                }
                values.push(v);
            }
            Ok(Some(values))
        };
        let mut matrix = |size: usize, scale: f64| -> Result<Option<[[f64; 3]; 3]>, TrrError> {
            Ok(block(if size == 0 { 0 } else { 3 }, scale)?.map(|v| [v[0], v[1], v[2]]))
        };
        let cell = matrix(sizes[2], 10.)?;
        let virial = matrix(sizes[3], 1.)?;
        let pressure = matrix(sizes[4], 1.)?;
        let positions = block(if sizes[7] == 0 { 0 } else { atoms }, 10.)?;
        let velocities = block(if sizes[8] == 0 { 0 } else { atoms }, 10.)?;
        let forces = block(if sizes[9] == 0 { 0 } else { atoms }, 1.)?;
        self.atom_count = Some(atoms);
        self.last_precision_bytes = Some(width);
        Ok(TrrFrame {
            positions,
            velocities,
            forces,
            cell,
            virial,
            pressure,
            step,
            time_ps,
            lambda,
        })
    }
}
impl<R: Read> Iterator for TrrReader<R> {
    type Item = Result<TrrFrame, TrrError>;
    fn next(&mut self) -> Option<Self::Item> {
        if self.done {
            return None;
        }
        let magic = match self.xdr.first_i32() {
            Ok(Some(m)) => m,
            Ok(None) => {
                self.done = true;
                return None;
            }
            Err(e) => {
                self.done = true;
                return Some(Err(e.into()));
            }
        };
        if self.frames >= self.max_frames {
            self.done = true;
            return Some(Err(TrrError::Limit));
        }
        let frame = self.frame(magic);
        if frame.is_err() {
            self.done = true;
        } else {
            self.frames += 1;
        }
        Some(frame)
    }
}
