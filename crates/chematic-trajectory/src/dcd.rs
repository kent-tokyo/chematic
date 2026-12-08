//! Bounded DCD reader for 32-bit Fortran records without fixed atoms.
use std::io::{self, Read};

#[derive(Debug)]
pub enum DcdError {
    Io(io::Error),
    Truncated,
    Invalid(&'static str),
    Limit,
    Unsupported(&'static str),
}
/// Byte order used by the source DCD records.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum DcdByteOrder {
    Little,
    Big,
}
impl DcdByteOrder {
    fn i32(self, b: [u8; 4]) -> i32 {
        match self {
            Self::Little => i32::from_le_bytes(b),
            Self::Big => i32::from_be_bytes(b),
        }
    }
    fn f32(self, b: [u8; 4]) -> f32 {
        match self {
            Self::Little => f32::from_le_bytes(b),
            Self::Big => f32::from_be_bytes(b),
        }
    }
    fn f64(self, b: [u8; 8]) -> f64 {
        match self {
            Self::Little => f64::from_le_bytes(b),
            Self::Big => f64::from_be_bytes(b),
        }
    }
}

/// Original DCD control record and its byte order.
///
/// DCD writers vary in their interpretation of time fields. The two step
/// fields are exposed as stored, without validating their meaning or inferring
/// a physical time unit. The original 84-byte record remains available for
/// callers that know the producer's convention.
#[derive(Debug, Clone)]
pub struct DcdHeader {
    raw: [u8; 84],
    byte_order: DcdByteOrder,
}
impl DcdHeader {
    /// Original record bytes, beginning with the four-byte `CORD` tag.
    pub fn raw(&self) -> &[u8; 84] {
        &self.raw
    }
    pub fn byte_order(&self) -> DcdByteOrder {
        self.byte_order
    }
    /// First step as stored in the control record; not a derived timestamp.
    pub fn first_step(&self) -> i32 {
        self.byte_order.i32(self.raw[8..12].try_into().unwrap())
    }
    /// Saved-frame step interval as stored; it is not required to be positive.
    pub fn step_interval(&self) -> i32 {
        self.byte_order.i32(self.raw[12..16].try_into().unwrap())
    }
}

/// Raw cell parameters are retained because DCD angle conventions vary by writer.
#[derive(Debug)]
pub struct DcdFrame {
    pub positions: Vec<[f64; 3]>,
    pub raw_cell: Option<[f64; 6]>,
}

/// Explicit interpretation of DCD unit-cell angles. Writers use both forms.
#[derive(Debug, Clone, Copy)]
pub enum CellAngles {
    Degrees,
    Cosines,
}

impl DcdFrame {
    /// Convert `[A, gamma, B, beta, alpha, C]` to lattice vectors in Å.
    /// No convention is inferred from the values.
    pub fn cell_matrix(&self, convention: CellAngles) -> Result<Option<[[f64; 3]; 3]>, DcdError> {
        let Some(v) = self.raw_cell else {
            return Ok(None);
        };
        let angle = |value: f64| -> Result<f64, DcdError> {
            match convention {
                CellAngles::Degrees if (0.0..180.0).contains(&value) && value > 0.0 => Ok(value),
                CellAngles::Cosines if (-1.0..=1.0).contains(&value) => {
                    Ok(value.acos().to_degrees())
                }
                _ => Err(DcdError::Invalid("cell angle")),
            }
        };
        let lattice = chematic_crystal::Lattice::from_parameters(
            v[0],
            v[2],
            v[5],
            angle(v[4])?,
            angle(v[3])?,
            angle(v[1])?,
        )
        .map_err(|_| DcdError::Invalid("cell geometry"))?;
        Ok(Some(lattice.matrix()))
    }
    /// Project to a common frame using the caller's cell convention.
    pub fn to_frame(&self, convention: CellAngles) -> Result<crate::Frame, DcdError> {
        Ok(crate::Frame {
            positions: self.positions.clone(),
            velocities: None,
            forces: None,
            cell: self.cell_matrix(convention)?,
            time_ps: None,
            step: None,
        })
    }
}
pub struct DcdReader<R> {
    inner: R,
    endian: DcdByteOrder,
    atoms: usize,
    frames: usize,
    index: usize,
    has_cell: bool,
    header: DcdHeader,
    remaining: u64,
    budget: u64,
    done: bool,
}
impl<R: Read> DcdReader<R> {
    pub fn new(
        mut inner: R,
        max_bytes: u64,
        max_atoms: usize,
        max_frames: usize,
    ) -> Result<Self, DcdError> {
        let mut first = [0; 4];
        if max_bytes < 4 {
            return Err(DcdError::Limit);
        }
        inner.read_exact(&mut first).map_err(read_error)?;
        let endian = if i32::from_le_bytes(first) == 84 {
            DcdByteOrder::Little
        } else if i32::from_be_bytes(first) == 84 {
            DcdByteOrder::Big
        } else {
            return Err(DcdError::Invalid("header marker"));
        };
        let mut r = Self {
            inner,
            endian,
            atoms: 0,
            frames: 0,
            index: 0,
            has_cell: false,
            header: DcdHeader {
                raw: [0; 84],
                byte_order: endian,
            },
            remaining: max_bytes - 4,
            budget: max_bytes,
            done: false,
        };
        let mut header = [0u8; 84];
        r.exact(&mut header)?;
        if &header[..4] != b"CORD" || r.int()? != 84 {
            return Err(DcdError::Invalid("header"));
        }
        let word = |i: usize| endian.i32(header[4 + i * 4..8 + i * 4].try_into().unwrap());
        r.frames = usize::try_from(word(0)).map_err(|_| DcdError::Invalid("frame count"))?;
        if r.frames > max_frames {
            return Err(DcdError::Limit);
        }
        if word(8) != 0 {
            return Err(DcdError::Unsupported("fixed atoms"));
        }
        let charmm = word(19) != 0;
        if charmm && word(11) != 0 {
            return Err(DcdError::Unsupported("four-dimensional coordinates"));
        }
        r.has_cell = charmm && word(10) != 0;
        r.header.raw = header;
        r.read_title_and_atoms(max_atoms)?;
        Ok(r)
    }
    /// Source control record, retained without interpreting its time units.
    pub fn header(&self) -> &DcdHeader {
        &self.header
    }

    fn read_title_and_atoms(&mut self, max_atoms: usize) -> Result<(), DcdError> {
        let title_size =
            usize::try_from(self.int()?).map_err(|_| DcdError::Invalid("title size"))?;
        if !(4..=1_000_004).contains(&title_size) || (title_size - 4) % 80 != 0 {
            return Err(DcdError::Invalid("title size"));
        }
        let mut title = vec![0; title_size];
        self.exact(&mut title)?;
        let title_count = self.endian.i32(title[..4].try_into().unwrap());
        if title_count < 0
            || title_count as usize != (title_size - 4) / 80
            || self.int()? != title_size as i32
        {
            return Err(DcdError::Invalid("title record"));
        }
        if self.int()? != 4 {
            return Err(DcdError::Invalid("atom marker"));
        }
        self.atoms = usize::try_from(self.int()?).map_err(|_| DcdError::Invalid("atom count"))?;
        if self.atoms == 0 || self.atoms > max_atoms {
            return Err(DcdError::Limit);
        }
        if self.int()? != 4 {
            return Err(DcdError::Invalid("atom trailer"));
        }
        Ok(())
    }
    /// Bytes consumed from the beginning of this reader.
    pub fn consumed(&self) -> u64 {
        self.budget - self.remaining
    }
    fn exact(&mut self, data: &mut [u8]) -> Result<(), DcdError> {
        if data.len() as u64 > self.remaining {
            return Err(DcdError::Limit);
        }
        self.inner.read_exact(data).map_err(read_error)?;
        self.remaining -= data.len() as u64;
        Ok(())
    }
    fn int(&mut self) -> Result<i32, DcdError> {
        let mut b = [0; 4];
        self.exact(&mut b)?;
        Ok(self.endian.i32(b))
    }
    fn frame(&mut self) -> Result<DcdFrame, DcdError> {
        let raw_cell = if self.has_cell {
            if self.int()? != 48 {
                return Err(DcdError::Invalid("cell marker"));
            }
            let mut data = [0; 48];
            self.exact(&mut data)?;
            if self.int()? != 48 {
                return Err(DcdError::Invalid("cell trailer"));
            }
            let mut cell = [0.; 6];
            for (i, v) in cell.iter_mut().enumerate() {
                *v = self.endian.f64(data[i * 8..i * 8 + 8].try_into().unwrap());
            }
            if cell.iter().any(|v| !v.is_finite()) {
                return Err(DcdError::Invalid("nonfinite cell"));
            }
            Some(cell)
        } else {
            None
        };
        let size = self.atoms.checked_mul(4).ok_or(DcdError::Limit)?;
        if size > i32::MAX as usize || size as u64 > self.remaining {
            return Err(DcdError::Limit);
        }
        let mut positions = vec![[0.; 3]; self.atoms];
        for axis in 0..3 {
            if self.int()? != size as i32 {
                return Err(DcdError::Invalid("coordinate marker"));
            }
            let mut bytes = vec![0; size];
            self.exact(&mut bytes)?;
            if self.int()? != size as i32 {
                return Err(DcdError::Invalid("coordinate trailer"));
            }
            for (i, point) in positions.iter_mut().enumerate() {
                point[axis] =
                    f64::from(self.endian.f32(bytes[i * 4..i * 4 + 4].try_into().unwrap()));
                if !point[axis].is_finite() {
                    return Err(DcdError::Invalid("nonfinite coordinate"));
                }
            }
        }
        Ok(DcdFrame {
            positions,
            raw_cell,
        })
    }
}
fn read_error(e: io::Error) -> DcdError {
    if e.kind() == io::ErrorKind::UnexpectedEof {
        DcdError::Truncated
    } else {
        DcdError::Io(e)
    }
}
impl<R: Read> Iterator for DcdReader<R> {
    type Item = Result<DcdFrame, DcdError>;
    fn next(&mut self) -> Option<Self::Item> {
        if self.done || self.index == self.frames {
            return None;
        }
        let result = self.frame();
        if result.is_err() {
            self.done = true;
        } else {
            self.index += 1;
        }
        Some(result)
    }
}
