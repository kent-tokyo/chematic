//! Bounded GROMACS XTC trajectory reading.
use crate::xdr::{XdrError, XdrReader};
use std::io::Read;

#[derive(Debug)]
#[non_exhaustive]
pub enum XtcError {
    Xdr(XdrError),
    Invalid(&'static str),
    Limit,
    AtomCountChanged,
}
impl From<XdrError> for XtcError {
    fn from(value: XdrError) -> Self {
        Self::Xdr(value)
    }
}

/// An XTC frame and its source-specific coordinate precision.
#[derive(Debug)]
pub struct XtcFrame {
    pub frame: crate::Frame,
    /// Compressed integer units per nanometre. `None` for the raw-float
    /// encoding used by frames with at most nine atoms.
    pub precision_per_nm: Option<f64>,
}

/// Atom count, step, time (ps) and cell (Å) of one frame.
type FrameHeader = (usize, i32, f64, [[f64; 3]; 3]);

pub struct XtcReader<R> {
    input: XdrReader<R>,
    max_atoms: usize,
    max_frames: usize,
    frames: usize,
    atoms: Option<usize>,
    done: bool,
}
impl<R: Read> XtcReader<R> {
    pub fn new(reader: R, max_bytes: u64, max_atoms: usize, max_frames: usize) -> Self {
        Self {
            input: XdrReader::new(reader, max_bytes),
            max_atoms,
            max_frames,
            frames: 0,
            atoms: None,
            done: false,
        }
    }
    /// Bytes consumed since reader construction.
    pub fn consumed(&self) -> u64 {
        self.input.consumed()
    }
    /// Validate the frame header through the coordinate count.
    fn header(&mut self, magic: i32) -> Result<FrameHeader, XtcError> {
        if magic != 1995 {
            return Err(XtcError::Invalid("magic"));
        }
        let atoms =
            usize::try_from(self.input.i32()?).map_err(|_| XtcError::Invalid("atom count"))?;
        if atoms == 0 || atoms > self.max_atoms {
            return Err(XtcError::Limit);
        }
        if self.atoms.is_some_and(|n| n != atoms) {
            return Err(XtcError::AtomCountChanged);
        }
        let step = self.input.i32()?;
        let time = self.input.real(4)?;
        if !time.is_finite() {
            return Err(XtcError::Invalid("time"));
        }
        let mut cell = [[0.; 3]; 3];
        for value in cell.iter_mut().flatten() {
            *value = self.input.real(4)? * 10.;
            if !value.is_finite() {
                return Err(XtcError::Invalid("cell"));
            }
        }
        let count = usize::try_from(self.input.i32()?)
            .map_err(|_| XtcError::Invalid("coordinate count"))?;
        if count != atoms {
            return Err(XtcError::Invalid("coordinate count"));
        }
        Ok((atoms, step, time, cell))
    }
    fn frame(&mut self, magic: i32) -> Result<XtcFrame, XtcError> {
        let (atoms, step, time, cell) = self.header(magic)?;
        if atoms > 9 {
            let (positions, precision) = compressed(&mut self.input, atoms)?;
            self.atoms = Some(atoms);
            return Ok(XtcFrame {
                precision_per_nm: Some(precision),
                frame: crate::Frame {
                    positions,
                    velocities: None,
                    forces: None,
                    cell: Some(cell),
                    time_ps: Some(time),
                    step: Some(i64::from(step)),
                },
            });
        }
        let mut positions = Vec::with_capacity(atoms);
        for _ in 0..atoms {
            let mut point = [0.; 3];
            for value in &mut point {
                *value = self.input.real(4)? * 10.;
                if !value.is_finite() {
                    return Err(XtcError::Invalid("coordinate"));
                }
            }
            positions.push(point);
        }
        self.atoms = Some(atoms);
        Ok(XtcFrame {
            precision_per_nm: None,
            frame: crate::Frame {
                positions,
                velocities: None,
                forces: None,
                cell: Some(cell),
                time_ps: Some(time),
                step: Some(i64::from(step)),
            },
        })
    }
}

const MAGIC: [u32; 73] = [
    0, 0, 0, 0, 0, 0, 0, 0, 0, 8, 10, 12, 16, 20, 25, 32, 40, 50, 64, 80, 101, 128, 161, 203, 256,
    322, 406, 512, 645, 812, 1024, 1290, 1625, 2048, 2580, 3250, 4096, 5060, 6501, 8192, 10321,
    13003, 16384, 20642, 26007, 32768, 41285, 52015, 65536, 82570, 104031, 131072, 165140, 208063,
    262144, 330280, 416127, 524287, 660561, 832255, 1048576, 1321122, 1664510, 2097152, 2642245,
    3329021, 4194304, 5284491, 6658042, 8388607, 10568983, 13316085, 16777216,
];

struct Bits<'a> {
    data: &'a [u8],
    position: usize,
}
impl Bits<'_> {
    fn read(&mut self, n: usize) -> Result<u32, XtcError> {
        if n > 32
            || self
                .position
                .checked_add(n)
                .is_none_or(|end| end > self.data.len() * 8)
        {
            return Err(XtcError::Invalid("truncated bitstream"));
        }
        if n == 0 {
            return Ok(0);
        }
        // Up to 39 bits (7 offset + 32) from an 8-byte big-endian window.
        let byte = self.position / 8;
        let window = match self.data.get(byte..byte + 8) {
            Some(full) => u64::from_be_bytes(full.try_into().expect("8 bytes")),
            None => {
                let mut tail = [0u8; 8];
                tail[..self.data.len() - byte].copy_from_slice(&self.data[byte..]);
                u64::from_be_bytes(tail)
            }
        };
        let word = window << (self.position % 8);
        self.position += n;
        Ok((word >> (64 - n)) as u32)
    }
    /// `n` (at most 64) bits read as bytes, least significant byte first,
    /// from one 16-byte window; `None` near the end of the payload.
    fn ints_window(&mut self, n: usize) -> Option<u64> {
        let byte = self.position / 8;
        let window = self.data.get(byte..byte + 16)?;
        let w = u128::from_be_bytes(window.try_into().expect("16 bytes")) << (self.position % 8);
        let (full, rest) = (n / 8, n % 8);
        let mut value = if full == 0 {
            0
        } else {
            // Bytes b0, b1, ... are the top bits in stream order; b0 is the
            // least significant byte of the result.
            ((w >> (128 - 8 * full)) as u64).swap_bytes() >> (64 - 8 * full)
        };
        if rest > 0 {
            value |= (((w << (8 * full)) >> (128 - rest)) as u64) << (8 * full);
        }
        self.position += n;
        Some(value)
    }
    fn ints(&mut self, mut n: usize, sizes: [u32; 3]) -> Result<[i64; 3], XtcError> {
        // Bytes come least significant first. Most frames fit 64 bits,
        // where division is far cheaper than on u128.
        if n <= 64 {
            let mut value = match self.ints_window(n) {
                Some(v) => v,
                None => {
                    let mut value = 0u64;
                    let mut shift = 0;
                    while n > 0 {
                        let take = n.min(8);
                        value |= u64::from(self.read(take)?) << shift;
                        shift += 8;
                        n -= take;
                    }
                    value
                }
            };
            if value <= u64::from(u32::MAX) {
                // 32-bit division is cheaper; typical run-length groups fit.
                let mut v = value as u32;
                let z = v % sizes[2];
                v /= sizes[2];
                let y = v % sizes[1];
                v /= sizes[1];
                if v >= sizes[0] {
                    return Err(XtcError::Invalid("packed coordinates"));
                }
                return Ok([i64::from(v), i64::from(y), i64::from(z)]);
            }
            let [sx, sy, sz] = sizes.map(u64::from);
            let z = value % sz;
            value /= sz;
            let y = value % sy;
            value /= sy;
            if value >= sx {
                return Err(XtcError::Invalid("packed coordinates"));
            }
            return Ok([value as i64, y as i64, z as i64]);
        }
        let mut value = 0u128;
        let mut shift = 0;
        while n > 0 {
            let take = n.min(8);
            value |= u128::from(self.read(take)?) << shift;
            shift += 8;
            n -= take;
        }
        let z = value % u128::from(sizes[2]);
        value /= u128::from(sizes[2]);
        let y = value % u128::from(sizes[1]);
        value /= u128::from(sizes[1]);
        if value >= u128::from(sizes[0]) {
            return Err(XtcError::Invalid("packed coordinates"));
        }
        Ok([value as i64, y as i64, z as i64])
    }
}

struct PackedHeader {
    precision: f64,
    min: [i64; 3],
    size: [u32; 3],
    small: usize,
    payload: Vec<u8>,
}
fn read_packed_header<R: Read>(input: &mut XdrReader<R>) -> Result<PackedHeader, XtcError> {
    let (precision, min, size, small) = packed_parameters(input)?;
    let length = compressed_length(input)?;
    let payload = input.opaque(length, MAX_PAYLOAD)?;
    Ok(PackedHeader {
        precision,
        min,
        size,
        small,
        payload,
    })
}
type PackedParameters = (f64, [i64; 3], [u32; 3], usize);
fn packed_parameters<R: Read>(input: &mut XdrReader<R>) -> Result<PackedParameters, XtcError> {
    let precision = input.real(4)?;
    if !precision.is_finite() || precision <= 0. {
        return Err(XtcError::Invalid("precision"));
    }
    let mut min = [0i64; 3];
    let mut max = [0i64; 3];
    for x in &mut min {
        *x = i64::from(input.i32()?);
    }
    for x in &mut max {
        *x = i64::from(input.i32()?);
    }
    let mut size = [0u32; 3];
    for i in 0..3 {
        size[i] = u32::try_from(max[i] - min[i] + 1)
            .map_err(|_| XtcError::Invalid("coordinate range"))?;
        if size[i] == 0 {
            return Err(XtcError::Invalid("coordinate range"));
        }
    }
    let small = usize::try_from(input.i32()?).map_err(|_| XtcError::Invalid("small index"))?;
    if !(9..MAGIC.len()).contains(&small) {
        return Err(XtcError::Invalid("small index"));
    }
    Ok((precision, min, size, small))
}
const MAX_PAYLOAD: usize = 256 * 1024 * 1024;
fn compressed_length<R: Read>(input: &mut XdrReader<R>) -> Result<usize, XtcError> {
    let length =
        usize::try_from(input.i32()?).map_err(|_| XtcError::Invalid("compressed length"))?;
    if length as u64 > input.remaining_budget() || length > MAX_PAYLOAD {
        return Err(XtcError::Limit);
    }
    Ok(length)
}

fn compressed<R: Read>(
    input: &mut XdrReader<R>,
    atoms: usize,
) -> Result<(Vec<[f64; 3]>, f64), XtcError> {
    let PackedHeader {
        precision,
        min,
        size,
        mut small,
        payload,
    } = read_packed_header(input)?;
    let mut bits = Bits {
        data: &payload,
        position: 0,
    };
    let separate = size.iter().any(|&s| s > 0x00ff_ffff);
    let widths = size.map(|s| 32 - s.leading_zeros() as usize);
    let product = size.iter().fold(1u128, |v, &s| v * u128::from(s));
    let total = 128 - product.leading_zeros() as usize;
    let mut result = Vec::with_capacity(atoms);
    let mut run = 0usize;
    while result.len() < atoms {
        let mut base = if separate {
            [
                i64::from(bits.read(widths[0])?),
                i64::from(bits.read(widths[1])?),
                i64::from(bits.read(widths[2])?),
            ]
        } else {
            bits.ints(total, size)?
        };
        for i in 0..3 {
            if base[i] >= i64::from(size[i]) {
                return Err(XtcError::Invalid("coordinate range"));
            }
            base[i] += min[i];
        }
        let mut change = 0i32;
        if bits.read(1)? != 0 {
            let code = bits.read(5)? as usize;
            change = (code % 3) as i32 - 1;
            run = code - code % 3;
        }
        if result.len() + 1 + run / 3 > atoms {
            return Err(XtcError::Invalid("run length"));
        }
        let output = |p: [i64; 3]| p.map(|x| x as f64 * 10. / precision);
        if run == 0 {
            result.push(output(base));
        } else {
            let mut prev = base;
            for i in 0..run / 3 {
                let n = i64::from(MAGIC[small]);
                let mut next = bits.ints(small, [MAGIC[small]; 3])?;
                for j in 0..3 {
                    next[j] += prev[j] - n / 2;
                }
                if i == 0 {
                    std::mem::swap(&mut next, &mut prev);
                    result.push(output(prev));
                } else {
                    prev = next;
                }
                result.push(output(next));
            }
        }
        small =
            usize::try_from(small as i32 + change).map_err(|_| XtcError::Invalid("small index"))?;
        if !(9..MAGIC.len()).contains(&small) {
            return Err(XtcError::Invalid("small index"));
        }
    }
    if result.iter().flatten().any(|x| !x.is_finite()) {
        return Err(XtcError::Invalid("coordinate"));
    }
    Ok((result, precision))
}
impl<R: Read> XtcReader<R> {
    /// Read one frame with the precision stored by its original XTC encoding.
    /// Calls may be mixed with `Iterator::next`; each call advances one frame.
    pub fn next_with_metadata(&mut self) -> Option<Result<XtcFrame, XtcError>> {
        if self.done {
            return None;
        }
        let magic = match self.input.first_i32() {
            Ok(Some(v)) => v,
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
            return Some(Err(XtcError::Limit));
        }
        let result = self.frame(magic);
        if result.is_err() {
            self.done = true;
        } else {
            self.frames += 1;
        }
        Some(result)
    }
}

impl<R: Read + std::io::Seek> XtcReader<R> {
    /// Advance one frame without decoding its coordinates. The header,
    /// compressed-stream parameters, payload length and zero padding are
    /// checked; the packed coordinate bitstream is skipped by seeking.
    /// Callers stop at the first `None` or error.
    pub(crate) fn skip_frame(&mut self) -> Option<Result<(), XtcError>> {
        let magic = match self.input.first_i32() {
            Ok(Some(v)) => v,
            Ok(None) => return None,
            Err(e) => return Some(Err(e.into())),
        };
        let result = if self.frames >= self.max_frames {
            Err(XtcError::Limit)
        } else {
            self.skip_body(magic)
        };
        self.frames += 1;
        Some(result)
    }
    fn skip_body(&mut self, magic: i32) -> Result<(), XtcError> {
        let (atoms, ..) = self.header(magic)?;
        if atoms > 9 {
            packed_parameters(&mut self.input)?;
            let length = compressed_length(&mut self.input)?;
            self.input.skip_opaque(length)?;
        } else {
            for _ in 0..atoms * 3 {
                if !self.input.real(4)?.is_finite() {
                    return Err(XtcError::Invalid("coordinate"));
                }
            }
        }
        self.atoms = Some(atoms);
        Ok(())
    }
}

impl<R: Read> Iterator for XtcReader<R> {
    type Item = Result<crate::Frame, XtcError>;
    fn next(&mut self) -> Option<Self::Item> {
        self.next_with_metadata().map(|r| r.map(|f| f.frame))
    }
}
