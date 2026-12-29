//! Bounded XTC output with explicit coordinate precision.
use crate::Frame;
use std::io::{self, Write};

#[derive(Debug)]
#[non_exhaustive]
pub enum XtcWriteError {
    Invalid(&'static str),
    Limit,
    AtomCountChanged,
    Io(io::Error),
    Failed,
}
#[derive(Debug, Clone, Copy)]
pub struct XtcWriteOptions {
    /// Integer quantization units per nm for frames of 10 or more atoms.
    pub precision: f32,
    pub max_atoms: usize,
    pub max_frames: usize,
    pub max_frame_bytes: usize,
    pub max_total_bytes: u64,
}
/// Positions and cell are in Å, time is ps. Frames with <=9 atoms use XTC's
/// uncompressed float representation; larger frames use quantized coordinates.
/// Velocities are rejected rather than discarded. I/O errors poison the writer.
pub struct XtcWriter<W> {
    output: W,
    options: XtcWriteOptions,
    frames: usize,
    atoms: Option<usize>,
    bytes: u64,
    failed: bool,
}
fn int(out: &mut Vec<u8>, x: i32) {
    out.extend_from_slice(&x.to_be_bytes());
}
fn real(out: &mut Vec<u8>, x: f64) -> Result<(), XtcWriteError> {
    let v = x as f32;
    if !x.is_finite() || !v.is_finite() {
        return Err(XtcWriteError::Invalid("float range"));
    }
    out.extend_from_slice(&v.to_be_bytes());
    Ok(())
}
struct BitWriter {
    data: Vec<u8>,
    position: usize,
}
impl BitWriter {
    fn new(bytes: usize) -> Self {
        Self {
            data: vec![0; bytes],
            position: 0,
        }
    }
    fn write(&mut self, value: u32, bits: usize) {
        for i in (0..bits).rev() {
            let bit = (value >> i) & 1;
            self.data[self.position / 8] |= (bit as u8) << (7 - self.position % 8);
            self.position += 1;
        }
    }
    fn packed(&mut self, value: u128, mut bits: usize) {
        let mut shift = 0;
        while bits > 0 {
            let width = bits.min(8);
            self.write(((value >> shift) & ((1u128 << width) - 1)) as u32, width);
            shift += 8;
            bits -= width;
        }
    }
}
struct Quantized {
    points: Vec<[i32; 3]>,
    min: [i32; 3],
    max: [i32; 3],
    sizes: [u32; 3],
    widths: [usize; 3],
    bits: usize,
    separate: bool,
}
fn quantize(positions: &[[f64; 3]], precision: f32) -> Result<Quantized, XtcWriteError> {
    let mut points = Vec::with_capacity(positions.len());
    let mut min = [i32::MAX; 3];
    let mut max = [i32::MIN; 3];
    for point in positions {
        let mut out = [0i32; 3];
        for axis in 0..3 {
            let scaled = (point[axis] * 0.1 * f64::from(precision)).round();
            if !scaled.is_finite() || scaled < f64::from(i32::MIN) || scaled > f64::from(i32::MAX) {
                return Err(XtcWriteError::Invalid("quantized coordinate range"));
            }
            out[axis] = scaled as i32;
            min[axis] = min[axis].min(out[axis]);
            max[axis] = max[axis].max(out[axis]);
        }
        points.push(out);
    }
    let mut sizes = [0u32; 3];
    for i in 0..3 {
        sizes[i] = u32::try_from(i64::from(max[i]) - i64::from(min[i]) + 1)
            .map_err(|_| XtcWriteError::Invalid("coordinate range"))?;
    }
    let separate = sizes.iter().any(|&v| v > 0x00ff_ffff);
    let widths = sizes.map(|v| 32 - v.leading_zeros() as usize);
    let product = sizes.iter().fold(1u128, |a, &v| a * u128::from(v));
    let bits = if separate {
        widths.iter().sum()
    } else {
        128 - product.leading_zeros() as usize
    };
    Ok(Quantized {
        points,
        min,
        max,
        sizes,
        widths,
        bits,
        separate,
    })
}
fn compressed(q: &Quantized, payload_len: usize) -> Vec<u8> {
    let mut bits = BitWriter::new(payload_len);
    for point in &q.points {
        let value: [u32; 3] =
            std::array::from_fn(|i| (i64::from(point[i]) - i64::from(q.min[i])) as u32);
        if q.separate {
            for (&v, &width) in value.iter().zip(&q.widths) {
                bits.write(v, width);
            }
        } else {
            let packed = (u128::from(value[0]) * u128::from(q.sizes[1]) + u128::from(value[1]))
                * u128::from(q.sizes[2])
                + u128::from(value[2]);
            bits.packed(packed, q.bits);
        }
        bits.write(0, 1); // no delta run; standard absolute-coordinate encoding
    }
    bits.data
}
fn encode_frame(
    frame: &Frame,
    q: Option<Quantized>,
    payload: usize,
    length: usize,
    precision: f32,
) -> Result<Vec<u8>, XtcWriteError> {
    let n = frame.positions.len();
    let cell = frame.cell.ok_or(XtcWriteError::Invalid("missing cell"))?;
    let time = frame
        .time_ps
        .ok_or(XtcWriteError::Invalid("missing time"))?;
    let step = frame.step.ok_or(XtcWriteError::Invalid("missing step"))?;
    let step = i32::try_from(step).map_err(|_| XtcWriteError::Invalid("step range"))?;
    let mut data = Vec::with_capacity(length);
    int(&mut data, 1995);
    int(&mut data, n as i32);
    int(&mut data, step);
    real(&mut data, time)?;
    for row in cell {
        for v in row {
            real(&mut data, v * 0.1)?;
        }
    }
    int(&mut data, n as i32);
    if let Some(q) = q {
        real(&mut data, f64::from(precision))?;
        for v in q.min {
            int(&mut data, v);
        }
        for v in q.max {
            int(&mut data, v);
        }
        int(&mut data, 9);
        int(&mut data, payload as i32);
        data.extend_from_slice(&compressed(&q, payload));
        data.resize(length, 0);
    } else {
        for point in &frame.positions {
            for &v in point {
                real(&mut data, v * 0.1)?;
            }
        }
    }
    debug_assert_eq!(data.len(), length);
    Ok(data)
}

impl<W: Write> XtcWriter<W> {
    pub fn new(output: W, options: XtcWriteOptions) -> Result<Self, XtcWriteError> {
        if !options.precision.is_finite() || options.precision <= 0. {
            return Err(XtcWriteError::Invalid("precision"));
        }
        Ok(Self {
            output,
            options,
            frames: 0,
            atoms: None,
            bytes: 0,
            failed: false,
        })
    }
    pub fn into_inner(self) -> W {
        self.output
    }
    /// Validate a complete frame before writing. An I/O error can leave a
    /// partial record, and then all further writes fail.
    pub fn write_frame(&mut self, frame: &Frame) -> Result<(), XtcWriteError> {
        if self.failed {
            return Err(XtcWriteError::Failed);
        }
        let n = frame.positions.len();
        if n == 0
            || n > self.options.max_atoms
            || n > i32::MAX as usize
            || self.frames >= self.options.max_frames
        {
            return Err(XtcWriteError::Limit);
        }
        if self.atoms.is_some_and(|old| old != n) {
            return Err(XtcWriteError::AtomCountChanged);
        }
        if frame.velocities.is_some() {
            return Err(XtcWriteError::Invalid("velocities are not stored in XTC"));
        }
        if frame.forces.is_some() {
            return Err(XtcWriteError::Invalid("forces are not stored in XTC"));
        }
        // Bound temporary point storage before allocating, even if compression
        // would be unusually effective.
        if n.checked_mul(12)
            .is_none_or(|size| size > self.options.max_frame_bytes)
        {
            return Err(XtcWriteError::Limit);
        }
        let q = if n > 9 {
            Some(quantize(&frame.positions, self.options.precision)?)
        } else {
            None
        };
        let payload = if let Some(q) = &q {
            let bits = q
                .bits
                .checked_add(1)
                .and_then(|b| b.checked_mul(n))
                .ok_or(XtcWriteError::Limit)?;
            bits.checked_add(7).ok_or(XtcWriteError::Limit)? / 8
        } else {
            0
        };
        if payload > i32::MAX as usize {
            return Err(XtcWriteError::Limit);
        }
        let padded = payload.checked_add(3).ok_or(XtcWriteError::Limit)? & !3;
        let length = if q.is_some() {
            92usize.checked_add(padded)
        } else {
            n.checked_mul(12).and_then(|v| v.checked_add(56))
        }
        .ok_or(XtcWriteError::Limit)?;
        let total = self
            .bytes
            .checked_add(length as u64)
            .ok_or(XtcWriteError::Limit)?;
        if length > self.options.max_frame_bytes || total > self.options.max_total_bytes {
            return Err(XtcWriteError::Limit);
        }
        let data = encode_frame(frame, q, payload, length, self.options.precision)?;
        if let Err(e) = self.output.write_all(&data) {
            self.failed = true;
            return Err(XtcWriteError::Io(e));
        }
        self.bytes = total;
        self.frames += 1;
        self.atoms = Some(n);
        Ok(())
    }
}
