//! DelPhi/GRASP binary scalar maps with 32-bit Fortran record markers.
//!
//! The supported profile contains records of 20, 70, 4*N³, 16 and 16 bytes;
//! see DelPhi v4 manual, UNIT 18. Other compiler record conventions and
//! variants are rejected. Values can represent potential or concentration;
//! their physical meaning is not inferred from the file.
use crate::{GridUnits, VolumetricGrid};

#[derive(Debug)]
#[non_exhaustive]
pub enum PhiError {
    Truncated,
    Invalid(&'static str),
    Limit,
}
impl std::fmt::Display for PhiError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::Truncated => write!(f, "truncated PHI file"),
            Self::Invalid(x) => write!(f, "invalid PHI {x}"),
            Self::Limit => write!(f, "PHI input exceeds a configured limit"),
        }
    }
}
impl std::error::Error for PhiError {}
#[derive(Debug)]
pub struct PhiDocument {
    pub grid: VolumetricGrid,
    pub upper_label: [u8; 20],
    pub next_label: [u8; 10],
    pub title: [u8; 60],
    pub bottom_label: [u8; 16],
    pub scale: f64,
    pub center: [f64; 3],
}
#[derive(Clone, Copy)]
enum Endian {
    Little,
    Big,
}
impl Endian {
    fn i32(self, b: &[u8]) -> i32 {
        let b: [u8; 4] = b.try_into().unwrap();
        match self {
            Self::Little => i32::from_le_bytes(b),
            Self::Big => i32::from_be_bytes(b),
        }
    }
    fn f32(self, b: &[u8]) -> f32 {
        let b: [u8; 4] = b.try_into().unwrap();
        match self {
            Self::Little => f32::from_le_bytes(b),
            Self::Big => f32::from_be_bytes(b),
        }
    }
}
fn record<'a>(bytes: &'a [u8], offset: &mut usize, endian: Endian) -> Result<&'a [u8], PhiError> {
    let marker_end = offset.checked_add(4).ok_or(PhiError::Limit)?;
    let marker = bytes.get(*offset..marker_end).ok_or(PhiError::Truncated)?;
    let length =
        usize::try_from(endian.i32(marker)).map_err(|_| PhiError::Invalid("record length"))?;
    let end = marker_end.checked_add(length).ok_or(PhiError::Limit)?;
    let trailer_end = end.checked_add(4).ok_or(PhiError::Limit)?;
    let data = bytes.get(marker_end..end).ok_or(PhiError::Truncated)?;
    let trailer = bytes.get(end..trailer_end).ok_or(PhiError::Truncated)?;
    if endian.i32(trailer) != length as i32 {
        return Err(PhiError::Invalid("record marker"));
    }
    *offset = trailer_end;
    Ok(data)
}
fn cube_edge(count: usize) -> Result<usize, PhiError> {
    // Integer binary search avoids float cube-root rounding at large sizes.
    let mut lo = 1usize;
    let mut hi = count;
    let mut n = 0;
    while lo <= hi {
        let mid = lo + (hi - lo) / 2;
        match mid.checked_mul(mid).and_then(|v| v.checked_mul(mid)) {
            Some(v) if v == count => {
                n = mid;
                break;
            }
            Some(v) if v < count => lo = mid + 1,
            _ => hi = mid - 1,
        }
    }
    if n == 0 {
        return Err(PhiError::Invalid("non-cubic grid"));
    }
    Ok(n)
}

fn read_values(data: &[u8], n: usize, count: usize, endian: Endian) -> Result<Vec<f64>, PhiError> {
    let mut values = vec![0.; count];
    for z in 0..n {
        for y in 0..n {
            for x in 0..n {
                let i = (z * n * n + y * n + x) * 4;
                let value = f64::from(endian.f32(&data[i..i + 4]));
                if !value.is_finite() {
                    return Err(PhiError::Invalid("nonfinite data"));
                }
                values[(x * n + y) * n + z] = value;
            }
        }
    }
    Ok(values)
}

/// Read a single binary PHI map with explicit maximum input size and points.
pub fn parse_delphi_phi(
    bytes: &[u8],
    max_bytes: usize,
    max_points: usize,
) -> Result<PhiDocument, PhiError> {
    if bytes.len() > max_bytes {
        return Err(PhiError::Limit);
    }
    let magic: [u8; 4] = bytes
        .get(..4)
        .ok_or(PhiError::Truncated)?
        .try_into()
        .unwrap();
    let endian = if i32::from_le_bytes(magic) == 20 {
        Endian::Little
    } else if i32::from_be_bytes(magic) == 20 {
        Endian::Big
    } else {
        return Err(PhiError::Invalid("first record marker"));
    };
    let mut offset = 0;
    let upper_label = record(bytes, &mut offset, endian)?
        .try_into()
        .map_err(|_| PhiError::Invalid("upper label"))?;
    let label = record(bytes, &mut offset, endian)?;
    if label.len() != 70 {
        return Err(PhiError::Invalid("title record"));
    }
    let next_label = label[..10].try_into().unwrap();
    let title = label[10..].try_into().unwrap();
    let data = record(bytes, &mut offset, endian)?;
    if data.len() % 4 != 0 {
        return Err(PhiError::Invalid("data length"));
    }
    let count = data.len() / 4;
    if count == 0 || count > max_points {
        return Err(PhiError::Limit);
    }
    let n = cube_edge(count)?;
    let bottom_label = record(bytes, &mut offset, endian)?
        .try_into()
        .map_err(|_| PhiError::Invalid("bottom label"))?;
    let meta = record(bytes, &mut offset, endian)?;
    if meta.len() != 16 || offset != bytes.len() {
        return Err(PhiError::Invalid("metadata or trailing bytes"));
    }
    let scale = f64::from(endian.f32(&meta[..4]));
    let center = std::array::from_fn(|i| f64::from(endian.f32(&meta[4 + i * 4..8 + i * 4])));
    if !scale.is_finite() || scale <= 0. || center.iter().any(|v| !v.is_finite()) {
        return Err(PhiError::Invalid("scale or center"));
    }
    let step = 1. / scale;
    let origin = center.map(|v| v - ((n - 1) as f64 / 2.) * step);
    if !step.is_finite() || origin.iter().any(|v| !v.is_finite()) {
        return Err(PhiError::Invalid("geometry"));
    }
    let values = read_values(data, n, count, endian)?;
    Ok(PhiDocument {
        grid: VolumetricGrid {
            origin,
            axes: [[step, 0., 0.], [0., step, 0.], [0., 0., step]],
            shape: [n, n, n],
            values,
            atoms: vec![],
            units: GridUnits::Angstrom,
        },
        upper_label,
        next_label,
        title,
        bottom_label,
        scale,
        center,
    })
}
