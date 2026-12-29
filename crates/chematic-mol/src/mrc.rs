//! Bounded reader for MRC2014 scalar maps (modes 0, 1, 2 and 6).
//!
//! Header fields are retained because projecting a map to a scalar grid loses
//! metadata. Coordinates are in Å. Origin conventions vary across writers;
//! callers must select how `ORIGIN` and `NXSTART` are interpreted.
use crate::{GridUnits, VolumetricGrid};

#[derive(Debug, Clone, Copy)]
pub enum OriginPolicy {
    HeaderOrigin,
    StartIndices,
}
#[derive(Debug)]
#[non_exhaustive]
pub enum MrcError {
    Truncated,
    Invalid(&'static str),
    Unsupported(&'static str),
    Limit,
}
impl std::fmt::Display for MrcError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::Truncated => write!(f, "truncated MRC file"),
            Self::Invalid(field) => write!(f, "invalid MRC {field}"),
            Self::Unsupported(field) => write!(f, "unsupported MRC {field}"),
            Self::Limit => write!(f, "MRC input exceeds a configured limit"),
        }
    }
}
impl std::error::Error for MrcError {}
#[derive(Debug)]
pub struct MrcDocument {
    pub grid: VolumetricGrid,
    pub header: [u8; 1024],
    pub extended_header: Vec<u8>,
}
#[derive(Clone, Copy)]
enum Order {
    Little,
    Big,
}
impl Order {
    fn int(self, bytes: &[u8]) -> i32 {
        let b: [u8; 4] = bytes.try_into().unwrap();
        match self {
            Self::Little => i32::from_le_bytes(b),
            Self::Big => i32::from_be_bytes(b),
        }
    }
    fn float(self, bytes: &[u8]) -> f32 {
        let b: [u8; 4] = bytes.try_into().unwrap();
        match self {
            Self::Little => f32::from_le_bytes(b),
            Self::Big => f32::from_be_bytes(b),
        }
    }
}

fn geometry(
    h: &[u8; 1024],
    order: Order,
    policy: OriginPolicy,
) -> Result<([f64; 3], [[f64; 3]; 3]), MrcError> {
    let int = |offset: usize| order.int(&h[offset..offset + 4]);
    let float = |offset: usize| f64::from(order.float(&h[offset..offset + 4]));
    let mapping = [int(64), int(68), int(72)];
    let mut sorted = mapping;
    sorted.sort_unstable();
    if sorted != [1, 2, 3] {
        return Err(MrcError::Invalid("axis mapping"));
    }
    let sampling = [int(28), int(32), int(36)];
    if sampling.iter().any(|&n| n <= 0) {
        return Err(MrcError::Invalid("sampling"));
    }
    let lengths = [float(40), float(44), float(48)];
    let angles = [float(52), float(56), float(60)];
    if lengths.iter().any(|x| !x.is_finite() || *x <= 0.)
        || angles
            .iter()
            .any(|x| !x.is_finite() || *x <= 0. || *x >= 180.)
    {
        return Err(MrcError::Invalid("cell"));
    }
    let [alpha, beta, gamma] = angles.map(f64::to_radians);
    let (sg, cg) = gamma.sin_cos();
    if sg.abs() < 1e-12 {
        return Err(MrcError::Invalid("cell angle"));
    }
    let cy = (alpha.cos() - beta.cos() * cg) / sg;
    let cz2 = 1. - beta.cos().powi(2) - cy * cy;
    if cz2 <= 0. || !cz2.is_finite() {
        return Err(MrcError::Invalid("cell geometry"));
    }
    let basis = [
        [lengths[0], 0., 0.],
        [lengths[1] * cg, lengths[1] * sg, 0.],
        [
            lengths[2] * beta.cos(),
            lengths[2] * cy,
            lengths[2] * cz2.sqrt(),
        ],
    ];
    let axes: [[f64; 3]; 3] = std::array::from_fn(|i| {
        let a = (mapping[i] - 1) as usize;
        basis[a].map(|v| v / f64::from(sampling[a]))
    });
    let origin = match policy {
        OriginPolicy::HeaderOrigin => [float(196), float(200), float(204)],
        OriginPolicy::StartIndices => std::array::from_fn(|d| {
            (0..3)
                .map(|i| f64::from(int(16 + 4 * i)) * axes[i][d])
                .sum()
        }),
    };
    if origin
        .iter()
        .chain(axes.iter().flatten())
        .any(|v| !v.is_finite())
    {
        return Err(MrcError::Invalid("coordinates"));
    }
    Ok((origin, axes))
}

fn read_values(
    bytes: &[u8],
    start: usize,
    dims: [usize; 3],
    count: usize,
    width: usize,
    mode: i32,
    order: Order,
) -> Result<Vec<f64>, MrcError> {
    let mut values = vec![0.; count];
    for s in 0..dims[2] {
        for r in 0..dims[1] {
            for c in 0..dims[0] {
                let src = start + ((s * dims[1] + r) * dims[0] + c) * width;
                let value = match mode {
                    0 => f64::from(bytes[src] as i8),
                    1 => {
                        let v: [u8; 2] = bytes[src..src + 2].try_into().unwrap();
                        f64::from(match order {
                            Order::Little => i16::from_le_bytes(v),
                            Order::Big => i16::from_be_bytes(v),
                        })
                    }
                    6 => {
                        let v: [u8; 2] = bytes[src..src + 2].try_into().unwrap();
                        f64::from(match order {
                            Order::Little => u16::from_le_bytes(v),
                            Order::Big => u16::from_be_bytes(v),
                        })
                    }
                    _ => f64::from(order.float(&bytes[src..src + 4])),
                };
                if !value.is_finite() {
                    return Err(MrcError::Invalid("nonfinite data"));
                }
                values[(c * dims[1] + r) * dims[2] + s] = value;
            }
        }
    }
    Ok(values)
}

/// Parse one MRC map with explicit maximum input bytes and grid points.
/// Modes 3, 4, 12 and 101 are rejected. Nonfinite values are rejected.
pub fn parse_mrc(
    bytes: &[u8],
    policy: OriginPolicy,
    max_bytes: usize,
    max_points: usize,
) -> Result<MrcDocument, MrcError> {
    if bytes.len() > max_bytes {
        return Err(MrcError::Limit);
    }
    if bytes.len() < 1024 {
        return Err(MrcError::Truncated);
    }
    let h: [u8; 1024] = bytes[..1024].try_into().unwrap();
    if &h[208..212] != b"MAP " {
        return Err(MrcError::Invalid("MAP signature"));
    }
    let order = match &h[212..214] {
        [0x44, 0x41] | [0x44, 0x44] => Order::Little,
        [0x11, 0x11] => Order::Big,
        _ => return Err(MrcError::Unsupported("machine stamp")),
    };
    let int = |offset: usize| order.int(&h[offset..offset + 4]);
    let mut dims = [0usize; 3];
    for (i, d) in dims.iter_mut().enumerate() {
        *d = usize::try_from(int(4 * i)).map_err(|_| MrcError::Invalid("dimensions"))?;
        if *d == 0 {
            return Err(MrcError::Invalid("dimensions"));
        }
    }
    let count = dims
        .iter()
        .try_fold(1usize, |a, &b| a.checked_mul(b))
        .ok_or(MrcError::Limit)?;
    if count > max_points {
        return Err(MrcError::Limit);
    }
    let mode = int(12);
    let width = match mode {
        0 => 1,
        1 | 6 => 2,
        2 => 4,
        _ => return Err(MrcError::Unsupported("mode")),
    };
    let ext = usize::try_from(int(92)).map_err(|_| MrcError::Invalid("extended header length"))?;
    let start = 1024usize.checked_add(ext).ok_or(MrcError::Limit)?;
    let end = start
        .checked_add(count.checked_mul(width).ok_or(MrcError::Limit)?)
        .ok_or(MrcError::Limit)?;
    if end > bytes.len() {
        return Err(MrcError::Truncated);
    }
    if end != bytes.len() {
        return Err(MrcError::Invalid("trailing bytes"));
    }
    let (origin, axes) = geometry(&h, order, policy)?;
    let values = read_values(bytes, start, dims, count, width, mode, order)?;
    Ok(MrcDocument {
        grid: VolumetricGrid {
            origin,
            axes,
            shape: dims,
            values,
            atoms: vec![],
            units: GridUnits::Angstrom,
        },
        header: h,
        extended_header: bytes[1024..start].to_vec(),
    })
}
