//! Bounded DCD reader for 32- or 64-bit Fortran records.
use std::io::{self, Read};

#[path = "dcd_unambiguous.rs"]
mod unambiguous;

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

/// How to read the six DCD unit-cell numbers `[A, gamma, B, beta, alpha, C]`
/// (or, for CHARMM c36 and later, the packed symmetric box matrix
/// `[h11, h21, h22, h31, h32, h33]`). A record of six zeros means no cell
/// under every convention, as in VMD's dcdplugin and MDAnalysis.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum DcdCellConvention {
    /// Angles in degrees (NAMD 2.5 and earlier).
    Degrees,
    /// Angle cosines (CHARMM, NAMD > 2.5, VMD, MDAnalysis and chematic writers).
    Cosines,
    /// CHARMM's symmetric box matrix; rows `[h11, h21, h31]`,
    /// `[h21, h22, h32]`, `[h31, h32, h33]` become the cell vectors.
    CharmmShapeMatrix,
    /// The VMD / MDAnalysis guess, per frame: cosines when the three angle
    /// slots lie in [-1, 1]; the CHARMM box matrix when any number is
    /// negative or an angle slot exceeds 180; degrees otherwise. A box
    /// matrix with only positive entries and off-diagonals up to 180 is
    /// indistinguishable from degrees and is read as degrees.
    Auto,
    /// Require all numerically valid interpretations to agree on the cell metric.
    /// Returns an error if the stored values admit materially different cells.
    Unambiguous,
}

impl From<CellAngles> for DcdCellConvention {
    fn from(value: CellAngles) -> Self {
        match value {
            CellAngles::Degrees => Self::Degrees,
            CellAngles::Cosines => Self::Cosines,
        }
    }
}

impl DcdCellConvention {
    /// `"degrees"`, `"cosines"`, `"charmm-matrix"`, `"auto"` or `"unambiguous"`.
    pub fn parse(name: &str) -> Option<Self> {
        match name {
            "degrees" => Some(Self::Degrees),
            "cosines" => Some(Self::Cosines),
            "charmm-matrix" => Some(Self::CharmmShapeMatrix),
            "auto" => Some(Self::Auto),
            "unambiguous" => Some(Self::Unambiguous),
            _ => None,
        }
    }
}

impl DcdFrame {
    /// Convert `[A, gamma, B, beta, alpha, C]` to lattice vectors in Å.
    /// No convention is inferred from the values.
    pub fn cell_matrix(&self, convention: CellAngles) -> Result<Option<[[f64; 3]; 3]>, DcdError> {
        self.cell_matrix_with(convention.into())
    }

    /// Cell vectors in Å under `convention`; `None` without a cell record or
    /// for a record of six zeros.
    pub fn cell_matrix_with(
        &self,
        convention: DcdCellConvention,
    ) -> Result<Option<[[f64; 3]; 3]>, DcdError> {
        let Some(v) = self.raw_cell else {
            return Ok(None);
        };
        if v.iter().all(|&x| x == 0.0) {
            return Ok(None);
        }
        if convention == DcdCellConvention::Unambiguous {
            return unambiguous::resolve(self).map(Some);
        }
        let convention = match convention {
            DcdCellConvention::Auto if [v[1], v[3], v[4]].iter().all(|x| x.abs() <= 1.0) => {
                DcdCellConvention::Cosines
            }
            DcdCellConvention::Auto
                if v.iter().any(|&x| x < 0.0) || [v[1], v[3], v[4]].iter().any(|&x| x > 180.0) =>
            {
                DcdCellConvention::CharmmShapeMatrix
            }
            DcdCellConvention::Auto => DcdCellConvention::Degrees,
            other => other,
        };
        if convention == DcdCellConvention::CharmmShapeMatrix {
            let m = [[v[0], v[1], v[3]], [v[1], v[2], v[4]], [v[3], v[4], v[5]]];
            chematic_crystal::Lattice::from_matrix(m)
                .map_err(|_| DcdError::Invalid("cell geometry"))?;
            return Ok(Some(m));
        }
        let angle = |value: f64| -> Result<f64, DcdError> {
            match convention {
                DcdCellConvention::Degrees if (0.0..180.0).contains(&value) && value > 0.0 => {
                    Ok(value)
                }
                DcdCellConvention::Cosines if (-1.0..=1.0).contains(&value) => {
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
    /// [`DcdFrame::to_frame`] with any [`DcdCellConvention`].
    pub fn to_frame_with(&self, convention: DcdCellConvention) -> Result<crate::Frame, DcdError> {
        Ok(crate::Frame {
            positions: self.positions.clone(),
            velocities: None,
            forces: None,
            cell: self.cell_matrix_with(convention)?,
            time_ps: None,
            step: None,
        })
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
    marker_bytes: usize,
    atoms: usize,
    fixed_count: usize,
    free_indices: Vec<usize>,
    fixed_reference: Option<Vec<[f64; 3]>>,
    frames: usize,
    max_frames: usize,
    index: usize,
    has_cell: bool,
    has_fourth: bool,
    fourth: Option<Vec<f64>>,
    header: DcdHeader,
    remaining: u64,
    budget: u64,
    done: bool,
}
impl<R: Read> DcdReader<R> {
    pub fn new(
        inner: R,
        max_bytes: u64,
        max_atoms: usize,
        max_frames: usize,
    ) -> Result<Self, DcdError> {
        Self::new_inner(inner, max_bytes, max_atoms, max_frames, false)
    }
    fn new_inner(
        mut inner: R,
        max_bytes: u64,
        max_atoms: usize,
        max_frames: usize,
        allow_fourth: bool,
    ) -> Result<Self, DcdError> {
        let mut first = [0; 8];
        if max_bytes < 8 {
            return Err(DcdError::Limit);
        }
        inner.read_exact(&mut first).map_err(read_error)?;
        let marker: [u8; 4] = first[..4].try_into().unwrap();
        let (endian, marker_bytes) = if i64::from_le_bytes(first) == 84 {
            (DcdByteOrder::Little, 8)
        } else if i64::from_be_bytes(first) == 84 {
            (DcdByteOrder::Big, 8)
        } else if i32::from_le_bytes(marker) == 84 {
            (DcdByteOrder::Little, 4)
        } else if i32::from_be_bytes(marker) == 84 {
            (DcdByteOrder::Big, 4)
        } else {
            return Err(DcdError::Invalid("header marker"));
        };
        let mut r = Self {
            inner,
            endian,
            marker_bytes,
            atoms: 0,
            fixed_count: 0,
            free_indices: Vec::new(),
            fixed_reference: None,
            frames: 0,
            max_frames,
            index: 0,
            has_cell: false,
            has_fourth: false,
            fourth: None,
            header: DcdHeader {
                raw: [0; 84],
                byte_order: endian,
            },
            remaining: max_bytes - 8,
            budget: max_bytes,
            done: false,
        };
        let mut header = [0u8; 84];
        if marker_bytes == 4 {
            header[..4].copy_from_slice(&first[4..]);
            r.exact(&mut header[4..])?;
        } else {
            r.exact(&mut header)?;
        }
        if &header[..4] != b"CORD" || r.marker()? != 84 {
            return Err(DcdError::Invalid("header"));
        }
        let word = |i: usize| endian.i32(header[4 + i * 4..8 + i * 4].try_into().unwrap());
        r.frames = usize::try_from(word(0)).map_err(|_| DcdError::Invalid("frame count"))?;
        if r.frames > max_frames {
            return Err(DcdError::Limit);
        }
        r.fixed_count =
            usize::try_from(word(8)).map_err(|_| DcdError::Invalid("fixed atom count"))?;
        let charmm = word(19) != 0;
        r.has_fourth = charmm && word(11) != 0;
        if r.has_fourth && !allow_fourth {
            return Err(DcdError::Unsupported("four-dimensional coordinates"));
        }
        if r.has_fourth && r.fixed_count != 0 {
            return Err(DcdError::Unsupported("four-dimensional fixed atoms"));
        }
        r.has_cell = charmm && word(10) != 0;
        r.header.raw = header;
        r.read_title_and_atoms(max_atoms)?;
        r.read_free_indices()?;
        Ok(r)
    }
    /// Source control record, retained without interpreting its time units.
    pub fn header(&self) -> &DcdHeader {
        &self.header
    }

    fn read_title_and_atoms(&mut self, max_atoms: usize) -> Result<(), DcdError> {
        // The record holds NTITLE and NTITLE 80-byte lines. Like VMD's
        // dcdplugin and MDAnalysis, the lines are read by NTITLE; the record
        // length markers must agree with each other, not with NTITLE (some
        // writers store a stale length).
        let marker = self.marker()?;
        let title_count =
            usize::try_from(self.int()?).map_err(|_| DcdError::Invalid("title record"))?;
        if title_count > 12_500 {
            return Err(DcdError::Invalid("title size"));
        }
        let mut title = vec![0; title_count * 80];
        self.exact(&mut title)?;
        if self.marker()? != marker {
            return Err(DcdError::Invalid("title record"));
        }
        if self.marker()? != 4 {
            return Err(DcdError::Invalid("atom marker"));
        }
        self.atoms = usize::try_from(self.int()?).map_err(|_| DcdError::Invalid("atom count"))?;
        if self.atoms == 0 || self.atoms > max_atoms {
            return Err(DcdError::Limit);
        }
        if self.marker()? != 4 {
            return Err(DcdError::Invalid("atom trailer"));
        }
        Ok(())
    }
    fn read_free_indices(&mut self) -> Result<(), DcdError> {
        if self.fixed_count == 0 {
            return Ok(());
        }
        let free = self
            .atoms
            .checked_sub(self.fixed_count)
            .ok_or(DcdError::Invalid("fixed atom count"))?;
        let size = free
            .checked_mul(4)
            .and_then(|n| i32::try_from(n).ok())
            .ok_or(DcdError::Limit)?;
        if self.marker()? != size {
            return Err(DcdError::Invalid("free atom marker"));
        }
        let mut seen = vec![false; self.atoms];
        for _ in 0..free {
            let index = usize::try_from(self.int()?)
                .ok()
                .and_then(|n| n.checked_sub(1))
                .filter(|&n| n < self.atoms)
                .ok_or(DcdError::Invalid("free atom index"))?;
            if std::mem::replace(&mut seen[index], true) {
                return Err(DcdError::Invalid("duplicate free atom index"));
            }
            self.free_indices.push(index);
        }
        if self.marker()? != size {
            return Err(DcdError::Invalid("free atom trailer"));
        }
        Ok(())
    }
    pub(crate) fn has_fixed_atoms(&self) -> bool {
        self.fixed_count != 0
    }
    pub(crate) fn use_fixed_reference(&mut self, positions: &[[f64; 3]]) -> Result<(), DcdError> {
        if !self.has_fixed_atoms()
            || positions.len() != self.atoms
            || positions.iter().flatten().any(|v| !v.is_finite())
        {
            return Err(DcdError::Invalid("fixed atom reference"));
        }
        self.fixed_reference = Some(positions.to_vec());
        self.index = 1;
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
    fn marker_value(&self, bytes: &[u8]) -> Result<i32, DcdError> {
        if bytes.len() == 4 {
            return Ok(self.endian.i32(bytes.try_into().unwrap()));
        }
        let bytes: [u8; 8] = bytes.try_into().unwrap();
        let value = match self.endian {
            DcdByteOrder::Little => i64::from_le_bytes(bytes),
            DcdByteOrder::Big => i64::from_be_bytes(bytes),
        };
        i32::try_from(value).map_err(|_| DcdError::Invalid("record marker"))
    }
    fn marker(&mut self) -> Result<i32, DcdError> {
        let mut bytes = [0; 8];
        self.exact(&mut bytes[..self.marker_bytes])?;
        self.marker_value(&bytes[..self.marker_bytes])
    }
    /// The first record marker of the next frame; `None` on clean EOF.
    fn first_marker(&mut self) -> Result<Option<i32>, DcdError> {
        if self.remaining == 0 {
            return Ok(None);
        }
        if self.remaining < self.marker_bytes as u64 {
            return Err(DcdError::Limit);
        }
        let mut bytes = [0u8; 8];
        let mut filled = 0;
        while filled < self.marker_bytes {
            match self.inner.read(&mut bytes[filled..self.marker_bytes]) {
                Ok(0) => break,
                Ok(n) => filled += n,
                Err(e) if e.kind() == io::ErrorKind::Interrupted => {}
                Err(e) => return Err(DcdError::Io(e)),
            }
        }
        self.remaining -= filled as u64;
        if filled == 0 {
            Ok(None)
        } else if filled == self.marker_bytes {
            self.marker_value(&bytes[..filled]).map(Some)
        } else {
            Err(DcdError::Truncated)
        }
    }
    fn read_cell(&mut self, marker: i32) -> Result<[f64; 6], DcdError> {
        if marker != 48 {
            return Err(DcdError::Invalid("cell marker"));
        }
        let mut data = [0; 48];
        self.exact(&mut data)?;
        if self.marker()? != 48 {
            return Err(DcdError::Invalid("cell trailer"));
        }
        let cell =
            std::array::from_fn(|i| self.endian.f64(data[i * 8..i * 8 + 8].try_into().unwrap()));
        if cell.iter().any(|value| !value.is_finite()) {
            return Err(DcdError::Invalid("nonfinite cell"));
        }
        Ok(cell)
    }
    fn read_fourth(&mut self, size: usize) -> Result<Vec<f64>, DcdError> {
        if self.marker()? != size as i32 {
            return Err(DcdError::Invalid("fourth coordinate marker"));
        }
        let mut bytes = vec![0; size];
        self.exact(&mut bytes)?;
        if self.marker()? != size as i32 {
            return Err(DcdError::Invalid("fourth coordinate trailer"));
        }
        let fourth: Vec<f64> = bytes
            .as_chunks::<4>()
            .0
            .iter()
            .map(|&b| f64::from(self.endian.f32(b)))
            .collect();
        if fourth.iter().any(|v| !v.is_finite()) {
            return Err(DcdError::Invalid("nonfinite fourth coordinate"));
        }
        Ok(fourth)
    }
    fn frame(&mut self, first: i32) -> Result<DcdFrame, DcdError> {
        let mut pending = Some(first);
        let raw_cell = self.read_cell(&mut pending)?;
        let partial = self.fixed_count != 0 && self.index > 0;
        let count = if partial {
            self.free_indices.len()
        } else {
            self.atoms
        };
        let size = count.checked_mul(4).ok_or(DcdError::Limit)?;
        if size > i32::MAX as usize || size as u64 > self.remaining {
            return Err(DcdError::Limit);
        }
        let mut positions = if partial {
            self.fixed_reference
                .clone()
                .ok_or(DcdError::Invalid("missing fixed atom reference"))?
        } else {
            vec![[0.; 3]; self.atoms]
        };
        for axis in [0_usize, 1, 2] {
            let marker = match pending.take() {
                Some(m) => m,
                None => self.marker()?,
            };
            if marker != size as i32 {
                return Err(DcdError::Invalid("coordinate marker"));
            }
            let mut bytes = vec![0; size];
            self.exact(&mut bytes)?;
            if self.marker()? != size as i32 {
                return Err(DcdError::Invalid("coordinate trailer"));
            }
            for i in 0..count {
                let target = if partial { self.free_indices[i] } else { i };
                let value = f64::from(self.endian.f32(bytes[i * 4..i * 4 + 4].try_into().unwrap()));
                if !value.is_finite() {
                    return Err(DcdError::Invalid("nonfinite coordinate"));
                }
                positions[target][axis] = value;
            }
        }
        if self.has_fourth {
            self.fourth = Some(self.read_fourth(size)?);
        }
        if self.fixed_count != 0 && self.index == 0 {
            self.fixed_reference = Some(positions.clone());
        }
        Ok(DcdFrame {
            positions,
            raw_cell,
        })
    }
    fn read_cell(&mut self, pending: &mut Option<i32>) -> Result<Option<[f64; 6]>, DcdError> {
        if self.has_cell {
            if pending.take() != Some(48) {
                return Err(DcdError::Invalid("cell marker"));
            }
            let mut data = [0; 48];
            self.exact(&mut data)?;
            if self.marker()? != 48 {
                return Err(DcdError::Invalid("cell trailer"));
            }
            let mut cell = [0.; 6];
            for (i, v) in cell.iter_mut().enumerate() {
                *v = self.endian.f64(data[i * 8..i * 8 + 8].try_into().unwrap());
            }
            if cell.iter().any(|v| !v.is_finite()) {
                return Err(DcdError::Invalid("nonfinite cell"));
            }
            Ok(Some(cell))
        } else {
            Ok(None)
        }
    }
    fn read_fourth(&mut self, size: usize) -> Result<(), DcdError> {
        if self.marker()? != size as i32 {
            return Err(DcdError::Invalid("fourth coordinate marker"));
        }
        let mut bytes = vec![0; size];
        self.exact(&mut bytes)?;
        if self.marker()? != size as i32 {
            return Err(DcdError::Invalid("fourth coordinate trailer"));
        }
        let fourth: Vec<f64> = bytes
            .as_chunks::<4>()
            .0
            .iter()
            .map(|&b| f64::from(self.endian.f32(b)))
            .collect();
        if fourth.iter().any(|v| !v.is_finite()) {
            return Err(DcdError::Invalid("nonfinite fourth coordinate"));
        }
        self.fourth = Some(fourth);
        Ok(())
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
    /// Frames follow the header count where the data agree with it. As in
    /// VMD's dcdplugin, MDAnalysis and mdtraj, the data decide otherwise:
    /// input that ends cleanly at a frame boundary before the declared count
    /// ends the trajectory, and complete frames after it are read. Bytes
    /// after the declared count that do not form a complete frame are
    /// ignored; a frame cut short before the declared count is
    /// [`DcdError::Truncated`].
    fn next(&mut self) -> Option<Self::Item> {
        if self.done {
            return None;
        }
        let declared = self.index < self.frames;
        let result = match self.first_marker() {
            Ok(None) => {
                self.done = true;
                return None;
            }
            Ok(Some(marker)) if self.index < self.max_frames => self.frame(marker),
            Ok(Some(_)) => Err(DcdError::Limit),
            Err(e) => Err(e),
        };
        match result {
            Ok(frame) => {
                self.index += 1;
                Some(Ok(frame))
            }
            Err(DcdError::Io(e)) => {
                self.done = true;
                Some(Err(DcdError::Io(e)))
            }
            Err(_) if !declared => {
                self.done = true;
                None
            }
            Err(e) => {
                self.done = true;
                Some(Err(e))
            }
        }
    }
}

/// A four-dimensional source frame. The fourth component is returned as
/// stored; its meaning and units depend on the program that wrote the file.
#[derive(Debug)]
pub struct DcdFourDimensionalFrame {
    pub spatial: DcdFrame,
    pub fourth: Vec<f64>,
}

/// Reader for DCD files with a fourth coordinate record. Unlike `DcdReader`,
/// this preserves the fourth component and does not silently project to 3D.
/// Files combining fourth coordinates and fixed atoms are not supported.
pub struct DcdFourDimensionalReader<R> {
    inner: DcdReader<R>,
}

impl<R: Read> DcdFourDimensionalReader<R> {
    pub fn new(
        input: R,
        max_bytes: u64,
        max_atoms: usize,
        max_frames: usize,
    ) -> Result<Self, DcdError> {
        let inner = DcdReader::new_inner(input, max_bytes, max_atoms, max_frames, true)?;
        if !inner.has_fourth {
            return Err(DcdError::Invalid("missing fourth coordinate flag"));
        }
        Ok(Self { inner })
    }
    pub fn header(&self) -> &DcdHeader {
        self.inner.header()
    }
    pub fn consumed(&self) -> u64 {
        self.inner.consumed()
    }
}

impl<R: Read> Iterator for DcdFourDimensionalReader<R> {
    type Item = Result<DcdFourDimensionalFrame, DcdError>;
    fn next(&mut self) -> Option<Self::Item> {
        self.inner.next().map(|result| {
            result.and_then(|spatial| {
                self.inner
                    .fourth
                    .take()
                    .map(|fourth| DcdFourDimensionalFrame { spatial, fourth })
                    .ok_or(DcdError::Invalid("missing fourth coordinates"))
            })
        })
    }
}
