//! XTC, TRR and DCD reading without holding the whole file: sequential
//! frames from any reader ([`FrameReader`]), random access by frame number
//! on a seekable source ([`IndexedTrajectory`]), and frames decoded from
//! byte chunks as they arrive ([`ChunkedReader`], for callers such as a
//! browser that receive a file piece by piece).
//!
//! None of these has a file-size limit; memory holds one frame (plus, for
//! [`IndexedTrajectory`], one offset per frame and, for [`ChunkedReader`], at
//! most about twice the bytes of the frame being completed). Frames use the
//! common [`Frame`] units, as in [`crate::bytes_io`].

use std::io::{Cursor, Read, Seek};

use crate::Frame;
use crate::bytes_io::TrajectoryFormat;
use crate::dcd::{DcdCellConvention, DcdError, DcdReader};
use crate::dcd_index::DcdIndex;
use crate::trr::{TrrError, TrrReader};
use crate::trr_index::TrrIndex;
use crate::xdr::XdrError;
use crate::xtc::{XtcError, XtcReader};
use crate::xtc_index::XtcIndex;

/// Atom and frame limits for streaming reads. Unlike
/// [`crate::bytes_io::TrajectoryLimits`] there is no byte limit.
#[derive(Debug, Clone, Copy)]
pub struct StreamLimits {
    pub max_atoms: usize,
    pub max_frames: usize,
}

impl Default for StreamLimits {
    fn default() -> Self {
        Self {
            max_atoms: 10_000_000,
            max_frames: 100_000_000,
        }
    }
}

/// Retained DCD header bytes: the largest title record the DCD reader
/// accepts (1,000,004 bytes) plus the non-index fixed records.
/// A fixed-atom trajectory can add up to four bytes per atom.
const MAX_DCD_HEADER: usize = 1_000_200;

fn xtc_error(e: XtcError) -> String {
    format!("XTC: {e:?}")
}
fn trr_error(e: TrrError) -> String {
    format!("TRR: {e:?}")
}
fn dcd_error(e: DcdError) -> String {
    format!("DCD: {e:?}")
}

enum Sequential<R: Read> {
    Xtc(XtcReader<R>),
    Trr(TrrReader<R>),
    Dcd(DcdReader<R>, DcdCellConvention),
}

/// Frames in file order from any reader, one at a time.
pub struct FrameReader<R: Read> {
    inner: Sequential<R>,
}

impl<R: Read> FrameReader<R> {
    /// Start reading `input` (a DCD header is read here).
    pub fn new(
        input: R,
        format: TrajectoryFormat,
        limits: StreamLimits,
        dcd_angles: impl Into<DcdCellConvention>,
    ) -> Result<Self, String> {
        let dcd_angles = dcd_angles.into();
        let StreamLimits {
            max_atoms,
            max_frames,
        } = limits;
        let inner = match format {
            TrajectoryFormat::Xtc => {
                Sequential::Xtc(XtcReader::new(input, u64::MAX, max_atoms, max_frames))
            }
            TrajectoryFormat::Trr => {
                Sequential::Trr(TrrReader::new(input, u64::MAX, max_atoms, max_frames))
            }
            TrajectoryFormat::Dcd => Sequential::Dcd(
                DcdReader::new(input, u64::MAX, max_atoms, max_frames).map_err(dcd_error)?,
                dcd_angles,
            ),
        };
        Ok(Self { inner })
    }
}

/// Streaming reader that replays the bytes consumed for format detection.
pub type DetectedFrameReader<R> = FrameReader<std::io::Chain<Cursor<Vec<u8>>, R>>;

/// Detect a supported binary trajectory from its header and construct a
/// streaming reader. The input may be non-seekable; the inspected bytes are
/// replayed to the decoder. Detection does not validate the complete file.
pub fn open_detected<R: Read>(
    mut input: R,
    limits: StreamLimits,
    dcd_angles: impl Into<DcdCellConvention>,
) -> Result<(TrajectoryFormat, DetectedFrameReader<R>), String> {
    let mut prefix = [0u8; 12];
    input
        .read_exact(&mut prefix)
        .map_err(|e| format!("trajectory header: {e}"))?;
    let format = TrajectoryFormat::detect(&prefix)
        .ok_or_else(|| "unrecognized trajectory header".to_owned())?;
    let replay = Cursor::new(prefix.to_vec()).chain(input);
    Ok((
        format,
        FrameReader::new(replay, format, limits, dcd_angles)?,
    ))
}

impl<R: Read> Iterator for FrameReader<R> {
    type Item = Result<Frame, String>;
    fn next(&mut self) -> Option<Self::Item> {
        Some(match &mut self.inner {
            Sequential::Xtc(r) => r.next()?.map_err(xtc_error),
            Sequential::Trr(r) => trr_frame(r.next()?),
            Sequential::Dcd(r, angles) => dcd_frame(r.next()?, *angles),
        })
    }
}

fn trr_frame(frame: Result<crate::trr::TrrFrame, TrrError>) -> Result<Frame, String> {
    frame
        .map_err(trr_error)?
        .to_frame()
        .ok_or_else(|| "TRR: frame without positions".to_string())
}

fn dcd_frame(
    frame: Result<crate::dcd::DcdFrame, DcdError>,
    angles: DcdCellConvention,
) -> Result<Frame, String> {
    frame
        .map_err(dcd_error)?
        .to_frame_with(angles)
        .map_err(dcd_error)
}

enum Index {
    Xtc(XtcIndex),
    Trr(TrrIndex),
    Dcd(DcdIndex, DcdCellConvention),
}

/// Random access by frame number on a seekable source. Opening scans the
/// file once and keeps one offset per frame: XTC frame headers are checked
/// without decoding coordinates (a frame's coordinates are validated when it
/// is read), TRR and DCD frames are validated in full. The source must not
/// change after opening.
pub struct IndexedTrajectory<R: Read + Seek> {
    input: R,
    index: Index,
}

impl<R: Read + Seek> IndexedTrajectory<R> {
    /// Index `input` from its current position.
    pub fn open(
        mut input: R,
        format: TrajectoryFormat,
        limits: StreamLimits,
        dcd_angles: impl Into<DcdCellConvention>,
    ) -> Result<Self, String> {
        let dcd_angles = dcd_angles.into();
        let StreamLimits {
            max_atoms,
            max_frames,
        } = limits;
        let index = match format {
            TrajectoryFormat::Xtc => Index::Xtc(
                XtcIndex::scan(&mut input, u64::MAX, max_atoms, max_frames)
                    .map_err(|e| format!("XTC: {e:?}"))?,
            ),
            TrajectoryFormat::Trr => Index::Trr(
                TrrIndex::build(&mut input, u64::MAX, max_atoms, max_frames)
                    .map_err(|e| format!("TRR: {e:?}"))?,
            ),
            TrajectoryFormat::Dcd => Index::Dcd(
                DcdIndex::build(
                    &mut input,
                    u64::MAX,
                    max_atoms,
                    max_frames,
                    MAX_DCD_HEADER.saturating_add(max_atoms.saturating_mul(4)),
                )
                .map_err(|e| format!("DCD: {e:?}"))?,
                dcd_angles,
            ),
        };
        Ok(Self { input, index })
    }

    /// Number of frames.
    pub fn len(&self) -> usize {
        match &self.index {
            Index::Xtc(i) => i.len(),
            Index::Trr(i) => i.len(),
            Index::Dcd(i, _) => i.len(),
        }
    }

    pub fn is_empty(&self) -> bool {
        self.len() == 0
    }

    /// Frame `index` (zero-based).
    pub fn read(&mut self, index: usize) -> Result<Frame, String> {
        if index >= self.len() {
            return Err(format!(
                "frame {index} out of range ({} frames)",
                self.len()
            ));
        }
        match &self.index {
            Index::Xtc(i) => i
                .read_frame(&mut self.input, index)
                .map_err(|e| format!("XTC: {e:?}")),
            Index::Trr(i) => i
                .read_frame(&mut self.input, index)
                .map_err(|e| format!("TRR: {e:?}"))?
                .to_frame()
                .ok_or_else(|| "TRR: frame without positions".to_string()),
            Index::Dcd(i, angles) => i
                .read_frame(&mut self.input, index)
                .map_err(|e| format!("DCD: {e:?}"))?
                .to_frame_with(*angles)
                .map_err(dcd_error),
        }
    }

    /// Give back the source.
    pub fn into_inner(self) -> R {
        self.input
    }
}

/// One frame from [`ChunkedReader`] with its byte span in the source.
#[derive(Debug, Clone)]
pub struct ChunkFrame {
    /// Byte offset of the frame from the start of the stream.
    pub offset: u64,
    /// Bytes the frame occupies.
    pub length: u64,
    pub frame: Frame,
}

/// What one decode attempt on the buffered bytes found.
enum Attempt {
    Frame(Frame, usize),
    NeedMore,
    Done,
}

struct DcdState {
    header: Vec<u8>,
    declared: usize,
    fixed: bool,
    fixed_reference: Option<Vec<[f64; 3]>>,
}

/// Frames decoded from byte chunks pushed in order. A frame is returned once
/// all its bytes have arrived. Each incomplete frame is retried only after
/// the buffered bytes have doubled, so total decode work stays linear in
/// the input size.
pub struct ChunkedReader {
    format: TrajectoryFormat,
    limits: StreamLimits,
    dcd_angles: DcdCellConvention,
    buffer: Vec<u8>,
    start: usize,
    offset: u64,
    retry_at: usize,
    atoms: Option<usize>,
    frames: usize,
    dcd: Option<DcdState>,
    failed: bool,
}

impl ChunkedReader {
    pub fn new(
        format: TrajectoryFormat,
        limits: StreamLimits,
        dcd_angles: impl Into<DcdCellConvention>,
    ) -> Self {
        Self {
            format,
            limits,
            dcd_angles: dcd_angles.into(),
            buffer: Vec::new(),
            start: 0,
            offset: 0,
            retry_at: 0,
            atoms: None,
            frames: 0,
            dcd: None,
            failed: false,
        }
    }

    /// The DCD header bytes (control record, title and atom count), once
    /// read. Prefix them to one frame's bytes for [`read_single_frame`].
    /// A later fixed-atom DCD frame also needs the first frame coordinates;
    /// use [`IndexedTrajectory`] for random access to those files.
    pub fn dcd_header(&self) -> Option<&[u8]> {
        self.dcd.as_ref().map(|d| d.header.as_slice())
    }

    /// Frames returned so far.
    pub fn frames_read(&self) -> usize {
        self.frames
    }

    /// Append `chunk` and return every frame it completes.
    pub fn push(&mut self, chunk: &[u8]) -> Result<Vec<ChunkFrame>, String> {
        if self.failed {
            return Err("reader stopped at an earlier error".into());
        }
        if self.start > 0 && self.start >= self.buffer.len() / 2 {
            self.buffer.drain(..self.start);
            self.start = 0;
        }
        self.buffer.extend_from_slice(chunk);
        self.drain(false)
    }

    /// End of input: refuse a trailing incomplete frame (or, for DCD, fewer
    /// frames than the header declares) and return any frames still pending.
    pub fn finish(&mut self) -> Result<Vec<ChunkFrame>, String> {
        if self.failed {
            return Err("reader stopped at an earlier error".into());
        }
        self.drain(true)
    }

    fn drain(&mut self, last: bool) -> Result<Vec<ChunkFrame>, String> {
        let mut out = Vec::new();
        loop {
            let pending = self.buffer.len() - self.start;
            if !last && pending < self.retry_at {
                return Ok(out);
            }
            match self.attempt() {
                Ok(Attempt::Frame(frame, length)) => {
                    if self.atoms.is_some_and(|n| n != frame.positions.len()) {
                        self.failed = true;
                        return Err("atom count changed between frames".into());
                    }
                    self.atoms = Some(frame.positions.len());
                    if let Some(state) = &mut self.dcd
                        && state.fixed
                        && state.fixed_reference.is_none()
                    {
                        state.fixed_reference = Some(frame.positions.clone());
                    }
                    self.frames += 1;
                    out.push(ChunkFrame {
                        offset: self.offset,
                        length: length as u64,
                        frame,
                    });
                    self.start += length;
                    self.offset += length as u64;
                    self.retry_at = 0;
                }
                Ok(Attempt::Done) => return Ok(out),
                Ok(Attempt::NeedMore) if last && self.dcd_may_end(pending) => return Ok(out),
                Ok(Attempt::NeedMore) if !last => {
                    self.retry_at = pending.saturating_mul(2).max(pending + 1);
                    return Ok(out);
                }
                Ok(Attempt::NeedMore) => {
                    self.failed = true;
                    return Err(format!("{}: input ends inside a frame", self.format_name()));
                }
                Err(e) => {
                    self.failed = true;
                    return Err(e);
                }
            }
        }
    }

    /// A DCD may end at any frame boundary, and bytes after the declared
    /// frame count that are not a complete frame are ignored (as
    /// [`DcdReader`] does).
    fn dcd_may_end(&self, pending: usize) -> bool {
        self.dcd
            .as_ref()
            .is_some_and(|d| pending == 0 || self.frames >= d.declared)
    }

    fn format_name(&self) -> &'static str {
        match self.format {
            TrajectoryFormat::Xtc => "XTC",
            TrajectoryFormat::Trr => "TRR",
            TrajectoryFormat::Dcd => "DCD",
        }
    }

    fn attempt(&mut self) -> Result<Attempt, String> {
        let data = &self.buffer[self.start..];
        let StreamLimits {
            max_atoms,
            max_frames,
        } = self.limits;
        if self.format != TrajectoryFormat::Dcd && data.is_empty() {
            return Ok(Attempt::Done);
        }
        if self.format == TrajectoryFormat::Dcd && data.is_empty() && self.dcd.is_some() {
            return Ok(Attempt::NeedMore);
        }
        if self.frames >= max_frames {
            return Err(format!("{}: Limit", self.format_name()));
        }
        match self.format {
            TrajectoryFormat::Xtc => {
                let mut r = XtcReader::new(data, u64::MAX, max_atoms, 1);
                match r.next() {
                    Some(Ok(f)) => Ok(Attempt::Frame(f, r.consumed() as usize)),
                    Some(Err(XtcError::Xdr(XdrError::Truncated))) | None => Ok(Attempt::NeedMore),
                    Some(Err(e)) => Err(xtc_error(e)),
                }
            }
            TrajectoryFormat::Trr => {
                let mut r = TrrReader::new(data, u64::MAX, max_atoms, 1);
                match r.next() {
                    Some(Ok(f)) => {
                        let length = r.consumed() as usize;
                        Ok(Attempt::Frame(trr_frame(Ok(f))?, length))
                    }
                    Some(Err(TrrError::Xdr(XdrError::Truncated))) | None => Ok(Attempt::NeedMore),
                    Some(Err(e)) => Err(trr_error(e)),
                }
            }
            TrajectoryFormat::Dcd => self.attempt_dcd(),
        }
    }

    fn attempt_dcd(&mut self) -> Result<Attempt, String> {
        let data = &self.buffer[self.start..];
        let StreamLimits {
            max_atoms,
            max_frames,
        } = self.limits;
        let Some(state) = &self.dcd else {
            return match DcdReader::new(data, u64::MAX, max_atoms, max_frames) {
                Ok(r) => {
                    let length = r.consumed() as usize;
                    let raw = r.header().raw();
                    let word = [raw[4], raw[5], raw[6], raw[7]];
                    let declared = match r.header().byte_order() {
                        crate::dcd::DcdByteOrder::Little => i32::from_le_bytes(word),
                        crate::dcd::DcdByteOrder::Big => i32::from_be_bytes(word),
                    } as usize;
                    self.dcd = Some(DcdState {
                        header: data[..length].to_vec(),
                        declared,
                        fixed: r.has_fixed_atoms(),
                        fixed_reference: None,
                    });
                    self.start += length;
                    self.offset += length as u64;
                    self.attempt_dcd()
                }
                Err(DcdError::Truncated) => Ok(Attempt::NeedMore),
                Err(e) => Err(dcd_error(e)),
            };
        };
        if data.is_empty() {
            return Ok(Attempt::NeedMore);
        }
        let past_declared = self.frames >= state.declared;
        let header_len = state.header.len() as u64;
        let source = Cursor::new(&state.header).chain(data);
        let mut r = DcdReader::new(source, u64::MAX, max_atoms, max_frames).map_err(dcd_error)?;
        if let Some(reference) = &state.fixed_reference {
            r.use_fixed_reference(reference).map_err(dcd_error)?;
        }
        match r.next() {
            Some(Ok(f)) => {
                let length = (r.consumed() - header_len) as usize;
                Ok(Attempt::Frame(dcd_frame(Ok(f), self.dcd_angles)?, length))
            }
            Some(Err(DcdError::Truncated)) | None => Ok(Attempt::NeedMore),
            // Like DcdReader: bytes after the declared count that are not a
            // frame are ignored.
            Some(Err(_)) if past_declared => Ok(Attempt::Done),
            Some(Err(e)) => Err(dcd_error(e)),
        }
    }
}

/// Decode exactly one frame from `bytes` (for example a byte range found by
/// [`ChunkedReader`] or an index). DCD frames need the file's header bytes
/// ([`ChunkedReader::dcd_header`]) in `dcd_header`. Later fixed-atom
/// frames require [`read_single_frame_with_dcd_reference`] instead.
pub fn read_single_frame(
    bytes: &[u8],
    format: TrajectoryFormat,
    dcd_header: Option<&[u8]>,
    max_atoms: usize,
    dcd_angles: impl Into<DcdCellConvention>,
) -> Result<Frame, String> {
    read_single_frame_with_dcd_reference(bytes, format, dcd_header, max_atoms, dcd_angles, None)
}

/// Decode a single frame, with the original first-frame positions for later
/// frames in fixed-atom DCD files. `reference` is valid only for DCD and must
/// come from the same trajectory. Supply `None` for its first frame.
pub fn read_single_frame_with_dcd_reference(
    bytes: &[u8],
    format: TrajectoryFormat,
    dcd_header: Option<&[u8]>,
    max_atoms: usize,
    dcd_angles: impl Into<DcdCellConvention>,
    reference: Option<&[[f64; 3]]>,
) -> Result<Frame, String> {
    if reference.is_some() && format != TrajectoryFormat::Dcd {
        return Err("a DCD reference requires DCD format".into());
    }
    let dcd_angles = dcd_angles.into();
    let exact = |consumed: u64, total: u64| {
        if consumed == total {
            Ok(())
        } else {
            Err("bytes are not exactly one frame".to_string())
        }
    };
    let total = bytes.len() as u64;
    match format {
        TrajectoryFormat::Xtc => {
            let mut r = XtcReader::new(bytes, total, max_atoms, 1);
            let frame = r.next().ok_or("XTC: no frame")?.map_err(xtc_error)?;
            exact(r.consumed(), total)?;
            Ok(frame)
        }
        TrajectoryFormat::Trr => {
            let mut r = TrrReader::new(bytes, total, max_atoms, 1);
            let frame = trr_frame(r.next().ok_or("TRR: no frame")?)?;
            exact(r.consumed(), total)?;
            Ok(frame)
        }
        TrajectoryFormat::Dcd => {
            let header = dcd_header.ok_or("DCD: a single frame needs the file header")?;
            let total = total + header.len() as u64;
            let source = Cursor::new(header).chain(bytes);
            let mut r = DcdReader::new(source, total, max_atoms, usize::MAX).map_err(dcd_error)?;
            if let Some(reference) = reference {
                r.use_fixed_reference(reference).map_err(dcd_error)?;
            }
            let frame = dcd_frame(r.next().ok_or("DCD: no frame")?, dcd_angles)?;
            exact(r.consumed(), total)?;
            Ok(frame)
        }
    }
}
