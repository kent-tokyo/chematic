//! Bounded in-memory frame offsets for seeking in an unchanged DCD stream.
use std::io::{self, Cursor, Read, Seek, SeekFrom};

use crate::dcd::{DcdError, DcdFrame, DcdHeader, DcdReader};

#[derive(Debug)]
#[non_exhaustive]
pub enum DcdIndexError {
    Io(io::Error),
    Frame(DcdError),
    Limit,
    OutOfRange,
    InvalidOffset,
    SourceChanged,
}
impl From<io::Error> for DcdIndexError {
    fn from(value: io::Error) -> Self {
        Self::Io(value)
    }
}
impl From<DcdError> for DcdIndexError {
    fn from(value: DcdError) -> Self {
        Self::Frame(value)
    }
}

/// Stores frame offsets and the DCD header. Use only with the same, unmodified
/// source: this index does not authenticate file contents. Trailing bytes after
/// the declared frames are ignored, as in `DcdReader`.
pub struct DcdIndex {
    header: Vec<u8>,
    header_metadata: DcdHeader,
    offsets: Vec<u64>,
    fixed_reference: Option<Vec<[f64; 3]>>,
    end: u64,
    max_atoms: usize,
    max_frames: usize,
}
impl DcdIndex {
    /// Scan from the current position, validating every declared frame.
    /// Retained header memory is bounded by `max_header_bytes`; parsing the
    /// header may temporarily allocate a title record of up to 1,000,004 bytes
    /// before that limit is checked. A free-atom index may temporarily allocate
    /// memory proportional to `max_atoms`. Fixed-atom files retain their first
    /// frame as a reference, in addition to one decoded frame and offsets
    /// bounded by `max_frames`.
    pub fn build<R: Read + Seek>(
        input: &mut R,
        max_bytes: u64,
        max_atoms: usize,
        max_frames: usize,
        max_header_bytes: usize,
    ) -> Result<Self, DcdIndexError> {
        let start = input.stream_position()?;
        let mut reader = DcdReader::new(&mut *input, max_bytes, max_atoms, max_frames)?;
        let header_metadata = reader.header().clone();
        let header_len = reader.consumed();
        if header_len > max_header_bytes as u64 {
            return Err(DcdIndexError::Limit);
        }
        let mut offsets = Vec::new();
        let fixed = reader.has_fixed_atoms();
        let mut fixed_reference = None;
        loop {
            let pos = start
                .checked_add(reader.consumed())
                .ok_or(DcdIndexError::InvalidOffset)?;
            match reader.next() {
                Some(frame) => {
                    let frame = frame?;
                    if fixed && fixed_reference.is_none() {
                        fixed_reference = Some(frame.positions);
                    }
                    offsets.push(pos);
                }
                None => break,
            }
        }
        let end = start
            .checked_add(reader.consumed())
            .ok_or(DcdIndexError::InvalidOffset)?;
        input.seek(SeekFrom::Start(start))?;
        let mut header = vec![0; usize::try_from(header_len).map_err(|_| DcdIndexError::Limit)?];
        input.read_exact(&mut header)?;
        Ok(Self {
            header,
            header_metadata,
            offsets,
            fixed_reference,
            end,
            max_atoms,
            max_frames,
        })
    }
    /// Control record from the source used to build the index. Its time
    /// fields retain the source convention and are not converted to ps.
    pub fn header(&self) -> &DcdHeader {
        &self.header_metadata
    }
    pub fn len(&self) -> usize {
        self.offsets.len()
    }
    pub fn is_empty(&self) -> bool {
        self.offsets.is_empty()
    }
    /// Read a frame by zero-based index; no modification detection is guaranteed.
    pub fn read_frame<R: Read + Seek>(
        &self,
        input: &mut R,
        index: usize,
    ) -> Result<DcdFrame, DcdIndexError> {
        let offset = *self.offsets.get(index).ok_or(DcdIndexError::OutOfRange)?;
        let end = self.offsets.get(index + 1).copied().unwrap_or(self.end);
        let len = end
            .checked_sub(offset)
            .ok_or(DcdIndexError::InvalidOffset)?;
        input.seek(SeekFrom::Start(offset))?;
        let total = (self.header.len() as u64)
            .checked_add(len)
            .ok_or(DcdIndexError::InvalidOffset)?;
        let source = Cursor::new(&self.header).chain(input.take(len));
        let mut reader = DcdReader::new(source, total, self.max_atoms, self.max_frames)?;
        if index > 0
            && let Some(reference) = &self.fixed_reference
        {
            reader.use_fixed_reference(reference)?;
        }
        let frame = reader.next().ok_or(DcdIndexError::SourceChanged)??;
        if reader.consumed() != total {
            return Err(DcdIndexError::SourceChanged);
        }
        Ok(frame)
    }
}
