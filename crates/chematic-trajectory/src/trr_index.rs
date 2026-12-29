//! Build a bounded frame-offset index for seekable TRR input.
use crate::trr::{TrrError, TrrFrame, TrrReader};
use std::io::{self, Read, Seek, SeekFrom};

#[derive(Debug)]
#[non_exhaustive]
pub enum TrrIndexError {
    Io(io::Error),
    Frame(TrrError),
    OutOfRange,
    InvalidOffset,
    SourceChanged,
}
impl From<io::Error> for TrrIndexError {
    fn from(value: io::Error) -> Self {
        Self::Io(value)
    }
}
impl From<TrrError> for TrrIndexError {
    fn from(value: TrrError) -> Self {
        Self::Frame(value)
    }
}

/// Offsets refer to the stream used to build this index. An index does not
/// authenticate a source: callers must use the same unchanged input.
#[derive(Debug)]
pub struct TrrIndex {
    offsets: Vec<u64>,
    end: u64,
    max_atoms: usize,
}
impl TrrIndex {
    /// Fully validate frames while building offsets from the current position.
    /// Keeps one frame and at most `max_frames` offsets in memory.
    pub fn build<R: Read + Seek>(
        input: &mut R,
        max_bytes: u64,
        max_atoms: usize,
        max_frames: usize,
    ) -> Result<Self, TrrIndexError> {
        let start = input.stream_position()?;
        let mut reader = TrrReader::new(input, max_bytes, max_atoms, max_frames);
        let mut offsets = Vec::new();
        loop {
            let offset = start
                .checked_add(reader.consumed())
                .ok_or(TrrIndexError::InvalidOffset)?;
            match reader.next() {
                Some(Ok(_)) => offsets.push(offset),
                Some(Err(err)) => return Err(err.into()),
                None => break,
            }
        }
        let end = start
            .checked_add(reader.consumed())
            .ok_or(TrrIndexError::InvalidOffset)?;
        Ok(Self {
            offsets,
            end,
            max_atoms,
        })
    }
    pub fn len(&self) -> usize {
        self.offsets.len()
    }
    pub fn is_empty(&self) -> bool {
        self.offsets.is_empty()
    }
    /// Seek and read one frame, constrained to its recorded byte span.
    pub fn read_frame<R: Read + Seek>(
        &self,
        input: &mut R,
        index: usize,
    ) -> Result<TrrFrame, TrrIndexError> {
        let start = *self.offsets.get(index).ok_or(TrrIndexError::OutOfRange)?;
        let end = self.offsets.get(index + 1).copied().unwrap_or(self.end);
        let size = end.checked_sub(start).ok_or(TrrIndexError::InvalidOffset)?;
        input.seek(SeekFrom::Start(start))?;
        let mut reader = TrrReader::new(input, size, self.max_atoms, 1);
        let frame = reader.next().ok_or(TrrIndexError::SourceChanged)??;
        if reader.consumed() != size {
            return Err(TrrIndexError::SourceChanged);
        }
        Ok(frame)
    }
}
