//! Bounded seek index for variable-length XTC frames.
use crate::{
    Frame,
    xtc::{XtcError, XtcFrame, XtcReader},
};
use std::io::{self, Read, Seek, SeekFrom};

#[derive(Debug)]
#[non_exhaustive]
pub enum XtcIndexError {
    Io(io::Error),
    Frame(XtcError),
    OutOfRange,
    InvalidOffset,
    SourceChanged,
}
impl From<io::Error> for XtcIndexError {
    fn from(value: io::Error) -> Self {
        Self::Io(value)
    }
}
impl From<XtcError> for XtcIndexError {
    fn from(value: XtcError) -> Self {
        Self::Frame(value)
    }
}
/// An index refers to the same unchanged input. It does not authenticate file
/// content; rebuilding is required if the source may have changed.
#[derive(Debug)]
pub struct XtcIndex {
    offsets: Vec<u64>,
    end: u64,
    max_atoms: usize,
}
impl XtcIndex {
    /// Validate all frames and record offsets starting at the current stream
    /// position. Holds at most one decoded frame and `max_frames` offsets.
    pub fn build<R: Read + Seek>(
        input: &mut R,
        max_bytes: u64,
        max_atoms: usize,
        max_frames: usize,
    ) -> Result<Self, XtcIndexError> {
        let start = input.stream_position()?;
        let mut reader = XtcReader::new(input, max_bytes, max_atoms, max_frames);
        let mut offsets = Vec::new();
        loop {
            let offset = start
                .checked_add(reader.consumed())
                .ok_or(XtcIndexError::InvalidOffset)?;
            match reader.next() {
                Some(Ok(_)) => offsets.push(offset),
                Some(Err(e)) => return Err(e.into()),
                None => break,
            }
        }
        let end = start
            .checked_add(reader.consumed())
            .ok_or(XtcIndexError::InvalidOffset)?;
        Ok(Self {
            offsets,
            end,
            max_atoms,
        })
    }
    /// Record offsets from frame headers without decoding coordinates, starting
    /// at the current stream position. Headers, the atom count, compressed
    /// stream parameters, payload lengths, padding and truncation are checked
    /// as in [`XtcIndex::build`]; the packed coordinates of each frame are
    /// decoded and validated only when [`XtcIndex::read_frame`] reads it.
    /// Use [`XtcIndex::build`] when every frame must be proven decodable first.
    pub fn scan<R: Read + Seek>(
        input: &mut R,
        max_bytes: u64,
        max_atoms: usize,
        max_frames: usize,
    ) -> Result<Self, XtcIndexError> {
        let start = input.stream_position()?;
        let mut reader = XtcReader::new(input, max_bytes, max_atoms, max_frames);
        let mut offsets = Vec::new();
        loop {
            let offset = start
                .checked_add(reader.consumed())
                .ok_or(XtcIndexError::InvalidOffset)?;
            match reader.skip_frame() {
                Some(Ok(())) => offsets.push(offset),
                Some(Err(e)) => return Err(e.into()),
                None => break,
            }
        }
        let end = start
            .checked_add(reader.consumed())
            .ok_or(XtcIndexError::InvalidOffset)?;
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
    /// Seek to and decode one common frame within its recorded byte span.
    pub fn read_frame<R: Read + Seek>(
        &self,
        input: &mut R,
        index: usize,
    ) -> Result<Frame, XtcIndexError> {
        self.read_frame_with_metadata(input, index).map(|x| x.frame)
    }

    /// Seek to a frame and retain its XTC precision, when the source encoding
    /// stores one. As with sequential reading, raw-float frames return `None`.
    pub fn read_frame_with_metadata<R: Read + Seek>(
        &self,
        input: &mut R,
        index: usize,
    ) -> Result<XtcFrame, XtcIndexError> {
        let start = *self.offsets.get(index).ok_or(XtcIndexError::OutOfRange)?;
        let end = self.offsets.get(index + 1).copied().unwrap_or(self.end);
        let length = end.checked_sub(start).ok_or(XtcIndexError::InvalidOffset)?;
        input.seek(SeekFrom::Start(start))?;
        let mut reader = XtcReader::new(input, length, self.max_atoms, 1);
        let frame = reader
            .next_with_metadata()
            .ok_or(XtcIndexError::SourceChanged)??;
        if reader.consumed() != length {
            return Err(XtcIndexError::SourceChanged);
        }
        Ok(frame)
    }
}
