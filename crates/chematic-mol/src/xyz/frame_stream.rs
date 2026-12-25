//! Frame-stream state shared by the plain and Extended XYZ readers.
//!
//! Plain XYZ and Extended XYZ differ only in how one frame block is parsed.
//! The resource limits, blank-line tolerance, stop-on-first-error behavior and
//! batch bookkeeping are identical, so they live here once and the public
//! reader types delegate to them with their own frame parser.

use super::*;

/// Parses one frame from the start of `text`, returning the unparsed rest.
pub(super) type FrameParser<T = XyzFrame> = for<'t> fn(&'t str) -> Result<(T, &'t str), XyzError>;

/// In-memory multi-frame cursor.
pub(super) struct TextFrames<'a> {
    remaining: &'a str,
    limits: XyzParseLimits,
    input_validated: bool,
    frames_read: usize,
}

impl<'a> TextFrames<'a> {
    pub(super) fn new(input: &'a str, limits: XyzParseLimits) -> Self {
        Self {
            remaining: input,
            limits,
            input_validated: false,
            frames_read: 0,
        }
    }

    pub(super) fn next_frame(&mut self, parse: FrameParser) -> Option<Result<XyzFrame, XyzError>> {
        if !self.input_validated {
            self.input_validated = true;
            if let Err(error) = validate_xyz_input_limits(self.remaining, &self.limits) {
                self.remaining = "";
                return Some(Err(error));
            }
        }
        // A run of blank lines between frames is not part of the spec (each
        // frame is self-delimited by its own count line, no separator) but
        // is tolerated here -- some multi-frame XYZ writers leave a
        // trailing blank line at EOF.
        if self.remaining.trim().is_empty() {
            return None;
        }
        let leading_blank =
            self.remaining.len() - self.remaining.trim_start_matches(['\n', '\r']).len();
        self.remaining = &self.remaining[leading_blank..];

        let count_line = next_line(self.remaining)
            .map(|(line, _)| line)
            .unwrap_or("");
        if let Ok(declared) = count_line.trim().parse::<usize>()
            && declared > self.limits.max_atoms_per_frame
        {
            self.remaining = "";
            return Some(Err(XyzError::ResourceLimit {
                resource: "atoms per frame",
                actual: declared,
                limit: self.limits.max_atoms_per_frame,
            }));
        }
        self.frames_read = self.frames_read.saturating_add(1);
        if self.frames_read > self.limits.max_frames {
            self.remaining = "";
            return Some(Err(XyzError::ResourceLimit {
                resource: "frames",
                actual: self.frames_read,
                limit: self.limits.max_frames,
            }));
        }

        match parse(self.remaining) {
            Ok((frame, rest)) => {
                self.remaining = rest;
                Some(Ok(frame))
            }
            Err(e) => {
                self.remaining = "";
                Some(Err(e))
            }
        }
    }
}

/// Streaming cursor over a [`std::io::BufRead`] source that retains one frame
/// block at a time.
pub(super) struct BufFrames<R: std::io::BufRead> {
    reader: R,
    block: String,
    line: String,
    limits: XyzParseLimits,
    bytes_read: usize,
    frames_read: usize,
    done: bool,
}

impl<R: std::io::BufRead> BufFrames<R> {
    pub(super) fn new(reader: R, limits: XyzParseLimits) -> Self {
        Self {
            reader,
            block: String::new(),
            line: String::new(),
            limits,
            bytes_read: 0,
            frames_read: 0,
            done: false,
        }
    }

    fn read_line(&mut self) -> Result<bool, XyzError> {
        self.line.clear();
        let bytes =
            self.reader
                .read_line(&mut self.line)
                .map_err(|error| XyzError::InvalidAtomLine {
                    line: 0,
                    detail: format!("I/O error: {error}"),
                })?;
        if bytes == 0 {
            return Ok(false);
        }
        self.bytes_read = self.bytes_read.saturating_add(bytes);
        if self.bytes_read > self.limits.max_input_bytes {
            return Err(XyzError::ResourceLimit {
                resource: "input bytes",
                actual: self.bytes_read,
                limit: self.limits.max_input_bytes,
            });
        }
        let length = self.line.trim_end_matches(['\n', '\r']).len();
        if length > self.limits.max_line_bytes {
            return Err(XyzError::ResourceLimit {
                resource: "line bytes",
                actual: length,
                limit: self.limits.max_line_bytes,
            });
        }
        Ok(true)
    }

    pub(super) fn next_frame<T>(&mut self, parse: FrameParser<T>) -> Option<Result<T, XyzError>> {
        if self.done {
            return None;
        }

        // Skip optional blank separators between trajectory frames.
        loop {
            match self.read_line() {
                Ok(true) if !self.line.trim().is_empty() => break,
                Ok(true) => continue,
                Ok(false) => {
                    self.done = true;
                    return None;
                }
                Err(error) => {
                    self.done = true;
                    return Some(Err(error));
                }
            }
        }

        let count_line = self.line.clone();
        let declared = match count_line.trim().parse::<usize>() {
            Ok(count) => count,
            Err(_) => {
                self.done = true;
                return Some(Err(XyzError::InvalidCountLine {
                    line: 1,
                    raw: count_line.trim_end().to_string(),
                }));
            }
        };
        if declared > self.limits.max_atoms_per_frame {
            self.done = true;
            return Some(Err(XyzError::ResourceLimit {
                resource: "atoms per frame",
                actual: declared,
                limit: self.limits.max_atoms_per_frame,
            }));
        }
        self.frames_read = self.frames_read.saturating_add(1);
        if self.frames_read > self.limits.max_frames {
            self.done = true;
            return Some(Err(XyzError::ResourceLimit {
                resource: "frames",
                actual: self.frames_read,
                limit: self.limits.max_frames,
            }));
        }

        self.block.clear();
        self.block.push_str(&count_line);
        for _ in 0..declared.saturating_add(1) {
            match self.read_line() {
                Ok(true) => self.block.push_str(&self.line),
                Ok(false) => {
                    self.done = true;
                    return Some(Err(XyzError::AtomCountMismatch {
                        declared,
                        found: self.block.lines().count().saturating_sub(2),
                    }));
                }
                Err(error) => {
                    self.done = true;
                    return Some(Err(error));
                }
            }
        }

        match parse(&self.block) {
            Ok((frame, _)) => Some(Ok(frame)),
            Err(error) => {
                self.done = true;
                Some(Err(error))
            }
        }
    }
}

/// Pull-based batching state: pulling the next batch is the backpressure
/// boundary and cancellation stops before the next batch is read.
pub(super) struct BatchState {
    pub(super) batch_size: usize,
    pub(super) cancelled: bool,
    exhausted: bool,
    pub(super) frames_emitted: usize,
    pub(super) batches_emitted: usize,
}

impl BatchState {
    pub(super) fn new(batch_size: usize) -> Self {
        assert!(batch_size > 0, "batch_size must be greater than zero");
        Self {
            batch_size,
            cancelled: false,
            exhausted: false,
            frames_emitted: 0,
            batches_emitted: 0,
        }
    }

    /// `running`, `complete`, or `cancelled`.
    pub(super) fn status(&self) -> &'static str {
        if self.cancelled {
            "cancelled"
        } else if self.exhausted {
            "complete"
        } else {
            "running"
        }
    }

    /// Pull up to `batch_size` items; returns the batch sequence number and
    /// the items, or `None` once cancelled or exhausted.
    pub(super) fn pull<T>(
        &mut self,
        mut next: impl FnMut() -> Option<T>,
    ) -> Option<(usize, Vec<T>)> {
        if self.cancelled || self.exhausted {
            return None;
        }
        let mut frames = Vec::with_capacity(self.batch_size);
        while frames.len() < self.batch_size {
            match next() {
                Some(frame) => frames.push(frame),
                None => {
                    self.exhausted = true;
                    break;
                }
            }
        }
        if frames.is_empty() {
            return None;
        }
        let sequence = self.batches_emitted;
        self.frames_emitted += frames.len();
        self.batches_emitted += 1;
        Some((sequence, frames))
    }
}
