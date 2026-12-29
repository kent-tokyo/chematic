//! Bounded, frame-at-a-time formatted DL-POLY Classic HISTORY reader.
use crate::{Frame, dlpoly::HistoryError};
use chematic_mol::{DlpolyHistoryFrame, DlpolyHistoryLimits, parse_dlpoly_history_with_limits};
use std::io::{self, BufRead, Read};

#[derive(Debug)]
#[non_exhaustive]
pub enum HistoryStreamError {
    Io(io::Error),
    Limit,
    InvalidHeader,
    Truncated,
    BlankRecord,
    NoFrames,
    Parse(chematic_mol::DlpolyHistoryError),
    Convert(HistoryError),
    IdentityChanged,
}

/// The original frame retains source units, force, mass, labels and timestep.
pub struct OwnedHistoryFrame {
    pub frame: Frame,
    pub source: DlpolyHistoryFrame,
}

/// The existing HISTORY parser validates one bounded frame at a time. Its
/// `max_input_bytes` applies to the copied header plus one frame; separate
/// `max_total_bytes` bounds the whole source. Atom records and frame limits
/// apply to the whole source. Input is consumed once and errors stop iteration.
/// Parser error line numbers refer to the header plus current frame, rather
/// than to the original whole-file line numbering.
pub struct HistoryStream<R> {
    input: R,
    limits: DlpolyHistoryLimits,
    max_total_bytes: u64,
    total: u64,
    header: String,
    atom_count: usize,
    records_per_frame: usize,
    frames: usize,
    names: Option<Vec<String>>,
    length_scale: f64,
    velocity_scale: f64,
    done: bool,
}
impl<R: BufRead> HistoryStream<R> {
    pub fn new(
        input: R,
        limits: DlpolyHistoryLimits,
        max_total_bytes: u64,
        length_scale: f64,
        velocity_scale: f64,
    ) -> Result<Self, HistoryStreamError> {
        if !length_scale.is_finite()
            || length_scale <= 0.
            || !velocity_scale.is_finite()
            || velocity_scale <= 0.
        {
            return Err(HistoryStreamError::Convert(HistoryError::InvalidUnits));
        }
        let mut stream = Self {
            input,
            limits,
            max_total_bytes,
            total: 0,
            header: String::new(),
            atom_count: 0,
            records_per_frame: 0,
            frames: 0,
            names: None,
            length_scale,
            velocity_scale,
            done: false,
        };
        let title = stream.line()?.ok_or(HistoryStreamError::Truncated)?;
        let header = stream.line()?.ok_or(HistoryStreamError::Truncated)?;
        if title.trim_end_matches(['\r', '\n']).len() > 80 {
            return Err(HistoryStreamError::InvalidHeader);
        }
        let values = header_fields(&header)?;
        let key: usize = values[0]
            .parse()
            .map_err(|_| HistoryStreamError::InvalidHeader)?;
        let imcon: usize = values[1]
            .parse()
            .map_err(|_| HistoryStreamError::InvalidHeader)?;
        let atoms: usize = values[2]
            .parse()
            .map_err(|_| HistoryStreamError::InvalidHeader)?;
        if key > 2 || imcon > 3 || atoms == 0 || atoms > limits.max_atoms {
            return Err(HistoryStreamError::InvalidHeader);
        }
        stream.atom_count = atoms;
        stream.records_per_frame = atoms
            .checked_mul(2 + key)
            .and_then(|n| n.checked_add(if imcon > 0 { 3 } else { 0 }))
            .ok_or(HistoryStreamError::Limit)?;
        stream.header = format!("{title}{header}");
        if stream.header.len() > limits.max_input_bytes {
            return Err(HistoryStreamError::Limit);
        }
        Ok(stream)
    }
    fn line(&mut self) -> Result<Option<String>, HistoryStreamError> {
        if self
            .input
            .fill_buf()
            .map_err(HistoryStreamError::Io)?
            .is_empty()
        {
            return Ok(None);
        }
        let remaining = self.max_total_bytes.saturating_sub(self.total);
        if remaining == 0 {
            return Err(HistoryStreamError::Limit);
        }
        let cap = 4098u64.min(remaining.saturating_add(1));
        let mut data = Vec::new();
        self.input
            .by_ref()
            .take(cap)
            .read_until(b'\n', &mut data)
            .map_err(HistoryStreamError::Io)?;
        self.total = self
            .total
            .checked_add(data.len() as u64)
            .ok_or(HistoryStreamError::Limit)?;
        if self.total > self.max_total_bytes || !data.is_ascii() {
            return Err(HistoryStreamError::Limit);
        }
        let text = String::from_utf8(data).map_err(|_| HistoryStreamError::InvalidHeader)?;
        if text.trim_end_matches(['\r', '\n']).len() > 4096 {
            return Err(HistoryStreamError::Limit);
        }
        if !text.ends_with('\n')
            && text.len() as u64 == cap
            && !self
                .input
                .fill_buf()
                .map_err(HistoryStreamError::Io)?
                .is_empty()
        {
            return Err(HistoryStreamError::Limit);
        }
        Ok(Some(text))
    }
    fn read_frame(&mut self, first: String) -> Result<OwnedHistoryFrame, HistoryStreamError> {
        if self.frames >= self.limits.max_frames
            || self
                .frames
                .checked_add(1)
                .and_then(|n| n.checked_mul(self.atom_count))
                .is_none_or(|n| n > self.limits.max_atom_records)
        {
            return Err(HistoryStreamError::Limit);
        }
        let mut text = self.header.clone();
        append(&mut text, &first, self.limits.max_input_bytes)?;
        for _ in 0..self.records_per_frame {
            let line = self.line()?.ok_or(HistoryStreamError::Truncated)?;
            append(&mut text, &line, self.limits.max_input_bytes)?;
        }
        let mut one = self.limits;
        one.max_frames = 1;
        one.max_atom_records = self.atom_count;
        let mut history =
            parse_dlpoly_history_with_limits(&text, &one).map_err(HistoryStreamError::Parse)?;
        let source = &history.frames[0];
        let mut names = vec![String::new(); self.atom_count];
        for atom in &source.atoms {
            names[atom.index - 1] = atom.name.clone();
        }
        if self.names.as_ref().is_some_and(|old| *old != names) {
            return Err(HistoryStreamError::IdentityChanged);
        }
        let mut positions = vec![[0.; 3]; self.atom_count];
        let mut velocities = (history.keytrj >= 1).then(|| vec![[0.; 3]; self.atom_count]);
        for atom in &source.atoms {
            let index = atom.index - 1;
            positions[index] = atom.position.map(|value| value * self.length_scale);
            if let (Some(output), Some(input)) = (&mut velocities, atom.velocity) {
                output[index] = input.map(|value| value * self.velocity_scale);
            }
        }
        let cell = source
            .cell_vectors
            .map(|vectors| vectors.map(|row| row.map(|v| v * self.length_scale)));
        if positions
            .iter()
            .flatten()
            .chain(velocities.iter().flatten().flatten())
            .chain(cell.iter().flatten().flatten())
            .any(|v| !v.is_finite())
        {
            return Err(HistoryStreamError::Convert(HistoryError::NumericOverflow));
        }
        let step = i64::try_from(source.step)
            .map_err(|_| HistoryStreamError::Convert(HistoryError::NumericOverflow))?;
        let frame = Frame {
            positions,
            velocities,
            forces: None,
            cell,
            time_ps: None,
            step: Some(step),
        };
        self.names = Some(names);
        self.frames += 1;
        Ok(OwnedHistoryFrame {
            frame,
            source: history.frames.remove(0),
        })
    }
}
fn append(text: &mut String, line: &str, cap: usize) -> Result<(), HistoryStreamError> {
    if text.len().checked_add(line.len()).is_none_or(|n| n > cap) {
        return Err(HistoryStreamError::Limit);
    }
    text.push_str(line);
    Ok(())
}
fn header_fields(header: &str) -> Result<Vec<&str>, HistoryStreamError> {
    let values: Vec<_> = header.split_whitespace().collect();
    if values.len() == 3 {
        return Ok(values);
    }
    let text = header.trim_end_matches(['\r', '\n']);
    if text.len() < 30 || !text[30..].trim().is_empty() {
        return Err(HistoryStreamError::InvalidHeader);
    }
    Ok(vec![
        text[0..10].trim(),
        text[10..20].trim(),
        text[20..30].trim(),
    ])
}
impl<R: BufRead> Iterator for HistoryStream<R> {
    type Item = Result<OwnedHistoryFrame, HistoryStreamError>;
    fn next(&mut self) -> Option<Self::Item> {
        if self.done {
            return None;
        }
        let result = (|| {
            let Some(first) = self.line()? else {
                return if self.frames == 0 {
                    Err(HistoryStreamError::NoFrames)
                } else {
                    Ok(None)
                };
            };
            if first.trim().is_empty() {
                while let Some(line) = self.line()? {
                    if !line.trim().is_empty() {
                        return Err(HistoryStreamError::BlankRecord);
                    }
                }
                return if self.frames == 0 {
                    Err(HistoryStreamError::NoFrames)
                } else {
                    Ok(None)
                };
            }
            self.read_frame(first).map(Some)
        })();
        match result {
            Ok(Some(frame)) => Some(Ok(frame)),
            Ok(None) => {
                self.done = true;
                None
            }
            Err(error) => {
                self.done = true;
                Some(Err(error))
            }
        }
    }
}
