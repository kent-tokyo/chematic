//! Bounded concatenated GRO frames using the existing single-frame parser.
use crate::Frame;
use chematic_mol::{GroError, GroFrame, GroParseLimits, parse_gro_with_limits};
use std::io::{self, BufRead, Read};

type Identity = (u32, String, String, u32);
#[derive(Debug)]
#[non_exhaustive]
pub enum GroTrajectoryError {
    Io(io::Error),
    Utf8,
    Truncated,
    Limit,
    InvalidCount,
    InvalidFrame(GroError),
    IdentityChanged,
    PartialVelocities,
    InvalidCell,
    NumericOverflow,
}

pub struct GroTrajectoryFrame {
    pub frame: Frame,
    pub source: GroFrame,
}
pub struct GroTrajectoryReader<R> {
    input: R,
    limits: GroParseLimits,
    max_total_bytes: u64,
    max_frames: usize,
    total: u64,
    frames: usize,
    identity: Option<Vec<Identity>>,
    done: bool,
}
impl<R: BufRead> GroTrajectoryReader<R> {
    pub fn new(input: R, limits: GroParseLimits, max_total_bytes: u64, max_frames: usize) -> Self {
        Self {
            input,
            limits,
            max_total_bytes,
            max_frames,
            total: 0,
            frames: 0,
            identity: None,
            done: false,
        }
    }
    fn line(&mut self) -> Result<Option<String>, GroTrajectoryError> {
        if self
            .input
            .fill_buf()
            .map_err(GroTrajectoryError::Io)?
            .is_empty()
        {
            return Ok(None);
        }
        let remaining = self.max_total_bytes.saturating_sub(self.total);
        if remaining == 0 {
            return Err(GroTrajectoryError::Limit);
        }
        let line_limit = self
            .limits
            .max_line_len
            .checked_add(2)
            .ok_or(GroTrajectoryError::Limit)?;
        let cap = (line_limit as u64).min(remaining.saturating_add(1));
        let mut data = Vec::new();
        self.input
            .by_ref()
            .take(cap)
            .read_until(b'\n', &mut data)
            .map_err(GroTrajectoryError::Io)?;
        self.total = self
            .total
            .checked_add(data.len() as u64)
            .ok_or(GroTrajectoryError::Limit)?;
        if self.total > self.max_total_bytes {
            return Err(GroTrajectoryError::Limit);
        }
        let text = String::from_utf8(data).map_err(|_| GroTrajectoryError::Utf8)?;
        if text.trim_end_matches(['\n', '\r']).len() > self.limits.max_line_len {
            return Err(GroTrajectoryError::Limit);
        }
        if !text.ends_with('\n')
            && text.len() as u64 == cap
            && !self
                .input
                .fill_buf()
                .map_err(GroTrajectoryError::Io)?
                .is_empty()
        {
            return Err(GroTrajectoryError::Limit);
        }
        Ok(Some(text))
    }
    fn frame(&mut self, title: String) -> Result<GroTrajectoryFrame, GroTrajectoryError> {
        let count_line = self.line()?.ok_or(GroTrajectoryError::Truncated)?;
        let count: usize = count_line
            .trim()
            .parse()
            .map_err(|_| GroTrajectoryError::InvalidCount)?;
        if count == 0 || count > self.limits.max_atoms {
            return Err(GroTrajectoryError::Limit);
        }
        let mut text = title;
        text.push_str(&count_line);
        if text.len() > self.limits.max_input_bytes {
            return Err(GroTrajectoryError::Limit);
        }
        for _ in 0..=count {
            let line = self.line()?.ok_or(GroTrajectoryError::Truncated)?;
            let len = text
                .len()
                .checked_add(line.len())
                .ok_or(GroTrajectoryError::Limit)?;
            if len > self.limits.max_input_bytes {
                return Err(GroTrajectoryError::Limit);
            }
            text.push_str(&line);
        }
        let source =
            parse_gro_with_limits(&text, &self.limits).map_err(GroTrajectoryError::InvalidFrame)?;
        let identity: Vec<_> = source
            .atoms
            .iter()
            .map(|a| {
                (
                    a.residue_number,
                    a.residue_name.clone(),
                    a.atom_name.clone(),
                    a.atom_number,
                )
            })
            .collect();
        if self.identity.as_ref().is_some_and(|old| old != &identity) {
            return Err(GroTrajectoryError::IdentityChanged);
        }
        let velocity_count = source
            .atoms
            .iter()
            .filter(|a| a.velocity_nm_per_ps.is_some())
            .count();
        if velocity_count != 0 && velocity_count != count {
            return Err(GroTrajectoryError::PartialVelocities);
        }
        let positions: Vec<_> = source
            .atoms
            .iter()
            .map(|a| a.position_nm.map(|x| x * 10.))
            .collect();
        let velocities: Option<Vec<_>> = (velocity_count == count).then(|| {
            source
                .atoms
                .iter()
                .map(|a| a.velocity_nm_per_ps.unwrap().map(|x| x * 10.))
                .collect()
        });
        let box_angstrom = source.box_vectors_nm.map(|r| r.map(|x| x * 10.));
        if positions
            .iter()
            .flatten()
            .chain(velocities.iter().flatten().flatten())
            .chain(box_angstrom.iter().flatten())
            .any(|v| !v.is_finite())
        {
            return Err(GroTrajectoryError::NumericOverflow);
        }
        let cell = if box_angstrom.iter().flatten().all(|&x| x == 0.) {
            None
        } else {
            chematic_crystal::Lattice::from_matrix(box_angstrom)
                .map_err(|_| GroTrajectoryError::InvalidCell)?;
            Some(box_angstrom)
        };
        self.identity = Some(identity);
        Ok(GroTrajectoryFrame {
            frame: Frame {
                positions,
                velocities,
                forces: None,
                cell,
                time_ps: None,
                step: None,
            },
            source,
        })
    }
}
impl<R: BufRead> Iterator for GroTrajectoryReader<R> {
    type Item = Result<GroTrajectoryFrame, GroTrajectoryError>;
    fn next(&mut self) -> Option<Self::Item> {
        if self.done {
            return None;
        }
        let title = match self.line() {
            Ok(Some(line)) => line,
            Ok(None) => {
                self.done = true;
                return None;
            }
            Err(e) => {
                self.done = true;
                return Some(Err(e));
            }
        };
        if self.frames >= self.max_frames {
            self.done = true;
            return Some(Err(GroTrajectoryError::Limit));
        }
        let result = self.frame(title);
        if result.is_err() {
            self.done = true;
        } else {
            self.frames += 1;
        }
        Some(result)
    }
}
