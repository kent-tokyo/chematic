//! Convert already parsed DL-POLY HISTORY frames to common trajectory frames.
use crate::Frame;
use chematic_mol::{DlpolyHistory, DlpolyHistoryError, DlpolyHistoryFrame};

#[derive(Debug)]
#[non_exhaustive]
pub enum HistoryError {
    InvalidSource(DlpolyHistoryError),
    InvalidUnits,
    IdentityChanged,
    NumericOverflow,
}

/// A common frame together with the unmodified source frame. Force, charge,
/// mass, label and timestep are retained on `source` in source units.
pub struct HistoryFrame<'a> {
    pub frame: Frame,
    pub source: &'a DlpolyHistoryFrame,
}

/// Iterator over an existing parsed HISTORY document. The existing parser
/// materializes the document; this adapter does not make that parser streaming.
pub struct HistoryFrames<'a> {
    history: &'a DlpolyHistory,
    names: Vec<&'a str>,
    next: usize,
    length_to_angstrom: f64,
    velocity_to_angstrom_per_ps: f64,
    failed: bool,
}
impl<'a> HistoryFrames<'a> {
    /// DL-POLY units are external to HISTORY. Supply explicit conversions to
    /// Å and Å/ps; no elapsed time is inferred from the integration timestep.
    pub fn new(
        history: &'a DlpolyHistory,
        length_to_angstrom: f64,
        velocity_to_angstrom_per_ps: f64,
    ) -> Result<Self, HistoryError> {
        if !length_to_angstrom.is_finite()
            || length_to_angstrom <= 0.
            || !velocity_to_angstrom_per_ps.is_finite()
            || velocity_to_angstrom_per_ps <= 0.
        {
            return Err(HistoryError::InvalidUnits);
        }
        history.validate().map_err(HistoryError::InvalidSource)?;
        let mut names = vec![""; history.atom_count];
        for atom in &history.frames[0].atoms {
            names[atom.index - 1] = &atom.name;
        }
        Ok(Self {
            history,
            names,
            next: 0,
            length_to_angstrom,
            velocity_to_angstrom_per_ps,
            failed: false,
        })
    }
    fn convert(&self, source: &'a DlpolyHistoryFrame) -> Result<HistoryFrame<'a>, HistoryError> {
        let mut positions = vec![[0.; 3]; self.history.atom_count];
        let mut velocities =
            (self.history.keytrj >= 1).then(|| vec![[0.; 3]; self.history.atom_count]);
        for atom in &source.atoms {
            let i = atom.index - 1;
            if self.names[i] != atom.name {
                return Err(HistoryError::IdentityChanged);
            }
            positions[i] = atom.position.map(|v| v * self.length_to_angstrom);
            if let (Some(result), Some(velocity)) = (&mut velocities, atom.velocity) {
                result[i] = velocity.map(|v| v * self.velocity_to_angstrom_per_ps);
            }
        }
        let cell = source
            .cell_vectors
            .map(|m| m.map(|r| r.map(|v| v * self.length_to_angstrom)));
        if positions
            .iter()
            .flatten()
            .chain(velocities.iter().flatten().flatten())
            .chain(cell.iter().flatten().flatten())
            .any(|v| !v.is_finite())
        {
            return Err(HistoryError::NumericOverflow);
        }
        let step = i64::try_from(source.step).map_err(|_| HistoryError::NumericOverflow)?;
        Ok(HistoryFrame {
            frame: Frame {
                positions,
                velocities,
                forces: None,
                cell,
                time_ps: None,
                step: Some(step),
            },
            source,
        })
    }
}
impl<'a> Iterator for HistoryFrames<'a> {
    type Item = Result<HistoryFrame<'a>, HistoryError>;
    fn next(&mut self) -> Option<Self::Item> {
        if self.failed {
            return None;
        }
        let source = self.history.frames.get(self.next)?;
        let result = self.convert(source);
        self.next += 1;
        if result.is_err() {
            self.failed = true;
        }
        Some(result)
    }
}
