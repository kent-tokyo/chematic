//! Bounded streaming output of labeled GRO frames.
use crate::Frame;
use chematic_mol::{GroFrame, GroParseLimits};
use std::fmt::Write as _;
use std::io::{self, Write};

#[derive(Debug)]
#[non_exhaustive]
pub enum GroWriteError {
    Invalid(&'static str),
    IdentityChanged,
    Limit,
    Io(io::Error),
    Failed,
}

type Identity = (u32, String, String, u32);

/// Write concatenated GRO frames, preserving atom labels, cell and velocities.
/// Coordinates are rounded to `precision` decimal places in nm; velocities
/// use one extra decimal place in nm/ps. Box components use ten decimals in
/// nm. Source text and caller-supplied element annotations are not serialized;
/// the latter must be absent. Failed validation writes no part of that frame.
/// An I/O error may leave a partial frame and disables subsequent writes.
pub struct GroTrajectoryWriter<W> {
    output: W,
    limits: GroParseLimits,
    precision: usize,
    max_total_bytes: u64,
    max_frames: usize,
    total: u64,
    frames: usize,
    identity: Option<Vec<Identity>>,
    failed: bool,
}

impl<W: Write> GroTrajectoryWriter<W> {
    pub fn new(
        output: W,
        limits: GroParseLimits,
        precision: usize,
        max_total_bytes: u64,
        max_frames: usize,
    ) -> Result<Self, GroWriteError> {
        if !(1..=9).contains(&precision) {
            return Err(GroWriteError::Invalid("precision must be 1..=9"));
        }
        Ok(Self {
            output,
            limits,
            precision,
            max_total_bytes,
            max_frames,
            total: 0,
            frames: 0,
            identity: None,
            failed: false,
        })
    }

    /// Recover the underlying output; callers must handle any prior error.
    pub fn into_inner(self) -> W {
        self.output
    }

    /// Write common-frame geometry using the GRO atom labels and title in
    /// `template`. Positions/cell are converted from Å to nm and velocities
    /// from Å/ps to nm/ps. Forces, step and time are rejected because this
    /// projection cannot encode them without an explicit policy. The title is
    /// copied verbatim; an embedded time in it is not interpreted or updated.
    pub fn write_projected(
        &mut self,
        template: &GroFrame,
        frame: &Frame,
    ) -> Result<(), GroWriteError> {
        if self.failed {
            return Err(GroWriteError::Failed);
        }
        let count = template.atoms.len();
        if count == 0 || count > self.limits.max_atoms || self.frames >= self.max_frames {
            return Err(GroWriteError::Limit);
        }
        if frame.forces.is_some() || frame.time_ps.is_some() || frame.step.is_some() {
            return Err(GroWriteError::Invalid(
                "forces, time or step are not encoded",
            ));
        }
        if frame.positions.len() != count
            || frame.velocities.as_ref().is_some_and(|v| v.len() != count)
        {
            return Err(GroWriteError::Invalid("atom count mismatch"));
        }
        validate_title(&template.title, self.limits.max_line_len)?;
        validate_labels(template)?;
        preflight_rows(
            count,
            self.precision,
            frame.velocities.is_some(),
            &self.limits,
        )?;
        let mut atoms = template.atoms.clone();
        for (i, atom) in atoms.iter_mut().enumerate() {
            atom.position_nm = frame.positions[i].map(|x| x * 0.1);
            atom.velocity_nm_per_ps = frame.velocities.as_ref().map(|v| v[i].map(|x| x * 0.1));
        }
        let matrix = frame
            .cell
            .unwrap_or([[0.0; 3]; 3])
            .map(|row| row.map(|x| x * 0.1));
        let nine = [
            matrix[0][0],
            matrix[1][1],
            matrix[2][2],
            matrix[0][1],
            matrix[0][2],
            matrix[1][0],
            matrix[1][2],
            matrix[2][0],
            matrix[2][1],
        ];
        let length = if template.box_values_nm.len() == 9 || nine[3..].iter().any(|&v| v != 0.0) {
            9
        } else {
            3
        };
        let projected = GroFrame {
            title: template.title.clone(),
            atoms,
            box_values_nm: nine[..length].to_vec(),
            box_vectors_nm: matrix,
            source_text: String::new(),
        };
        self.write_frame(&projected)
    }

    pub fn write_frame(&mut self, frame: &GroFrame) -> Result<(), GroWriteError> {
        if self.failed {
            return Err(GroWriteError::Failed);
        }
        if self.frames >= self.max_frames
            || frame.atoms.is_empty()
            || frame.atoms.len() > self.limits.max_atoms
        {
            return Err(GroWriteError::Limit);
        }
        validate_title(&frame.title, self.limits.max_line_len)?;
        validate_labels(frame)?;
        preflight_rows(
            frame.atoms.len(),
            self.precision,
            frame.atoms[0].velocity_nm_per_ps.is_some(),
            &self.limits,
        )?;
        let mut identity: Vec<Identity> = Vec::new();
        identity
            .try_reserve_exact(frame.atoms.len())
            .map_err(|_| GroWriteError::Limit)?;
        identity.extend(frame.atoms.iter().map(|a| {
            (
                a.residue_number,
                a.residue_name.clone(),
                a.atom_name.clone(),
                a.atom_number,
            )
        }));
        if self.identity.as_ref().is_some_and(|old| old != &identity) {
            return Err(GroWriteError::IdentityChanged);
        }
        let data = encode(frame, self.precision, &self.limits)?;
        let total = self
            .total
            .checked_add(data.len() as u64)
            .ok_or(GroWriteError::Limit)?;
        if total > self.max_total_bytes {
            return Err(GroWriteError::Limit);
        }
        if let Err(error) = self.output.write_all(data.as_bytes()) {
            self.failed = true;
            return Err(GroWriteError::Io(error));
        }
        self.total = total;
        self.frames += 1;
        self.identity = Some(identity);
        Ok(())
    }
}

fn field(value: f64, width: usize, decimals: usize) -> Result<String, GroWriteError> {
    if !value.is_finite() {
        return Err(GroWriteError::Invalid("nonfinite number"));
    }
    let result = format!("{value:>width$.decimals$}");
    if result.len() != width {
        return Err(GroWriteError::Invalid("number exceeds field width"));
    }
    Ok(result)
}

fn valid_name(name: &str) -> bool {
    (1..=5).contains(&name.len()) && name.bytes().all(|b| b.is_ascii_graphic())
}

fn validate_title(title: &str, max_line_len: usize) -> Result<(), GroWriteError> {
    if title.len() > max_line_len || title.contains(['\n', '\r', '\0']) {
        return Err(GroWriteError::Invalid("title"));
    }
    Ok(())
}

fn validate_labels(frame: &GroFrame) -> Result<(), GroWriteError> {
    if frame.atoms.iter().any(|atom| {
        atom.residue_number > 99999
            || atom.atom_number > 99999
            || !valid_name(&atom.residue_name)
            || !valid_name(&atom.atom_name)
            || atom.element.is_some()
    }) {
        return Err(GroWriteError::Invalid("atom labels or element"));
    }
    Ok(())
}

fn preflight_rows(
    count: usize,
    precision: usize,
    has_velocity: bool,
    limits: &GroParseLimits,
) -> Result<(), GroWriteError> {
    let row_len = 20 + (precision + 5) * if has_velocity { 6 } else { 3 };
    if row_len > limits.max_line_len
        || count
            .checked_mul(row_len + 1)
            .is_none_or(|bytes| bytes > limits.max_input_bytes)
    {
        return Err(GroWriteError::Limit);
    }
    Ok(())
}

fn box_line(frame: &GroFrame, limit: usize) -> Result<String, GroWriteError> {
    let m = frame.box_vectors_nm;
    let values = [
        m[0][0], m[1][1], m[2][2], m[0][1], m[0][2], m[1][0], m[1][2], m[2][0], m[2][1],
    ];
    if !matches!(frame.box_values_nm.len(), 3 | 9)
        || frame.box_values_nm.iter().zip(values).any(|(a, b)| *a != b)
        || (frame.box_values_nm.len() == 3 && values[3..].iter().any(|v| *v != 0.0))
        || values.iter().any(|v| !v.is_finite())
    {
        return Err(GroWriteError::Invalid("inconsistent box"));
    }
    let has_cell = values.iter().any(|v| *v != 0.0);
    if has_cell {
        chematic_crystal::Lattice::from_matrix(m)
            .map_err(|_| GroWriteError::Invalid("cell geometry"))?;
    }
    let mut out = String::new();
    let mut rounded = [0.0; 9];
    for (i, value) in values.iter().take(frame.box_values_nm.len()).enumerate() {
        if i > 0 {
            out.push(' ');
        }
        let text = format!("{value:.10}");
        rounded[i] = text
            .parse()
            .map_err(|_| GroWriteError::Invalid("box number"))?;
        out.push_str(&text);
    }
    if out.len() > limit {
        return Err(GroWriteError::Limit);
    }
    if has_cell {
        let cell = [
            [rounded[0], rounded[3], rounded[4]],
            [rounded[5], rounded[1], rounded[6]],
            [rounded[7], rounded[8], rounded[2]],
        ];
        chematic_crystal::Lattice::from_matrix(cell)
            .map_err(|_| GroWriteError::Invalid("cell geometry after rounding"))?;
    }
    Ok(out)
}

fn encode(
    frame: &GroFrame,
    precision: usize,
    limits: &GroParseLimits,
) -> Result<String, GroWriteError> {
    let width = precision + 5;
    let has_velocity = frame.atoms[0].velocity_nm_per_ps.is_some();
    let row_len = 20 + width * if has_velocity { 6 } else { 3 };
    if row_len > limits.max_line_len {
        return Err(GroWriteError::Limit);
    }
    let box_line = box_line(frame, limits.max_line_len)?;
    let count = frame.atoms.len().to_string();
    if count.len() > limits.max_line_len {
        return Err(GroWriteError::Limit);
    }
    let length = frame
        .atoms
        .len()
        .checked_mul(row_len + 1)
        .and_then(|n| n.checked_add(frame.title.len()))
        .and_then(|n| n.checked_add(count.len()))
        .and_then(|n| n.checked_add(box_line.len()))
        .and_then(|n| n.checked_add(3))
        .ok_or(GroWriteError::Limit)?;
    if length > limits.max_input_bytes {
        return Err(GroWriteError::Limit);
    }
    let mut out = String::new();
    out.try_reserve(length).map_err(|_| GroWriteError::Limit)?;
    writeln!(out, "{}\n{}", frame.title, frame.atoms.len()).unwrap();
    for atom in &frame.atoms {
        if atom.velocity_nm_per_ps.is_some() != has_velocity {
            return Err(GroWriteError::Invalid("partial velocities"));
        }
        write!(
            out,
            "{:>5}{:<5}{:>5}{:>5}",
            atom.residue_number, atom.residue_name, atom.atom_name, atom.atom_number
        )
        .unwrap();
        for value in atom.position_nm {
            out.push_str(&field(value, width, precision)?);
        }
        if let Some(velocity) = atom.velocity_nm_per_ps {
            for value in velocity {
                out.push_str(&field(value, width, precision + 1)?);
            }
        }
        out.push('\n');
    }
    writeln!(out, "{box_line}").unwrap();
    debug_assert_eq!(out.len(), length);
    Ok(out)
}
