//! `pw.x` output reader.

use super::{
    PWSCF_BOHR_ANGSTROM, PwscfError, PwscfFrame, PwscfFrameSource, PwscfLimits, PwscfOutput,
    PwscfRun, error, pwscf_label_element,
};

type Mat3 = [[f64; 3]; 3];

/// Read a `pw.x` output with default limits.
pub fn parse_pwscf_output(input: &str) -> Result<PwscfOutput, PwscfError> {
    parse_pwscf_output_with_limits(input, &PwscfLimits::default())
}

fn number(token: &str, line: usize) -> Result<f64, PwscfError> {
    match token.parse::<f64>() {
        Ok(v) if v.is_finite() => Ok(v),
        _ => Err(error(line, format!("invalid number '{token}'"))),
    }
}

/// Numbers between the `(` after `=` and the closing `)`:
/// `a(1) = ( 1.0 0.0 0.0 )`, `tau( 1) = ( 0.1 0.2 0.3 )`.
fn paren_triple(text: &str, line: usize) -> Result<[f64; 3], PwscfError> {
    let inner = text
        .split_once('=')
        .map(|(_, r)| r)
        .and_then(|r| r.trim().strip_prefix('('))
        .and_then(|r| r.split(')').next())
        .ok_or_else(|| error(line, "expected '= ( x y z )'"))?;
    triple(inner.split_whitespace(), line)
}

fn triple<'a>(
    mut tokens: impl Iterator<Item = &'a str>,
    line: usize,
) -> Result<[f64; 3], PwscfError> {
    let mut out = [0.0; 3];
    for value in &mut out {
        let token = tokens
            .next()
            .ok_or_else(|| error(line, "expected three numbers"))?;
        *value = number(token, line)?;
    }
    Ok(out)
}

/// First number after `=` (`! total energy = -43.1 Ry`).
fn after_equals(text: &str, line: usize) -> Result<f64, PwscfError> {
    let token = text
        .split_once('=')
        .and_then(|(_, r)| r.split_whitespace().next())
        .ok_or_else(|| error(line, "expected '= value'"))?;
    number(token, line)
}

fn scale(m: Mat3, s: f64) -> Mat3 {
    m.map(|row| row.map(|v| v * s))
}

/// Run state while its header is still being read.
#[derive(Default)]
struct Header {
    version: Option<String>,
    alat_bohr: Option<f64>,
    nat: Option<usize>,
    axes: Option<Mat3>,
}

struct Reader<'a> {
    lines: Vec<&'a str>,
    index: usize,
    limits: PwscfLimits,
    runs: Vec<PwscfRun>,
    header: Option<Header>,
    nat: usize,
    pending_cell: Option<Mat3>,
    in_final: bool,
    frames: usize,
}

/// Read a `pw.x` output. A file must contain at least one
/// `Program PWSCF` run whose header lists the atoms; malformed numbers in a
/// recognized block are refused with the line number.
pub fn parse_pwscf_output_with_limits(
    input: &str,
    limits: &PwscfLimits,
) -> Result<PwscfOutput, PwscfError> {
    if input.len() > limits.max_input_bytes {
        return Err(error(0, "input byte limit exceeded"));
    }
    let mut reader = Reader {
        lines: input.lines().collect(),
        index: 0,
        limits: *limits,
        runs: Vec::new(),
        header: None,
        nat: 0,
        pending_cell: None,
        in_final: false,
        frames: 0,
    };
    while reader.index < reader.lines.len() {
        let line = reader.lines[reader.index];
        reader.index += 1;
        reader.line(line)?;
    }
    if reader.header.is_some() {
        return Err(error(0, "the last run has no atomic positions"));
    }
    if reader.runs.is_empty() {
        return Err(error(0, "no 'Program PWSCF' run found"));
    }
    Ok(PwscfOutput { runs: reader.runs })
}

impl<'a> Reader<'a> {
    /// 1-based number of the line just consumed.
    fn here(&self) -> usize {
        self.index
    }

    fn next_line(&mut self) -> Result<&'a str, PwscfError> {
        let line = *self
            .lines
            .get(self.index)
            .ok_or_else(|| error(self.index, "unexpected end of file"))?;
        self.index += 1;
        Ok(line)
    }

    fn frame(&mut self) -> Option<&mut PwscfFrame> {
        self.runs.last_mut()?.frames.last_mut()
    }

    fn line(&mut self, line: &'a str) -> Result<(), PwscfError> {
        let trimmed = line.trim_start();
        if line.contains("Program PWSCF") {
            return self.start_run(line);
        }
        if self.header.is_some() {
            return self.header_line(line);
        }
        if self.runs.is_empty() {
            return Ok(());
        }
        if trimmed.starts_with("CELL_PARAMETERS") {
            self.pending_cell = Some(self.cell_card(trimmed)?);
        } else if trimmed.starts_with("ATOMIC_POSITIONS") {
            self.positions_card(trimmed)?;
        } else if trimmed.starts_with("Begin final coordinates") {
            self.in_final = true;
        } else if trimmed.starts_with("End final coordinates") {
            self.in_final = false;
        } else {
            self.result_line(line, trimmed)?;
        }
        Ok(())
    }

    fn start_run(&mut self, line: &str) -> Result<(), PwscfError> {
        if self.header.is_some() {
            return Err(error(
                self.here(),
                "a run started before the previous run listed its atoms",
            ));
        }
        let version = line
            .split_whitespace()
            .find(|t| t.starts_with("v."))
            .map(str::to_string);
        self.header = Some(Header {
            version,
            ..Header::default()
        });
        self.pending_cell = None;
        self.in_final = false;
        Ok(())
    }

    fn header_line(&mut self, line: &str) -> Result<(), PwscfError> {
        let at = self.here();
        let header = self.header.as_mut().expect("header");
        if line.contains("celldm(1)=") && header.alat_bohr.is_none() {
            let token = line
                .split("celldm(1)=")
                .nth(1)
                .and_then(|r| r.split_whitespace().next())
                .unwrap_or("");
            header.alat_bohr = Some(number(token, at)?);
        } else if line.contains("number of atoms/cell") {
            let token = line.split_whitespace().last().unwrap_or("");
            let nat = token
                .parse::<usize>()
                .map_err(|_| error(at, format!("invalid atom count '{token}'")))?;
            if nat == 0 || nat > self.limits.max_atoms {
                return Err(error(at, "atom count is zero or above the limit"));
            }
            header.nat = Some(nat);
        } else if line.contains("crystal axes:") {
            let mut axes = [[0.0; 3]; 3];
            for row in &mut axes {
                let text = self.next_line()?;
                *row = paren_triple(text, self.here())?;
            }
            self.header.as_mut().expect("header").axes = Some(axes);
        } else if line.contains("positions (alat units)") {
            self.header_positions()?;
        }
        Ok(())
    }

    fn header_positions(&mut self) -> Result<(), PwscfError> {
        let at = self.here();
        let header = self.header.take().expect("header");
        let (Some(alat), Some(nat), Some(axes)) = (header.alat_bohr, header.nat, header.axes)
        else {
            return Err(error(
                at,
                "positions before celldm(1), the atom count or the crystal axes",
            ));
        };
        let unit = alat * PWSCF_BOHR_ANGSTROM;
        let mut frame = self.new_frame(PwscfFrameSource::Header, at, scale(axes, unit))?;
        for _ in 0..nat {
            let text = self.next_line()?;
            let line = self.here();
            let label = text
                .split_whitespace()
                .nth(1)
                .ok_or_else(|| error(line, "expected 'n label tau(n) = ( x y z )'"))?;
            let p = paren_triple(text, line)?;
            push_atom(&mut frame, label, p.map(|v| v * unit), line)?;
        }
        self.nat = nat;
        self.runs.push(PwscfRun {
            version: header.version,
            alat_bohr: alat,
            frames: vec![frame],
            final_energy_ry: None,
            final_enthalpy_ry: None,
            job_done: false,
        });
        Ok(())
    }

    fn new_frame(
        &mut self,
        source: PwscfFrameSource,
        line: usize,
        cell: Mat3,
    ) -> Result<PwscfFrame, PwscfError> {
        self.frames += 1;
        if self.frames > self.limits.max_frames {
            return Err(error(line, "frame limit exceeded"));
        }
        Ok(PwscfFrame {
            source,
            line,
            labels: Vec::new(),
            elements: Vec::new(),
            positions: Vec::new(),
            cell,
            energy_ry: None,
            forces: None,
            stress: None,
        })
    }

    fn alat_angstrom(&self) -> f64 {
        self.runs.last().map_or(0.0, |r| r.alat_bohr) * PWSCF_BOHR_ANGSTROM
    }

    /// `CELL_PARAMETERS (alat= 12.0)`, `(bohr)`, `(angstrom)`.
    fn cell_card(&mut self, card: &str) -> Result<Mat3, PwscfError> {
        let at = self.here();
        let lower = card.to_ascii_lowercase();
        let unit = if let Some(rest) = lower.split("alat=").nth(1) {
            let token = rest.trim_end().trim_end_matches(')').trim();
            number(token, at)? * PWSCF_BOHR_ANGSTROM
        } else if lower.contains("bohr") {
            PWSCF_BOHR_ANGSTROM
        } else if lower.contains("angstrom") {
            1.0
        } else if lower.contains("alat") {
            self.alat_angstrom()
        } else {
            return Err(error(at, "CELL_PARAMETERS without units"));
        };
        let mut cell = [[0.0; 3]; 3];
        for row in &mut cell {
            let text = self.next_line()?;
            *row = triple(text.split_whitespace(), self.here())?;
        }
        Ok(scale(cell, unit))
    }

    fn positions_card(&mut self, card: &str) -> Result<(), PwscfError> {
        let at = self.here();
        let lower = card.to_ascii_lowercase();
        let previous = self.frame().map(|f| f.cell).expect("run has a frame");
        let cell = self.pending_cell.take().unwrap_or(previous);
        let unit = if lower.contains("crystal_sg") {
            return Err(error(at, "ATOMIC_POSITIONS (crystal_sg) is not supported"));
        } else if lower.contains("crystal") {
            None
        } else if lower.contains("bohr") {
            Some(PWSCF_BOHR_ANGSTROM)
        } else if lower.contains("angstrom") {
            Some(1.0)
        } else if lower.contains("alat") {
            Some(self.alat_angstrom())
        } else {
            return Err(error(at, "ATOMIC_POSITIONS without units"));
        };
        let source = if self.in_final {
            PwscfFrameSource::Final
        } else {
            PwscfFrameSource::Step
        };
        let mut frame = self.new_frame(source, at, cell)?;
        for _ in 0..self.nat {
            let text = self.next_line()?;
            let line = self.here();
            let mut tokens = text.split_whitespace();
            let label = tokens
                .next()
                .ok_or_else(|| error(line, "expected 'label x y z'"))?;
            let v = triple(tokens, line)?;
            let position = match unit {
                Some(u) => v.map(|x| x * u),
                None => {
                    [0, 1, 2].map(|k| v[0] * cell[0][k] + v[1] * cell[1][k] + v[2] * cell[2][k])
                }
            };
            push_atom(&mut frame, label, position, line)?;
        }
        self.runs.last_mut().expect("run").frames.push(frame);
        Ok(())
    }

    fn result_line(&mut self, line: &str, trimmed: &str) -> Result<(), PwscfError> {
        let at = self.here();
        if trimmed.starts_with('!') && trimmed.contains("total energy") {
            let energy = after_equals(trimmed, at)?;
            self.frame().expect("frame").energy_ry = Some(energy);
        } else if trimmed.starts_with("Forces acting on atoms") {
            let forces = self.forces()?;
            self.frame().expect("frame").forces = Some(forces);
        } else if trimmed.starts_with("total   stress") {
            let mut stress = [[0.0; 3]; 3];
            for row in &mut stress {
                let text = self.next_line()?;
                let tokens: Vec<&str> = text.split_whitespace().collect();
                if tokens.len() != 6 {
                    return Err(error(self.here(), "expected six stress numbers"));
                }
                *row = triple(tokens[..3].iter().copied(), self.here())?;
            }
            self.frame().expect("frame").stress = Some(stress);
        } else if trimmed.starts_with("Final energy") {
            self.runs.last_mut().expect("run").final_energy_ry = Some(after_equals(trimmed, at)?);
        } else if trimmed.starts_with("Final enthalpy") {
            self.runs.last_mut().expect("run").final_enthalpy_ry = Some(after_equals(trimmed, at)?);
        } else if line.contains("JOB DONE.") {
            self.runs.last_mut().expect("run").job_done = true;
        }
        Ok(())
    }

    /// `atom    1 type  2   force =  x y z`, one per atom, after blank lines.
    fn forces(&mut self) -> Result<Vec<[f64; 3]>, PwscfError> {
        let mut forces = Vec::with_capacity(self.nat);
        while forces.len() < self.nat {
            let text = self.next_line()?;
            let line = self.here();
            let trimmed = text.trim_start();
            if trimmed.is_empty() {
                continue;
            }
            if !trimmed.starts_with("atom") {
                return Err(error(line, "expected 'atom n type t force = x y z'"));
            }
            let rest = trimmed
                .split_once('=')
                .map(|(_, r)| r)
                .ok_or_else(|| error(line, "expected 'force ='"))?;
            forces.push(triple(rest.split_whitespace(), line)?);
        }
        Ok(forces)
    }
}

fn push_atom(
    frame: &mut PwscfFrame,
    label: &str,
    position: [f64; 3],
    line: usize,
) -> Result<(), PwscfError> {
    let element = pwscf_label_element(label)
        .ok_or_else(|| error(line, format!("no element for atom label '{label}'")))?;
    frame.labels.push(label.to_string());
    frame.elements.push(element);
    frame.positions.push(position);
    Ok(())
}
