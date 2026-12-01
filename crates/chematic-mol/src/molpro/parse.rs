//! Molpro output reader.

use chematic_core::Element;

use super::{
    MOLPRO_BOHR_ANGSTROM, MolproEnergy, MolproError, MolproFrame, MolproFrameSource, MolproLimits,
    MolproOutput, error,
};

/// Read a Molpro output with default limits.
pub fn parse_molpro_output(input: &str) -> Result<MolproOutput, MolproError> {
    parse_molpro_output_with_limits(input, &MolproLimits::default())
}

fn number(token: &str, line: usize) -> Result<f64, MolproError> {
    match token.parse::<f64>() {
        Ok(v) if v.is_finite() => Ok(v),
        _ => Err(error(line, format!("invalid number '{token}'"))),
    }
}

/// Element of a Molpro atom label: its leading letters, any case
/// (`C1`, `CL2`, `Mo`).
fn label_element(label: &str) -> Option<Element> {
    let letters: String = label
        .chars()
        .take_while(char::is_ascii_alphabetic)
        .collect();
    let mut chars = letters.chars();
    let first = chars.next()?.to_ascii_uppercase();
    let symbol: String = std::iter::once(first)
        .chain(chars.map(|c| c.to_ascii_lowercase()))
        .collect();
    Element::from_symbol(&symbol)
}

/// `(method, state, value)` of `!RHF STATE 1.1 Energy  -76.0` or
/// `!MP2 total energy  -76.2`.
fn energy_line(trimmed: &str) -> Option<(&str, Option<&str>, &str)> {
    let rest = trimmed.strip_prefix('!')?;
    let tokens: Vec<&str> = rest.split_whitespace().collect();
    match tokens.as_slice() {
        [method, "STATE", state, energy, value] if energy.eq_ignore_ascii_case("energy") => {
            Some((method, Some(state), value))
        }
        [method, "total", "energy", value] => Some((method, None, value)),
        _ => None,
    }
}

struct Reader<'a> {
    lines: Vec<&'a str>,
    index: usize,
    limits: MolproLimits,
    out: MolproOutput,
    atoms: usize,
}

/// Read a Molpro output. It must contain at least one geometry; malformed
/// coordinate rows and energies are refused with their line number.
pub fn parse_molpro_output_with_limits(
    input: &str,
    limits: &MolproLimits,
) -> Result<MolproOutput, MolproError> {
    if input.len() > limits.max_input_bytes {
        return Err(error(0, "input byte limit exceeded"));
    }
    let mut reader = Reader {
        lines: input.lines().collect(),
        index: 0,
        limits: *limits,
        out: MolproOutput {
            version: None,
            charge: None,
            multiplicity: None,
            frames: Vec::new(),
            energies: Vec::new(),
            optimization_complete: false,
            finished: false,
        },
        atoms: 0,
    };
    while reader.index < reader.lines.len() {
        let line = reader.lines[reader.index];
        reader.index += 1;
        reader.line(line)?;
    }
    if reader.out.frames.is_empty() {
        return Err(error(0, "no geometry found"));
    }
    Ok(reader.out)
}

impl<'a> Reader<'a> {
    fn here(&self) -> usize {
        self.index
    }

    fn next_line(&mut self) -> Result<&'a str, MolproError> {
        let line = *self
            .lines
            .get(self.index)
            .ok_or_else(|| error(self.index, "unexpected end of file"))?;
        self.index += 1;
        Ok(line)
    }

    fn line(&mut self, line: &'a str) -> Result<(), MolproError> {
        let trimmed = line.trim();
        if trimmed == "ATOMIC COORDINATES" {
            self.atomic_coordinates()?;
        } else if trimmed == "Current geometry (xyz format, in Angstrom)" {
            self.current_geometry()?;
        } else if let Some((method, state, value)) = energy_line(trimmed) {
            let hartree = number(value, self.here())?;
            self.out.energies.push(MolproEnergy {
                method: method.to_string(),
                state: state.map(str::to_string),
                hartree,
                line: self.here(),
            });
        } else if let Some(rest) = trimmed.strip_prefix("NUMBER OF ELECTRONS:") {
            if self.out.charge.is_none() {
                self.electrons(rest)?;
            }
        } else if self.out.version.is_none() && trimmed.starts_with("Version ") {
            self.out.version = trimmed.split_whitespace().nth(1).map(str::to_string);
        } else if trimmed.starts_with("END OF GEOMETRY OPTIMIZATION") {
            self.out.optimization_complete = true;
        } else if trimmed == "Variable memory released"
            || trimmed == "Molpro calculation terminated"
        {
            self.out.finished = true;
        }
        Ok(())
    }

    /// `35+   34-    SPACE SYMMETRY=1 …`, against the first frame's charges.
    fn electrons(&mut self, rest: &str) -> Result<(), MolproError> {
        let line = self.here();
        let mut tokens = rest.split_whitespace();
        let mut count = |suffix: char| -> Result<i64, MolproError> {
            let token = tokens.next().unwrap_or("");
            token
                .strip_suffix(suffix)
                .and_then(|v| v.parse::<i64>().ok())
                .ok_or_else(|| error(line, format!("invalid electron count '{token}'")))
        };
        let alpha = count('+')?;
        let beta = count('-')?;
        let Some(frame) = self
            .out
            .frames
            .iter()
            .find(|f| f.source == MolproFrameSource::AtomicCoordinates)
        else {
            return Ok(());
        };
        let nuclear: f64 = frame.nuclear_charges.iter().sum();
        self.out.charge = Some((nuclear.round() as i64 - alpha - beta) as i32);
        self.out.multiplicity = u32::try_from(alpha - beta + 1).ok();
        Ok(())
    }

    fn push_frame(&mut self, frame: MolproFrame) -> Result<(), MolproError> {
        if frame.positions.is_empty() {
            return Err(error(frame.line, "empty geometry"));
        }
        if self.out.frames.len() >= self.limits.max_frames {
            return Err(error(frame.line, "frame limit exceeded"));
        }
        self.out.frames.push(frame);
        Ok(())
    }

    fn count_atom(&mut self, line: usize) -> Result<(), MolproError> {
        self.atoms += 1;
        if self.atoms > self.limits.max_atoms {
            return Err(error(line, "atom limit exceeded"));
        }
        Ok(())
    }

    fn element(label: &str, line: usize) -> Result<Element, MolproError> {
        label_element(label).ok_or_else(|| error(line, format!("unknown atom label '{label}'")))
    }

    /// Blank, column header, blank, then `NR ATOM CHARGE X Y Z` rows (bohr)
    /// up to a blank line.
    fn atomic_coordinates(&mut self) -> Result<(), MolproError> {
        let at = self.here();
        for _ in 0..3 {
            self.next_line()?;
        }
        let mut frame = MolproFrame {
            source: MolproFrameSource::AtomicCoordinates,
            line: at,
            labels: Vec::new(),
            elements: Vec::new(),
            nuclear_charges: Vec::new(),
            positions: Vec::new(),
            energy: None,
        };
        loop {
            let text = self.next_line()?;
            let line = self.here();
            let tokens: Vec<&str> = text.split_whitespace().collect();
            if tokens.is_empty() {
                break;
            }
            if tokens.len() != 6 || tokens[0].parse::<usize>().is_err() {
                return Err(error(line, "expected 'NR ATOM CHARGE X Y Z'"));
            }
            let element = Self::element(tokens[1], line)?;
            self.count_atom(line)?;
            frame.labels.push(tokens[1].to_string());
            frame.elements.push(element);
            frame.nuclear_charges.push(number(tokens[2], line)?);
            let mut p = [0.0; 3];
            for (v, t) in p.iter_mut().zip(&tokens[3..]) {
                *v = number(t, line)? * MOLPRO_BOHR_ANGSTROM;
            }
            frame.positions.push(p);
        }
        self.push_frame(frame)
    }

    /// Blank, atom count, comment (`… ENERGY=-382.04`), then that many
    /// `Symbol x y z` rows (Å).
    fn current_geometry(&mut self) -> Result<(), MolproError> {
        let at = self.here();
        self.next_line()?;
        let count_text = self.next_line()?.trim();
        let count = count_text
            .parse::<usize>()
            .map_err(|_| error(self.here(), format!("invalid atom count '{count_text}'")))?;
        let comment = self.next_line()?;
        let energy = match comment.split_once("ENERGY=") {
            Some((_, value)) => {
                let token = value.split_whitespace().next().unwrap_or("");
                Some(number(token, self.here())?)
            }
            None => None,
        };
        let mut frame = MolproFrame {
            source: MolproFrameSource::CurrentGeometry,
            line: at,
            labels: Vec::new(),
            elements: Vec::new(),
            nuclear_charges: Vec::new(),
            positions: Vec::new(),
            energy,
        };
        for _ in 0..count {
            let text = self.next_line()?;
            let line = self.here();
            let tokens: Vec<&str> = text.split_whitespace().collect();
            if tokens.len() != 4 {
                return Err(error(line, "expected 'symbol x y z'"));
            }
            let element = Self::element(tokens[0], line)?;
            self.count_atom(line)?;
            frame.labels.push(tokens[0].to_string());
            frame.elements.push(element);
            frame.positions.push([
                number(tokens[1], line)?,
                number(tokens[2], line)?,
                number(tokens[3], line)?,
            ]);
        }
        self.push_frame(frame)
    }
}
