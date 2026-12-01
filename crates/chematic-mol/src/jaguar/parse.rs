//! Jaguar log reader.

use chematic_core::Element;

use super::{
    JaguarEnergy, JaguarError, JaguarFrame, JaguarFrameSource, JaguarLimits, JaguarOutput, error,
};

/// Read a Jaguar log with default limits.
pub fn parse_jaguar_output(input: &str) -> Result<JaguarOutput, JaguarError> {
    parse_jaguar_output_with_limits(input, &JaguarLimits::default())
}

fn number(token: &str, line: usize) -> Result<f64, JaguarError> {
    match token.parse::<f64>() {
        Ok(v) if v.is_finite() => Ok(v),
        _ => Err(error(line, format!("invalid number '{token}'"))),
    }
}

/// Element of a Jaguar atom label: its leading letters (`Cl12` → Cl).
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

fn frame_source(trimmed: &str) -> Option<JaguarFrameSource> {
    match trimmed {
        "Input geometry:" => Some(JaguarFrameSource::Input),
        "Symmetrized geometry:" => Some(JaguarFrameSource::Symmetrized),
        "new geometry:" => Some(JaguarFrameSource::New),
        "final geometry:" => Some(JaguarFrameSource::Final),
        _ => None,
    }
}

struct Reader<'a> {
    lines: Vec<&'a str>,
    index: usize,
    limits: JaguarLimits,
    out: JaguarOutput,
    atoms: usize,
}

/// Read a Jaguar log. It must contain at least one geometry table;
/// malformed coordinate rows and energies are refused with their line
/// number.
pub fn parse_jaguar_output_with_limits(
    input: &str,
    limits: &JaguarLimits,
) -> Result<JaguarOutput, JaguarError> {
    if input.len() > limits.max_input_bytes {
        return Err(error(0, "input byte limit exceeded"));
    }
    let mut reader = Reader {
        lines: input.lines().collect(),
        index: 0,
        limits: *limits,
        out: JaguarOutput {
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
        return Err(error(0, "no geometry table found"));
    }
    Ok(reader.out)
}

impl<'a> Reader<'a> {
    fn here(&self) -> usize {
        self.index
    }

    fn next_line(&mut self) -> Result<&'a str, JaguarError> {
        let line = *self
            .lines
            .get(self.index)
            .ok_or_else(|| error(self.index, "unexpected end of file"))?;
        self.index += 1;
        Ok(line)
    }

    fn line(&mut self, line: &'a str) -> Result<(), JaguarError> {
        let trimmed = line.trim();
        if let Some(source) = frame_source(trimmed) {
            self.geometry(source)?;
        } else if let Some(rest) = trimmed.strip_prefix("SCFE: SCF energy:") {
            self.scf_energy(rest)?;
        } else if let Some(rest) = trimmed.strip_prefix("Total LMP2 Energy") {
            let token = rest.trim_start_matches('.').trim();
            let hartree = number(token, self.here())?;
            self.push_energy("LMP2", hartree);
        } else if let Some(rest) = trimmed.strip_prefix("net molecular charge:") {
            let v = rest.trim();
            let charge = v
                .parse::<i32>()
                .map_err(|_| error(self.here(), format!("invalid charge '{v}'")))?;
            self.out.charge.get_or_insert(charge);
        } else if let Some(rest) = trimmed.strip_prefix("multiplicity:") {
            let v = rest.trim();
            let mult = v
                .parse::<u32>()
                .map_err(|_| error(self.here(), format!("invalid multiplicity '{v}'")))?;
            self.out.multiplicity.get_or_insert(mult);
        } else if self.out.version.is_none() && trimmed.contains("Jaguar version") {
            let text = trimmed.split("Jaguar version").nth(1).unwrap_or("");
            let text = text.trim().trim_end_matches('|').trim();
            let text = text.split_whitespace().collect::<Vec<_>>().join(" ");
            self.out.version = (!text.is_empty()).then_some(text);
        } else if trimmed.contains("Geometry optimization complete") {
            self.out.optimization_complete = true;
        } else if trimmed.starts_with("Total elapsed time:") {
            self.out.finished = true;
        }
        Ok(())
    }

    fn push_energy(&mut self, method: &str, hartree: f64) {
        self.out.energies.push(JaguarEnergy {
            method: method.to_string(),
            hartree,
            line: self.here(),
        });
    }

    /// `DFT(b3lyp)      -382.29428818504 hartrees   iterations:   7`.
    fn scf_energy(&mut self, rest: &str) -> Result<(), JaguarError> {
        let tokens: Vec<&str> = rest.split_whitespace().collect();
        let at = tokens.iter().position(|t| *t == "hartrees");
        let (method, value) = match at {
            Some(k) if k >= 2 => (tokens[..k - 1].join(" "), tokens[k - 1]),
            _ => return Err(error(self.here(), "expected 'method value hartrees'")),
        };
        let hartree = number(value, self.here())?;
        if let Some(frame) = self.out.frames.last_mut()
            && frame.energy.is_none()
        {
            frame.energy = Some(hartree);
        }
        self.push_energy(&method, hartree);
        Ok(())
    }

    /// `angstroms`, a column header, then `label x y z` rows to a blank line.
    fn geometry(&mut self, source: JaguarFrameSource) -> Result<(), JaguarError> {
        let at = self.here();
        if self.next_line()?.trim() != "angstroms" {
            return Err(error(self.here(), "expected 'angstroms'"));
        }
        self.next_line()?;
        let mut frame = JaguarFrame {
            source,
            line: at,
            labels: Vec::new(),
            elements: Vec::new(),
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
            if tokens.len() != 4 {
                return Err(error(line, "expected 'label x y z'"));
            }
            let element = label_element(tokens[0])
                .ok_or_else(|| error(line, format!("unknown atom label '{}'", tokens[0])))?;
            self.atoms += 1;
            if self.atoms > self.limits.max_atoms {
                return Err(error(line, "atom limit exceeded"));
            }
            frame.labels.push(tokens[0].to_string());
            frame.elements.push(element);
            frame.positions.push([
                number(tokens[1], line)?,
                number(tokens[2], line)?,
                number(tokens[3], line)?,
            ]);
        }
        if frame.positions.is_empty() {
            return Err(error(at, "empty geometry table"));
        }
        if self.out.frames.len() >= self.limits.max_frames {
            return Err(error(at, "frame limit exceeded"));
        }
        self.out.frames.push(frame);
        Ok(())
    }
}
