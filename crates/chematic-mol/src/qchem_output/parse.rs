//! Q-Chem log reader.

use chematic_core::Element;

use super::{QCHEM_BOHR_ANGSTROM, QchemError, QchemFrame, QchemLimits, QchemOutput, error};

/// Read a Q-Chem log with default limits.
pub fn parse_qchem_output(input: &str) -> Result<QchemOutput, QchemError> {
    parse_qchem_output_with_limits(input, &QchemLimits::default())
}

fn number(token: &str, line: usize) -> Result<f64, QchemError> {
    match token.parse::<f64>() {
        Ok(v) if v.is_finite() => Ok(v),
        _ => Err(error(line, format!("invalid number '{token}'"))),
    }
}

fn symbol_element(token: &str) -> Option<Element> {
    let mut chars = token.chars();
    let first = chars.next()?.to_ascii_uppercase();
    let symbol: String = std::iter::once(first)
        .chain(chars.map(|c| c.to_ascii_lowercase()))
        .collect();
    Element::from_symbol(&symbol)
}

struct Reader<'a> {
    lines: Vec<&'a str>,
    index: usize,
    limits: QchemLimits,
    out: QchemOutput,
    molecule_seen: bool,
}

/// Read a Q-Chem log. It must contain a `Standard Nuclear Orientation`
/// block; malformed rows and energies are refused with their line number.
pub fn parse_qchem_output_with_limits(
    input: &str,
    limits: &QchemLimits,
) -> Result<QchemOutput, QchemError> {
    if input.len() > limits.max_input_bytes {
        return Err(error(0, "input byte limit exceeded"));
    }
    let mut reader = Reader {
        lines: input.lines().collect(),
        index: 0,
        limits: *limits,
        out: QchemOutput {
            version: None,
            charge: None,
            multiplicity: None,
            frames: Vec::new(),
            scf_energies: Vec::new(),
            final_energy: None,
            optimization_converged: false,
            finished: false,
        },
        molecule_seen: false,
    };
    while reader.index < reader.lines.len() {
        let line = reader.lines[reader.index];
        reader.index += 1;
        reader.line(line)?;
    }
    if reader.out.frames.is_empty() {
        return Err(error(0, "no 'Standard Nuclear Orientation' block found"));
    }
    Ok(reader.out)
}

impl<'a> Reader<'a> {
    fn here(&self) -> usize {
        self.index
    }

    fn next_line(&mut self) -> Result<&'a str, QchemError> {
        let line = *self
            .lines
            .get(self.index)
            .ok_or_else(|| error(self.index, "unexpected end of file"))?;
        self.index += 1;
        Ok(line)
    }

    fn line(&mut self, line: &'a str) -> Result<(), QchemError> {
        let trimmed = line.trim();
        if self.out.version.is_none()
            && let Some(rest) = trimmed.strip_prefix("Q-Chem ")
            && let Some((version, _)) = rest.split_once(", Q-Chem, Inc.")
        {
            self.out.version = Some(version.trim().to_string());
        } else if trimmed.eq_ignore_ascii_case("$molecule") && !self.molecule_seen {
            self.molecule_seen = true;
            self.molecule()?;
        } else if trimmed.starts_with("Standard Nuclear Orientation") {
            self.orientation(trimmed)?;
        } else if trimmed.starts_with("Total energy in the final basis set") {
            let token = trimmed.split_whitespace().last().unwrap_or("");
            let energy = number(token, self.here())?;
            self.out.scf_energies.push(energy);
            if let Some(frame) = self.out.frames.last_mut() {
                frame.energy = Some(energy);
            }
        } else if trimmed.starts_with("Final energy is") {
            let token = trimmed.split_whitespace().last().unwrap_or("");
            self.out.final_energy = Some(number(token, self.here())?);
        } else if trimmed.contains("OPTIMIZATION CONVERGED") {
            self.out.optimization_converged = true;
        } else if trimmed.contains("Thank you very much for using Q-Chem") {
            self.out.finished = true;
        }
        Ok(())
    }

    /// First line of the echoed `$molecule`: `charge multiplicity` or `read`.
    fn molecule(&mut self) -> Result<(), QchemError> {
        let text = self.next_line()?;
        let at = self.here();
        let tokens: Vec<&str> = text.split_whitespace().collect();
        if tokens
            .first()
            .is_some_and(|t| t.eq_ignore_ascii_case("read"))
        {
            return Ok(());
        }
        let [charge, mult] = tokens[..] else {
            return Err(error(at, "expected 'charge multiplicity' after $molecule"));
        };
        self.out.charge = Some(
            charge
                .parse()
                .map_err(|_| error(at, format!("invalid charge '{charge}'")))?,
        );
        self.out.multiplicity = Some(
            mult.parse()
                .map_err(|_| error(at, format!("invalid multiplicity '{mult}'")))?,
        );
        Ok(())
    }

    /// Header, column line, dashes, then `I Atom x y z` rows up to dashes.
    fn orientation(&mut self, header: &str) -> Result<(), QchemError> {
        let at = self.here();
        let unit = if header.contains("Angstroms") {
            1.0
        } else if header.contains("Bohr") {
            QCHEM_BOHR_ANGSTROM
        } else {
            return Err(error(at, "unknown units in orientation header"));
        };
        self.next_line()?;
        self.next_line()?;
        let mut frame = QchemFrame {
            line: at,
            elements: Vec::new(),
            positions: Vec::new(),
            energy: None,
        };
        loop {
            let text = self.next_line()?;
            let line = self.here();
            let trimmed = text.trim();
            if !trimmed.is_empty() && trimmed.bytes().all(|b| b == b'-') {
                break;
            }
            let tokens: Vec<&str> = trimmed.split_whitespace().collect();
            if tokens.len() != 5 {
                return Err(error(line, "expected 'index symbol x y z'"));
            }
            let element = symbol_element(tokens[1])
                .ok_or_else(|| error(line, format!("unknown element '{}'", tokens[1])))?;
            if frame.elements.len() >= self.limits.max_atoms {
                return Err(error(line, "atom limit exceeded"));
            }
            frame.elements.push(element);
            frame.positions.push([
                number(tokens[2], line)? * unit,
                number(tokens[3], line)? * unit,
                number(tokens[4], line)? * unit,
            ]);
        }
        if frame.elements.is_empty() {
            return Err(error(at, "empty orientation block"));
        }
        if self.out.frames.len() >= self.limits.max_frames {
            return Err(error(at, "frame limit exceeded"));
        }
        self.out.frames.push(frame);
        Ok(())
    }
}
