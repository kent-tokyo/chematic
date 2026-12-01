//! ADF output reader.

use chematic_core::Element;

use super::{AdfError, AdfFrame, AdfFrameSource, AdfLimits, AdfOutput, error};

/// Read an ADF output with default limits.
pub fn parse_adf_output(input: &str) -> Result<AdfOutput, AdfError> {
    parse_adf_output_with_limits(input, &AdfLimits::default())
}

fn number(token: &str, line: usize) -> Result<f64, AdfError> {
    match token.parse::<f64>() {
        Ok(v) if v.is_finite() => Ok(v),
        _ => Err(error(line, format!("invalid number '{token}'"))),
    }
}

/// Element of an ADF label: the part before `.`, any case (`C.dz`, `MO`).
fn label_element(label: &str) -> Option<Element> {
    let name = label.split('.').next().unwrap_or("");
    let mut chars = name.chars();
    let first = chars.next()?.to_ascii_uppercase();
    let symbol: String = std::iter::once(first)
        .chain(chars.map(|c| c.to_ascii_lowercase()))
        .collect();
    Element::from_symbol(&symbol)
}

struct Reader<'a> {
    lines: Vec<&'a str>,
    index: usize,
    limits: AdfLimits,
    out: AdfOutput,
    final_next: bool,
    atoms: usize,
}

/// Read an ADF output. It must contain the `ATOMS` table; malformed
/// coordinate rows and energies are refused with their line number.
pub fn parse_adf_output_with_limits(
    input: &str,
    limits: &AdfLimits,
) -> Result<AdfOutput, AdfError> {
    if input.len() > limits.max_input_bytes {
        return Err(error(0, "input byte limit exceeded"));
    }
    let mut reader = Reader {
        lines: input.lines().collect(),
        index: 0,
        limits: *limits,
        out: AdfOutput {
            version: None,
            labels: Vec::new(),
            elements: Vec::new(),
            nuclear_charges: Vec::new(),
            charge: None,
            multiplicity: None,
            frames: Vec::new(),
            bonding_energies: Vec::new(),
            step_energies: Vec::new(),
            geometry_converged: false,
            finished: false,
        },
        final_next: false,
        atoms: 0,
    };
    while reader.index < reader.lines.len() {
        let line = reader.lines[reader.index];
        reader.index += 1;
        reader.line(line)?;
    }
    if reader.out.frames.is_empty() {
        return Err(error(0, "no 'ATOMS' table found"));
    }
    Ok(reader.out)
}

impl<'a> Reader<'a> {
    fn here(&self) -> usize {
        self.index
    }

    fn next_line(&mut self) -> Result<&'a str, AdfError> {
        let line = *self
            .lines
            .get(self.index)
            .ok_or_else(|| error(self.index, "unexpected end of file"))?;
        self.index += 1;
        Ok(line)
    }

    fn line(&mut self, line: &'a str) -> Result<(), AdfError> {
        let trimmed = line.trim();
        if line == " ATOMS" && self.out.frames.is_empty() {
            self.atoms_table()?;
        } else if trimmed == "Coordinates (Cartesian)" && !self.out.frames.is_empty() {
            self.cartesian()?;
        } else if let Some(rest) = line.strip_prefix("Total Bonding Energy:") {
            let token = rest.split_whitespace().next().unwrap_or("");
            let hartree = number(token, self.here())?;
            self.out.bonding_energies.push((self.here(), hartree));
        } else if let Some(rest) = trimmed.strip_prefix("current energy") {
            self.step_energy(rest.trim().trim_end_matches("Hartree"))?;
        } else if trimmed.starts_with("Energy  old :") {
            let next = self.next_line()?.trim();
            let value = next.strip_prefix("new :").unwrap_or("x");
            self.step_energy(value)?;
        } else if let Some(rest) = line.strip_prefix(" Net Charge:") {
            self.charge(rest)?;
        } else if self.out.version.is_none() && trimmed.contains("Amsterdam Density Functional") {
            let rest = trimmed.split("(ADF)").nth(1).unwrap_or("");
            self.out.version = rest.split_whitespace().next().map(str::to_string);
        } else if trimmed == "*  Final Geometry  *" {
            self.final_next = true;
        } else if trimmed == "Geometry CONVERGED"
            || (trimmed.starts_with("Geometry Convergence after Step")
                && trimmed.ends_with("** CONVERGED **"))
        {
            self.out.geometry_converged = true;
        } else if trimmed.ends_with("NORMAL TERMINATION") && !self.out.frames.is_empty() {
            self.out.finished = true;
        }
        Ok(())
    }

    fn step_energy(&mut self, value: &str) -> Result<(), AdfError> {
        let hartree = number(value.trim(), self.here())?;
        self.out.step_energies.push((self.here(), hartree));
        Ok(())
    }

    /// `Net Charge: 0 (Nuclei minus Electrons)`, then `Spin polar: n (…)`
    /// or a blank line.
    fn charge(&mut self, rest: &str) -> Result<(), AdfError> {
        let token = rest.split_whitespace().next().unwrap_or("");
        let charge = token
            .parse::<i32>()
            .map_err(|_| error(self.here(), format!("invalid charge '{token}'")))?;
        let next = self.lines.get(self.index).map_or("", |l| l.trim());
        let mut multiplicity = 1;
        if let Some(rest) = next.strip_prefix("Spin polar:") {
            self.index += 1;
            let token = rest.split_whitespace().next().unwrap_or("");
            let polar = token
                .parse::<i32>()
                .map_err(|_| error(self.here(), format!("invalid spin polarization '{token}'")))?;
            multiplicity = polar.unsigned_abs() + 1;
        }
        self.out.charge = Some(charge);
        self.out.multiplicity = Some(multiplicity);
        Ok(())
    }

    fn push_frame(&mut self, frame: AdfFrame) -> Result<(), AdfError> {
        if frame.positions.is_empty() {
            return Err(error(frame.line, "empty coordinate table"));
        }
        if self.out.frames.len() >= self.limits.max_frames {
            return Err(error(frame.line, "frame limit exceeded"));
        }
        self.out.frames.push(frame);
        Ok(())
    }

    fn count_atom(&mut self, line: usize) -> Result<(), AdfError> {
        self.atoms += 1;
        if self.atoms > self.limits.max_atoms {
            return Err(error(line, "atom limit exceeded"));
        }
        Ok(())
    }

    /// Three header lines, then `n label x y z nucl core mass` rows (Å) up
    /// to a blank line.
    fn atoms_table(&mut self) -> Result<(), AdfError> {
        let at = self.here();
        for _ in 0..3 {
            self.next_line()?;
        }
        let mut positions = Vec::new();
        loop {
            let text = self.next_line()?;
            let line = self.here();
            let tokens: Vec<&str> = text.split_whitespace().collect();
            if tokens.is_empty() {
                break;
            }
            if tokens.len() != 8 || tokens[0].parse::<usize>().is_err() {
                return Err(error(line, "expected 'n label x y z nucl core mass'"));
            }
            let element = label_element(tokens[1])
                .ok_or_else(|| error(line, format!("unknown atom label '{}'", tokens[1])))?;
            self.count_atom(line)?;
            self.out.labels.push(tokens[1].to_string());
            self.out.elements.push(element);
            self.out.nuclear_charges.push(number(tokens[5], line)?);
            positions.push([
                number(tokens[2], line)?,
                number(tokens[3], line)?,
                number(tokens[4], line)?,
            ]);
        }
        self.push_frame(AdfFrame {
            source: AdfFrameSource::Atoms,
            line: at,
            positions,
        })
    }

    /// Five header lines, then one `n label bx by bz ax ay az …` row per
    /// `ATOMS` atom, with the Å columns read.
    fn cartesian(&mut self) -> Result<(), AdfError> {
        let at = self.here();
        for _ in 0..5 {
            self.next_line()?;
        }
        let mut positions = Vec::with_capacity(self.out.elements.len());
        for k in 0..self.out.elements.len() {
            let text = self.next_line()?;
            let line = self.here();
            let tokens: Vec<&str> = text.split_whitespace().collect();
            if tokens.len() < 8 || tokens[0].parse::<usize>().is_err() {
                return Err(error(line, "expected 'n label bohr×3 angstrom×3'"));
            }
            if label_element(tokens[1]) != Some(self.out.elements[k]) {
                return Err(error(line, "atom differs from the ATOMS table"));
            }
            self.count_atom(line)?;
            positions.push([
                number(tokens[5], line)?,
                number(tokens[6], line)?,
                number(tokens[7], line)?,
            ]);
        }
        let source = if std::mem::take(&mut self.final_next) {
            AdfFrameSource::Final
        } else {
            AdfFrameSource::Step
        };
        self.push_frame(AdfFrame {
            source,
            line: at,
            positions,
        })
    }
}
