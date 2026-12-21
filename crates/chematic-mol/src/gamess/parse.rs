//! GAMESS / Firefly log reader.

use chematic_core::Element;

use super::{
    GAMESS_BOHR_ANGSTROM, GamessEnergy, GamessError, GamessFrame, GamessFrameSource, GamessLimits,
    GamessOutput, error,
};
use crate::line_cursor::LineCursor;

/// Read a GAMESS or Firefly log with default limits.
pub fn parse_gamess_output(input: &str) -> Result<GamessOutput, GamessError> {
    parse_gamess_output_with_limits(input, &GamessLimits::default())
}

fn number(token: &str, line: usize) -> Result<f64, GamessError> {
    crate::finite_number::parse(token, line, error)
}

struct Reader<'a> {
    cursor: LineCursor<'a>,
    limits: GamessLimits,
    out: GamessOutput,
    equilibrium: bool,
}

/// Read a GAMESS (US) or Firefly log. It must contain the input coordinate
/// table; malformed coordinate rows and energies are refused with their
/// line number.
pub fn parse_gamess_output_with_limits(
    input: &str,
    limits: &GamessLimits,
) -> Result<GamessOutput, GamessError> {
    if input.len() > limits.max_input_bytes {
        return Err(error(0, "input byte limit exceeded"));
    }
    let mut reader = Reader {
        cursor: LineCursor::new(input),
        limits: *limits,
        out: GamessOutput {
            program: String::new(),
            version: None,
            labels: Vec::new(),
            elements: Vec::new(),
            charge: None,
            multiplicity: None,
            frames: Vec::new(),
            energies: Vec::new(),
            terminated_normally: false,
        },
        equilibrium: false,
    };
    while let Some(line) = reader.cursor.advance() {
        reader.line(line)?;
    }
    if reader.out.frames.is_empty() {
        return Err(error(0, "no 'ATOMIC COORDINATES (BOHR)' table found"));
    }
    if reader.out.program.is_empty() {
        reader.out.program = "GAMESS".to_string();
    }
    Ok(reader.out)
}

/// Text after `marker` up to the closing `*` of a banner line.
fn banner_text(line: &str, marker: &str) -> Option<String> {
    let rest = line.split(marker).nth(1)?;
    let text = rest.trim().trim_end_matches('*').trim();
    (!text.is_empty()).then(|| text.to_string())
}

impl<'a> Reader<'a> {
    fn line(&mut self, line: &'a str) -> Result<(), GamessError> {
        let trimmed = line.trim();
        if self.out.version.is_none() && trimmed.contains("GAMESS VERSION =") {
            self.out.program = "GAMESS".to_string();
            self.out.version = banner_text(line, "VERSION =");
        } else if self.out.version.is_none() && trimmed.contains("Firefly version") {
            self.out.program = "Firefly".to_string();
            self.out.version = banner_text(line, "Firefly version");
        } else if trimmed.starts_with("ATOM      ATOMIC") && trimmed.contains("COORDINATES (BOHR)")
        {
            if self.out.frames.is_empty() {
                self.input_table()?;
            }
        } else if trimmed.starts_with("COORDINATES OF ALL ATOMS ARE (ANGS)") {
            self.step_table()?;
        } else if trimmed.contains("EQUILIBRIUM GEOMETRY LOCATED") {
            self.equilibrium = true;
        } else if line.starts_with(" FINAL ") && trimmed.contains("ENERGY IS") {
            self.energy(trimmed)?;
        } else if trimmed.starts_with("CHARGE OF MOLECULE") && self.out.charge.is_none() {
            self.charge_and_multiplicity(trimmed)?;
        } else if trimmed.contains("TERMINATED NORMALLY") {
            self.out.terminated_normally = true;
        }
        Ok(())
    }

    /// `CHARGE OF MOLECULE = q` and, on the next line, `SPIN MULTIPLICITY`
    /// (Firefly: `STATE MULTIPLICITY`). Later `STATE MULTIPLICITY` lines of
    /// excited-state sections are not the molecule's.
    fn charge_and_multiplicity(&mut self, trimmed: &str) -> Result<(), GamessError> {
        let value = number(
            trimmed.split('=').nth(1).unwrap_or("").trim(),
            self.cursor.here(),
        )?;
        self.out.charge = Some(value.round() as i32);
        let next = self.cursor.next_line(error)?.trim();
        if next.starts_with("SPIN MULTIPLICITY") || next.starts_with("STATE MULTIPLICITY") {
            let token = next.split('=').nth(1).unwrap_or("").trim();
            let mult = token.parse::<u32>().map_err(|_| {
                error(
                    self.cursor.here(),
                    format!("invalid multiplicity '{token}'"),
                )
            })?;
            self.out.multiplicity = Some(mult);
        }
        Ok(())
    }

    fn push_frame(&mut self, frame: GamessFrame) -> Result<(), GamessError> {
        if self.out.frames.len() >= self.limits.max_frames {
            return Err(error(frame.line, "frame limit exceeded"));
        }
        self.out.frames.push(frame);
        Ok(())
    }

    /// `LABEL  Z  x y z` rows (bohr) after one header line, up to a blank line.
    fn input_table(&mut self) -> Result<(), GamessError> {
        let at = self.cursor.here();
        self.cursor.next_line(error)?;
        let mut positions = Vec::new();
        loop {
            let text = self.cursor.next_line(error)?;
            let tokens: Vec<&str> = text.split_whitespace().collect();
            if tokens.is_empty() {
                break;
            }
            let line = self.cursor.here();
            if tokens.len() != 5 {
                return Err(error(line, "expected 'label charge x y z'"));
            }
            let z = number(tokens[1], line)?;
            let element = (z >= 0.5 && z.fract() == 0.0)
                .then(|| Element::from_atomic_number(z as u8))
                .flatten()
                .ok_or_else(|| {
                    error(
                        line,
                        format!("nuclear charge {} is not an element", tokens[1]),
                    )
                })?;
            if positions.len() >= self.limits.max_atoms {
                return Err(error(line, "atom limit exceeded"));
            }
            let mut p = [0.0; 3];
            for (v, t) in p.iter_mut().zip(&tokens[2..]) {
                *v = number(t, line)? * GAMESS_BOHR_ANGSTROM;
            }
            self.out.labels.push(tokens[0].to_string());
            self.out.elements.push(element);
            positions.push(p);
        }
        if positions.is_empty() {
            return Err(error(at, "empty coordinate table"));
        }
        self.push_frame(GamessFrame {
            source: GamessFrameSource::Input,
            line: at,
            positions,
            energy: None,
        })
    }

    /// Two header lines, then one `LABEL Z x y z` row (Å) per input atom.
    fn step_table(&mut self) -> Result<(), GamessError> {
        let at = self.cursor.here();
        if self.out.elements.is_empty() {
            return Err(error(at, "coordinates before the input table"));
        }
        self.cursor.next_line(error)?;
        self.cursor.next_line(error)?;
        let mut positions = Vec::with_capacity(self.out.elements.len());
        for k in 0..self.out.elements.len() {
            let text = self.cursor.next_line(error)?;
            let line = self.cursor.here();
            let tokens: Vec<&str> = text.split_whitespace().collect();
            if tokens.len() != 5 {
                return Err(error(line, "expected 'label charge x y z'"));
            }
            let z = number(tokens[1], line)?;
            if z != f64::from(self.out.elements[k].atomic_number()) {
                return Err(error(line, "nuclear charge differs from the input table"));
            }
            positions.push([
                number(tokens[2], line)?,
                number(tokens[3], line)?,
                number(tokens[4], line)?,
            ]);
        }
        let source = if self.equilibrium {
            GamessFrameSource::Equilibrium
        } else {
            GamessFrameSource::Step
        };
        self.push_frame(GamessFrame {
            source,
            line: at,
            positions,
            energy: None,
        })
    }

    /// ` FINAL R-B3LYP ENERGY IS     -382.05 AFTER  10 ITERATIONS`.
    fn energy(&mut self, trimmed: &str) -> Result<(), GamessError> {
        let at = self.cursor.here();
        let (head, tail) = trimmed
            .split_once("ENERGY IS")
            .ok_or_else(|| error(at, "expected 'ENERGY IS'"))?;
        let method = head.trim_start_matches("FINAL").trim().to_string();
        let token = tail.split_whitespace().next().unwrap_or("");
        let hartree = number(token, at)?;
        if let Some(frame) = self.out.frames.last_mut() {
            frame.energy = Some(hartree);
        }
        self.out.energies.push(GamessEnergy {
            method,
            hartree,
            line: at,
        });
        Ok(())
    }
}
