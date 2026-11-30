//! `.castep` output reader.

use chematic_core::Element;

use super::{CastepError, CastepForces, CastepFrame, CastepLimits, CastepOutput, CastepRun, error};

type Mat3 = [[f64; 3]; 3];

/// Lines that start a new ionic step (ASE's markers; `LBFGS:` matches too).
const STEP_MARKERS: &[&str] = &[
    "BFGS: starting iteration",
    "BFGS: improving iteration",
    "Starting MD iteration",
];

/// Energy lines kept per frame (label before `=`).
const ENERGY_PREFIXES: &[&str] = &[
    "Final energy",
    "Final free energy",
    "NB est. 0K energy",
    "Total energy corrected for finite basis set",
    "Dispersion corrected final energy",
    "Dispersion corrected final free energy",
    "NB dispersion corrected est. 0K energy",
];

/// Read a `.castep` output with default limits.
pub fn parse_castep_output(input: &str) -> Result<CastepOutput, CastepError> {
    parse_castep_output_with_limits(input, &CastepLimits::default())
}

fn number(token: &str, line: usize) -> Result<f64, CastepError> {
    match token.parse::<f64>() {
        Ok(v) if v.is_finite() => Ok(v),
        _ => Err(error(line, format!("invalid number '{token}'"))),
    }
}

fn triple(tokens: &[&str], line: usize) -> Result<[f64; 3], CastepError> {
    if tokens.len() < 3 {
        return Err(error(line, "expected three numbers"));
    }
    Ok([
        number(tokens[0], line)?,
        number(tokens[1], line)?,
        number(tokens[2], line)?,
    ])
}

/// Element of a CASTEP species label (`Si`, `Si:1`, `H:D`).
fn label_element(label: &str) -> Option<Element> {
    let symbol = label.split(':').next().unwrap_or("");
    let mut chars = symbol.chars();
    let first = chars.next()?.to_ascii_uppercase();
    let symbol: String = std::iter::once(first)
        .chain(chars.map(|c| c.to_ascii_lowercase()))
        .collect();
    Element::from_symbol(&symbol)
}

/// Title of a `**** Title ****` banner line, if it is one.
fn banner_title(trimmed: &str) -> Option<&str> {
    let inner = trimmed.strip_prefix('*')?.trim_start_matches('*');
    let inner = inner.trim_end().strip_suffix('*')?.trim_end_matches('*');
    let title = inner.trim();
    (!title.is_empty() && inner.starts_with(' ')).then_some(title)
}

/// Accumulated state of the frame being read.
#[derive(Default)]
struct Pending {
    line: usize,
    energies: Vec<(String, f64)>,
    forces: Vec<CastepForces>,
    stress: Option<Mat3>,
    pressure: Option<f64>,
}

struct RunState {
    run: CastepRun,
    atoms: Option<usize>,
    cell: Option<Mat3>,
    labels: Vec<String>,
    elements: Vec<Element>,
    fractional: Vec<[f64; 3]>,
    pending: Pending,
}

struct Reader<'a> {
    lines: Vec<&'a str>,
    index: usize,
    limits: CastepLimits,
    runs: Vec<CastepRun>,
    state: Option<RunState>,
    frames: usize,
}

/// Read a `.castep` output: every run and every ionic step. A file must
/// contain a CASTEP banner and a structure; malformed tables are refused
/// with their line number.
pub fn parse_castep_output_with_limits(
    input: &str,
    limits: &CastepLimits,
) -> Result<CastepOutput, CastepError> {
    if input.len() > limits.max_input_bytes {
        return Err(error(0, "input byte limit exceeded"));
    }
    let mut reader = Reader {
        lines: input.lines().collect(),
        index: 0,
        limits: *limits,
        runs: Vec::new(),
        state: None,
        frames: 0,
    };
    while reader.index < reader.lines.len() {
        let line = reader.lines[reader.index];
        reader.index += 1;
        reader.line(line)?;
    }
    reader.finish_run()?;
    if reader.runs.is_empty() {
        return Err(error(0, "no CASTEP run found"));
    }
    Ok(CastepOutput { runs: reader.runs })
}

impl<'a> Reader<'a> {
    fn here(&self) -> usize {
        self.index
    }

    fn next_line(&mut self) -> Result<&'a str, CastepError> {
        let line = *self
            .lines
            .get(self.index)
            .ok_or_else(|| error(self.index, "unexpected end of file"))?;
        self.index += 1;
        Ok(line)
    }

    fn line(&mut self, line: &'a str) -> Result<(), CastepError> {
        if line.contains("CASTEP")
            && (line.contains("Welcome") || line.contains("Materials Studio"))
        {
            return self.banner(line);
        }
        if self.state.is_none() {
            return Ok(());
        }
        let trimmed = line.trim();
        if STEP_MARKERS.iter().any(|m| trimmed.contains(m)) {
            self.push_frame()?;
            self.state_mut().pending.line = self.here();
        } else if trimmed.contains("Total number of ions in cell") {
            self.ion_count(trimmed)?;
        } else if trimmed.starts_with("Real Lattice(A)") {
            self.unit_cell()?;
        } else if trimmed.contains("Fractional coordinates of atoms") {
            self.fractional()?;
        } else if trimmed.contains("Finalisation time") {
            self.state_mut().run.finished = true;
        } else if let Some(title) = banner_title(trimmed) {
            if title.ends_with("Forces") {
                let forces = self.forces(title)?;
                self.state_mut().pending.forces.push(forces);
            } else if title.ends_with("Stress Tensor") {
                self.stress()?;
            }
        } else if ENERGY_PREFIXES.iter().any(|p| trimmed.starts_with(p)) {
            self.energy(trimmed)?;
        }
        Ok(())
    }

    fn state_mut(&mut self) -> &mut RunState {
        self.state.as_mut().expect("run state")
    }

    fn banner(&mut self, line: &str) -> Result<(), CastepError> {
        let at = self.here();
        let version = line
            .split_whitespace()
            .skip_while(|t| !t.to_ascii_lowercase().starts_with("version"))
            .nth(1)
            .map(|t| t.trim_end_matches(['|', ':']).to_string())
            .filter(|t| !t.is_empty());
        if let Some(state) = &mut self.state
            && state.atoms.is_none()
        {
            // A second banner line before any structure belongs to the same run.
            state.run.version = state.run.version.take().or(version);
            return Ok(());
        }
        self.finish_run()?;
        self.state = Some(RunState {
            run: CastepRun {
                line: at,
                version,
                frames: Vec::new(),
                finished: false,
            },
            atoms: None,
            cell: None,
            labels: Vec::new(),
            elements: Vec::new(),
            fractional: Vec::new(),
            pending: Pending {
                line: at,
                ..Pending::default()
            },
        });
        Ok(())
    }

    fn ion_count(&mut self, trimmed: &str) -> Result<(), CastepError> {
        let at = self.here();
        let token = trimmed.split('=').nth(1).map(str::trim).unwrap_or("");
        let n = token
            .parse::<usize>()
            .map_err(|_| error(at, format!("invalid ion count '{token}'")))?;
        if n == 0 || n > self.limits.max_atoms {
            return Err(error(at, "ion count is zero or above the limit"));
        }
        let state = self.state_mut();
        if state.atoms.is_some_and(|m| m != n) {
            return Err(error(at, "ion count changed within a run"));
        }
        state.atoms = Some(n);
        Ok(())
    }

    /// Three rows after `Real Lattice(A)`; the first three numbers of each.
    fn unit_cell(&mut self) -> Result<(), CastepError> {
        let mut cell = [[0.0; 3]; 3];
        for row in &mut cell {
            let text = self.next_line()?;
            let tokens: Vec<&str> = text.split_whitespace().collect();
            *row = triple(&tokens, self.here())?;
        }
        self.state_mut().cell = Some(cell);
        Ok(())
    }

    fn atom_count(&self) -> Result<usize, CastepError> {
        self.state
            .as_ref()
            .and_then(|s| s.atoms)
            .ok_or_else(|| error(self.here(), "table before 'Total number of ions in cell'"))
    }

    /// Skip to the first table row (`x Si 1 u v w x` or `* Si 1 fx fy fz *`).
    fn first_row(&mut self, edge: &str) -> Result<&'a str, CastepError> {
        loop {
            let text = self.next_line()?;
            let tokens: Vec<&str> = text.split_whitespace().collect();
            if tokens.len() >= 7 && tokens[0] == edge && tokens[2].parse::<usize>().is_ok() {
                return Ok(text);
            }
        }
    }

    fn fractional(&mut self) -> Result<(), CastepError> {
        let n = self.atom_count()?;
        let (mut labels, mut elements, mut fractional) = (Vec::new(), Vec::new(), Vec::new());
        let mut text = self.first_row("x")?;
        for k in 0..n {
            if k > 0 {
                text = self.next_line()?;
            }
            let at = self.here();
            let tokens: Vec<&str> = text.split_whitespace().collect();
            if tokens.len() < 7 || tokens[0] != "x" {
                return Err(error(at, "expected 'x label n u v w x'"));
            }
            let element = label_element(tokens[1])
                .ok_or_else(|| error(at, format!("no element for species '{}'", tokens[1])))?;
            labels.push(tokens[1].to_string());
            elements.push(element);
            fractional.push(triple(&tokens[3..6], at)?);
        }
        let state = self.state_mut();
        state.labels = labels;
        state.elements = elements;
        state.fractional = fractional;
        Ok(())
    }

    fn forces(&mut self, title: &str) -> Result<CastepForces, CastepError> {
        let n = self.atom_count()?;
        let mut forces = CastepForces {
            title: title.to_string(),
            values: Vec::with_capacity(n),
            constrained: Vec::with_capacity(n),
        };
        let mut text = self.first_row("*")?;
        for k in 0..n {
            if k > 0 {
                text = self.next_line()?;
            }
            let at = self.here();
            let tokens: Vec<&str> = text.split_whitespace().collect();
            if tokens.len() != 7 || tokens[0] != "*" || tokens[6] != "*" {
                return Err(error(at, "expected '* label n fx fy fz *'"));
            }
            let mut value = [0.0; 3];
            let mut fixed = [false; 3];
            for c in 0..3 {
                let token = tokens[3 + c];
                let bare = token.strip_suffix("(cons'd)");
                fixed[c] = bare.is_some();
                value[c] = number(bare.unwrap_or(token), at)?;
            }
            forces.values.push(value);
            forces.constrained.push(fixed);
        }
        Ok(forces)
    }

    /// Rows `* x sxx sxy sxz *`, then an optional `* Pressure: p *`.
    fn stress(&mut self) -> Result<(), CastepError> {
        let mut stress = [[0.0; 3]; 3];
        let mut row = 0;
        while row < 3 {
            let text = self.next_line()?;
            let tokens: Vec<&str> = text.split_whitespace().collect();
            if tokens.len() == 6 && tokens[1] == ["x", "y", "z"][row] {
                stress[row] = triple(&tokens[2..5], self.here())?;
                row += 1;
            } else if row > 0 || tokens.first() != Some(&"*") {
                return Err(error(self.here(), "expected '* x sxx sxy sxz *'"));
            }
        }
        let mut pressure = None;
        // `*  Pressure:  p  *`, usually after one empty `*   *` line.
        let blank = |t: &&str| t.split_whitespace().eq(["*", "*"]);
        let skip = usize::from(self.lines.get(self.index).is_some_and(blank));
        if let Some(text) = self.lines.get(self.index + skip)
            && text.contains("Pressure:")
        {
            self.index += skip + 1;
            let tokens: Vec<&str> = text.split_whitespace().collect();
            let token = tokens.iter().skip_while(|t| **t != "Pressure:").nth(1);
            pressure = Some(number(token.copied().unwrap_or(""), self.here())?);
        }
        let pending = &mut self.state_mut().pending;
        pending.stress = Some(stress);
        pending.pressure = pressure;
        Ok(())
    }

    fn energy(&mut self, trimmed: &str) -> Result<(), CastepError> {
        let at = self.here();
        let Some((label, rest)) = trimmed.split_once('=') else {
            return Ok(());
        };
        let token = rest.split_whitespace().next().unwrap_or("");
        let value = number(token, at)?;
        let label = label.trim().to_string();
        let energies = &mut self.state_mut().pending.energies;
        match energies.iter_mut().find(|(name, _)| *name == label) {
            Some(entry) => entry.1 = value,
            None => energies.push((label, value)),
        }
        Ok(())
    }

    /// Close the frame being read (at a step marker or the end of a run).
    fn push_frame(&mut self) -> Result<(), CastepError> {
        self.frames += 1;
        if self.frames > self.limits.max_frames {
            return Err(error(self.here(), "frame limit exceeded"));
        }
        let state = self.state.as_mut().expect("run state");
        let pending = std::mem::take(&mut state.pending);
        let (Some(cell), false) = (state.cell, state.fractional.is_empty()) else {
            return Err(error(
                pending.line,
                "step before the cell and atoms were printed",
            ));
        };
        let positions = state
            .fractional
            .iter()
            .map(|f| [0, 1, 2].map(|k| f[0] * cell[0][k] + f[1] * cell[1][k] + f[2] * cell[2][k]))
            .collect();
        state.run.frames.push(CastepFrame {
            line: pending.line,
            labels: state.labels.clone(),
            elements: state.elements.clone(),
            fractional: state.fractional.clone(),
            positions,
            cell,
            energies: pending.energies,
            forces: pending.forces,
            stress: pending.stress,
            pressure: pending.pressure,
        });
        Ok(())
    }

    fn finish_run(&mut self) -> Result<(), CastepError> {
        if self.state.is_none() {
            return Ok(());
        }
        self.push_frame()?;
        let state = self.state.take().expect("run state");
        self.runs.push(state.run);
        Ok(())
    }
}
