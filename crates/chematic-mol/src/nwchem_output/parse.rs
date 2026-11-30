//! NWChem log reader.

use chematic_core::Element;

use super::{
    NWCHEM_ANGSTROM_BOHR, NwchemGradient, NwchemOutput, NwchemOutputEnergy, NwchemOutputError,
    NwchemOutputFrame, NwchemOutputLimits, error,
};

/// Read an NWChem log with default limits.
pub fn parse_nwchem_output(input: &str) -> Result<NwchemOutput, NwchemOutputError> {
    parse_nwchem_output_with_limits(input, &NwchemOutputLimits::default())
}

fn number(token: &str, line: usize) -> Result<f64, NwchemOutputError> {
    match token.parse::<f64>() {
        Ok(v) if v.is_finite() => Ok(v),
        _ => Err(error(line, format!("invalid number '{token}'"))),
    }
}

/// Element of an NWChem tag, as NWChem reads tags: `Bq…` tags are ghosts;
/// otherwise the first two letters name the element if they form a symbol
/// (case-insensitive), then an `X…` tag is a dummy center, then the first
/// letter names it. `Some(None)` is a ghost or dummy, `None` an unknown tag.
pub fn nwchem_tag_element(tag: &str) -> Option<Option<Element>> {
    if tag.len() >= 2 && tag[..2].eq_ignore_ascii_case("bq") {
        return Some(None);
    }
    let letters: Vec<char> = tag.chars().take_while(char::is_ascii_alphabetic).collect();
    if let [first, second, ..] = letters[..] {
        let two: String = [first.to_ascii_uppercase(), second.to_ascii_lowercase()]
            .iter()
            .collect();
        if let Some(element) = Element::from_symbol(&two) {
            return Some(Some(element));
        }
    }
    let first = letters.first()?.to_ascii_uppercase();
    if first == 'X' {
        return Some(None);
    }
    Element::from_symbol(&first.to_string()).map(Some)
}

struct Reader<'a> {
    lines: Vec<&'a str>,
    index: usize,
    limits: NwchemOutputLimits,
    out: NwchemOutput,
    step: Option<usize>,
    atoms: usize,
}

/// Read an NWChem log. It must contain at least one geometry table;
/// malformed coordinate rows and energies are refused with their line
/// number.
pub fn parse_nwchem_output_with_limits(
    input: &str,
    limits: &NwchemOutputLimits,
) -> Result<NwchemOutput, NwchemOutputError> {
    if input.len() > limits.max_input_bytes {
        return Err(error(0, "input byte limit exceeded"));
    }
    let mut reader = Reader {
        lines: input.lines().collect(),
        index: 0,
        limits: *limits,
        out: NwchemOutput {
            version: None,
            charge: None,
            multiplicity: None,
            frames: Vec::new(),
            energies: Vec::new(),
            gradients: Vec::new(),
            optimization_converged: false,
            finished: false,
        },
        step: None,
        atoms: 0,
    };
    while reader.index < reader.lines.len() {
        let line = reader.lines[reader.index];
        reader.index += 1;
        reader.line(line)?;
    }
    if reader.out.frames.is_empty() {
        return Err(error(0, "no 'Geometry \"…\" -> \"…\"' table found"));
    }
    Ok(reader.out)
}

/// `Geometry "geometry" -> "geometry"` → `geometry`.
fn geometry_name(trimmed: &str) -> Option<&str> {
    let rest = trimmed.strip_prefix("Geometry \"")?;
    let (name, tail) = rest.split_once('"')?;
    tail.trim_start().starts_with("->").then_some(name)
}

fn multiplicity_word(word: &str) -> Option<u32> {
    const NAMES: [&str; 8] = [
        "singlet", "doublet", "triplet", "quartet", "quintet", "sextet", "septet", "octet",
    ];
    NAMES
        .iter()
        .position(|n| n.eq_ignore_ascii_case(word))
        .map(|i| i as u32 + 1)
}

/// `(method, value token)` of a total-energy line, if it is one.
fn energy_line(trimmed: &str) -> Option<(&str, &str)> {
    if let Some(rest) = trimmed.strip_prefix("Total ") {
        let (method, tail) = rest.split_once(" energy")?;
        let method = method.trim();
        if !matches!(method, "SCF" | "DFT" | "MP2" | "SCS-MP2") {
            return None;
        }
        let value = tail.trim_start().trim_start_matches('=').trim();
        return Some((method, value));
    }
    let (method, tail) = trimmed.split_once(" total energy / hartree")?;
    let value = tail.trim_start().strip_prefix('=')?.trim();
    Some((method.trim(), value))
}

impl<'a> Reader<'a> {
    fn here(&self) -> usize {
        self.index
    }

    fn next_line(&mut self) -> Result<&'a str, NwchemOutputError> {
        let line = *self
            .lines
            .get(self.index)
            .ok_or_else(|| error(self.index, "unexpected end of file"))?;
        self.index += 1;
        Ok(line)
    }

    fn line(&mut self, line: &'a str) -> Result<(), NwchemOutputError> {
        let trimmed = line.trim();
        if let Some(name) = geometry_name(trimmed) {
            self.geometry(name)?;
        } else if let Some((method, value)) = energy_line(trimmed) {
            self.energy(method, value)?;
        } else if let Some(method) = trimmed.strip_suffix(" ENERGY GRADIENTS") {
            self.gradient(method)?;
        } else if self.out.version.is_none()
            && trimmed.starts_with("Northwest Computational Chemistry Package (NWChem)")
        {
            let version = trimmed.rsplit(')').next().unwrap_or("").trim();
            self.out.version = (!version.is_empty()).then(|| version.to_string());
        } else if let Some(rest) = trimmed.strip_prefix("Step ") {
            if let Ok(step) = rest.trim().parse::<usize>() {
                self.step = Some(step);
            }
        } else if (trimmed.starts_with("Charge ") || trimmed.starts_with("charge "))
            && self.out.charge.is_none()
        {
            self.charge(trimmed)?;
        } else if trimmed.starts_with("open shells ") && self.out.multiplicity.is_none() {
            self.open_shells(trimmed)?;
        } else if trimmed.starts_with("Spin multiplicity") && self.out.multiplicity.is_none() {
            self.multiplicity(trimmed)?;
        } else if trimmed == "Optimization converged" {
            self.out.optimization_converged = true;
        } else if trimmed.starts_with("Total times") {
            self.out.finished = true;
        }
        Ok(())
    }

    /// `Charge           :     0` (DFT) or `charge          =   0.00` (SCF).
    fn charge(&mut self, trimmed: &str) -> Result<(), NwchemOutputError> {
        let Some((head, value)) = trimmed.split_once([':', '=']) else {
            return Ok(());
        };
        if !head.trim().eq_ignore_ascii_case("charge") {
            return Ok(());
        }
        let v = number(value.trim(), self.here())?;
        self.out.charge = Some(v.round() as i32);
        Ok(())
    }

    /// SCF `open shells     =     1`: multiplicity 2·n + 1 (high spin).
    fn open_shells(&mut self, trimmed: &str) -> Result<(), NwchemOutputError> {
        let token = trimmed.split('=').nth(1).unwrap_or("").trim();
        let n = token
            .parse::<u32>()
            .map_err(|_| error(self.here(), format!("invalid open-shell count '{token}'")))?;
        self.out.multiplicity = Some(2 * n + 1);
        Ok(())
    }

    /// `Spin multiplicity:     1` or `Spin multiplicity : singlet`.
    fn multiplicity(&mut self, trimmed: &str) -> Result<(), NwchemOutputError> {
        let token = trimmed.split(':').nth(1).unwrap_or("").trim();
        let mult = token
            .parse::<u32>()
            .ok()
            .or_else(|| multiplicity_word(token))
            .ok_or_else(|| error(self.here(), format!("invalid multiplicity '{token}'")))?;
        self.out.multiplicity = Some(mult);
        Ok(())
    }

    fn energy(&mut self, method: &str, value: &str) -> Result<(), NwchemOutputError> {
        let at = self.here();
        let token = value.split_whitespace().next().unwrap_or("");
        let hartree = number(token, at)?;
        if matches!(method, "SCF" | "DFT")
            && let Some(frame) = self.out.frames.last_mut()
            && frame.energy.is_none()
        {
            frame.energy = Some(hartree);
        }
        self.out.energies.push(NwchemOutputEnergy {
            method: method.to_string(),
            hartree,
            line: at,
        });
        Ok(())
    }

    /// Header, dashes, blank, units line, blank, column header, dashes,
    /// then `No. Tag Charge X Y Z` rows up to a blank line.
    fn geometry(&mut self, name: &str) -> Result<(), NwchemOutputError> {
        let at = self.here();
        self.next_line()?;
        self.next_line()?;
        let units = self.next_line()?.trim();
        let scale = if units.starts_with("Output coordinates in angstroms") {
            1.0
        } else if units.starts_with("Output coordinates in a.u.") {
            1.0 / NWCHEM_ANGSTROM_BOHR
        } else {
            return Err(error(self.here(), "expected 'Output coordinates in …'"));
        };
        for _ in 0..3 {
            self.next_line()?;
        }
        let mut frame = NwchemOutputFrame {
            line: at,
            name: name.to_string(),
            step: self.step,
            labels: Vec::new(),
            elements: Vec::new(),
            nuclear_charges: Vec::new(),
            positions: Vec::new(),
            energy: None,
        };
        loop {
            let text = self.next_line()?;
            if text.trim().is_empty() {
                break;
            }
            self.row(text, scale, &mut frame)?;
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

    /// Blank, two header lines, then `1 C x y z gx gy gz` rows (bohr) up
    /// to a blank line.
    fn gradient(&mut self, method: &str) -> Result<(), NwchemOutputError> {
        let at = self.here();
        for _ in 0..3 {
            self.next_line()?;
        }
        let mut g = NwchemGradient {
            line: at,
            method: method.trim().to_string(),
            labels: Vec::new(),
            positions: Vec::new(),
            gradient: Vec::new(),
        };
        loop {
            let text = self.next_line()?;
            let line = self.here();
            let tokens: Vec<&str> = text.split_whitespace().collect();
            if tokens.is_empty() {
                break;
            }
            let n = tokens.len();
            if n != 8 || tokens[0].parse::<usize>().is_err() {
                return Err(error(line, "expected 'atom tag x y z gx gy gz'"));
            }
            self.atoms += 1;
            if self.atoms > self.limits.max_atoms {
                return Err(error(line, "atom limit exceeded"));
            }
            let mut v = [0.0; 6];
            for (slot, t) in v.iter_mut().zip(&tokens[n - 6..]) {
                *slot = number(t, line)?;
            }
            g.labels.push(tokens[1].to_string());
            g.positions
                .push([v[0], v[1], v[2]].map(|x| x / NWCHEM_ANGSTROM_BOHR));
            g.gradient.push([v[3], v[4], v[5]]);
        }
        if g.positions.is_empty() {
            return Err(error(at, "empty gradient table"));
        }
        if self.out.gradients.len() >= self.limits.max_frames {
            return Err(error(at, "frame limit exceeded"));
        }
        self.out.gradients.push(g);
        Ok(())
    }

    /// `1 C 6.0000 x y z` (tags have no spaces).
    fn row(
        &mut self,
        text: &str,
        scale: f64,
        frame: &mut NwchemOutputFrame,
    ) -> Result<(), NwchemOutputError> {
        let line = self.here();
        let tokens: Vec<&str> = text.split_whitespace().collect();
        if tokens.len() != 6 || tokens[0].parse::<usize>().is_err() {
            return Err(error(line, "expected 'No. Tag Charge X Y Z'"));
        }
        let n = tokens.len();
        let label = tokens[1].to_string();
        let charge = number(tokens[n - 4], line)?;
        let element = match nwchem_tag_element(&label) {
            Some(element) => element,
            None if charge == 0.0 => None,
            None => return Err(error(line, format!("unknown tag '{label}'"))),
        };
        self.atoms += 1;
        if self.atoms > self.limits.max_atoms {
            return Err(error(line, "atom limit exceeded"));
        }
        let mut p = [0.0; 3];
        for (v, t) in p.iter_mut().zip(&tokens[n - 3..]) {
            *v = number(t, line)? * scale;
        }
        frame.labels.push(label);
        frame.elements.push(element);
        frame.nuclear_charges.push(charge);
        frame.positions.push(p);
        Ok(())
    }
}
