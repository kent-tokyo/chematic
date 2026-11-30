//! XSF / AXSF reader.

use std::collections::BTreeMap;

use super::{
    XsfAtom, XsfCoordinates, XsfError, XsfFrame, XsfLimits, XsfPeriodicity, XsfRecord, XsfVectors,
    error, number, species_element,
};

/// Read an XSF or AXSF file with default limits.
pub fn parse_xsf(input: &str) -> Result<XsfRecord, XsfError> {
    parse_xsf_with_limits(input, &XsfLimits::default())
}

/// Read an XSF or AXSF file. Unknown keywords, malformed numbers, short
/// sections, atom-count mismatches and per-step cells without a frame are
/// refused with their line number.
pub fn parse_xsf_with_limits(input: &str, limits: &XsfLimits) -> Result<XsfRecord, XsfError> {
    if input.len() > limits.max_input_bytes {
        return Err(error(0, "input byte limit exceeded"));
    }
    let lines: Vec<&str> = input
        .lines()
        .map(|line| line.strip_suffix('\r').unwrap_or(line))
        .collect();
    let mut reader = Reader {
        lines: &lines,
        next: 0,
        limits,
        record: XsfRecord {
            comments: Vec::new(),
            animsteps: None,
            periodicity: None,
            primvec: None,
            convvec: None,
            frames: Vec::new(),
            blocks: Vec::new(),
        },
        pending: BTreeMap::new(),
        atoms_total: 0,
    };
    reader.run()?;
    if let Some((step, _)) = reader.pending.iter().next() {
        return Err(error(0, format!("PRIMVEC/CONVVEC {step} has no frame")));
    }
    Ok(reader.record)
}

#[derive(Default)]
struct StepCell {
    primvec: Option<XsfVectors>,
    convvec: Option<XsfVectors>,
}

struct Reader<'a> {
    lines: &'a [&'a str],
    next: usize,
    limits: &'a XsfLimits,
    record: XsfRecord,
    pending: BTreeMap<usize, StepCell>,
    atoms_total: usize,
}

impl<'a> Reader<'a> {
    fn take(&mut self) -> Option<(usize, &'a str)> {
        let line = self.lines.get(self.next)?;
        self.next += 1;
        Some((self.next, line))
    }

    fn run(&mut self) -> Result<(), XsfError> {
        while let Some((number, line)) = self.take() {
            let trimmed = line.trim();
            if trimmed.is_empty() {
                continue;
            }
            if let Some(comment) = trimmed.strip_prefix('#') {
                self.record.comments.push(comment.to_string());
                continue;
            }
            let mut words = trimmed.split_whitespace();
            let keyword = words.next().unwrap_or_default().to_ascii_uppercase();
            let step = words
                .next()
                .map(|w| {
                    w.parse::<usize>()
                        .map_err(|_| error(number, format!("invalid step '{w}'")))
                })
                .transpose()?;
            if words.next().is_some() {
                return Err(error(number, format!("unexpected text after {keyword}")));
            }
            match keyword.as_str() {
                "ANIMSTEPS" => {
                    let steps = step.ok_or_else(|| error(number, "ANIMSTEPS needs a count"))?;
                    if steps > self.limits.max_frames {
                        return Err(error(number, "frame limit exceeded"));
                    }
                    self.record.animsteps = Some(steps);
                }
                "MOLECULE" | "POLYMER" | "SLAB" | "CRYSTAL" => {
                    self.no_step(step, number, &keyword)?;
                    if self.record.periodicity.is_some() {
                        return Err(error(number, "periodicity given twice"));
                    }
                    self.record.periodicity = Some(match keyword.as_str() {
                        "MOLECULE" => XsfPeriodicity::Molecule,
                        "POLYMER" => XsfPeriodicity::Polymer,
                        "SLAB" => XsfPeriodicity::Slab,
                        _ => XsfPeriodicity::Crystal,
                    });
                }
                "PRIMVEC" | "CONVVEC" => {
                    let vectors = self.vectors(number)?;
                    let primary = keyword == "PRIMVEC";
                    let slot = match step {
                        None if primary => &mut self.record.primvec,
                        None => &mut self.record.convvec,
                        Some(step) => {
                            let cell = self.pending.entry(step).or_default();
                            if primary {
                                &mut cell.primvec
                            } else {
                                &mut cell.convvec
                            }
                        }
                    };
                    if slot.replace(vectors).is_some() {
                        return Err(error(number, format!("{keyword} given twice")));
                    }
                }
                "PRIMCOORD" => {
                    let (count, flag) = self.count_line(number)?;
                    let atoms = self.atoms(Some(count), number)?;
                    self.push_frame(step, XsfCoordinates::Primcoord { flag }, atoms, number)?;
                }
                "ATOMS" => {
                    let atoms = self.atoms(None, number)?;
                    self.push_frame(step, XsfCoordinates::Atoms, atoms, number)?;
                }
                _ if keyword == "BEGIN_INFO" || keyword.starts_with("BEGIN_BLOCK_DATAGRID") => {
                    self.block(number, line, &keyword)?;
                }
                _ => return Err(error(number, format!("unknown keyword '{keyword}'"))),
            }
        }
        Ok(())
    }

    fn no_step(&self, step: Option<usize>, line: usize, keyword: &str) -> Result<(), XsfError> {
        match step {
            Some(_) => Err(error(line, format!("{keyword} takes no number"))),
            None => Ok(()),
        }
    }

    fn data_line(&mut self, after: usize, what: &str) -> Result<(usize, Vec<String>), XsfError> {
        loop {
            let Some((number, line)) = self.take() else {
                return Err(error(after, format!("file ends inside {what}")));
            };
            let trimmed = line.trim();
            if trimmed.is_empty() || trimmed.starts_with('#') {
                continue;
            }
            return Ok((
                number,
                trimmed.split_whitespace().map(str::to_string).collect(),
            ));
        }
    }

    fn vectors(&mut self, header: usize) -> Result<XsfVectors, XsfError> {
        let mut rows: Vec<[String; 3]> = Vec::with_capacity(3);
        for _ in 0..3 {
            let (line, tokens) = self.data_line(header, "a lattice vector block")?;
            let row: [String; 3] = tokens
                .try_into()
                .map_err(|_| error(line, "a lattice vector needs three numbers"))?;
            for token in &row {
                number(token, line)?;
            }
            rows.push(row);
        }
        Ok(rows.try_into().expect("three rows"))
    }

    fn count_line(&mut self, header: usize) -> Result<(usize, String), XsfError> {
        let (line, tokens) = self.data_line(header, "PRIMCOORD")?;
        let [count, flag]: [String; 2] = tokens
            .try_into()
            .map_err(|_| error(line, "PRIMCOORD count line needs 'natoms flag'"))?;
        let count = count
            .parse::<usize>()
            .map_err(|_| error(line, "invalid atom count"))?;
        if count > self.limits.max_atoms {
            return Err(error(line, "atom limit exceeded"));
        }
        Ok((count, flag))
    }

    /// `expected` atoms (PRIMCOORD) or, for ATOMS, every following atom line.
    fn atoms(&mut self, expected: Option<usize>, header: usize) -> Result<Vec<XsfAtom>, XsfError> {
        let mut atoms = Vec::new();
        while expected.is_none_or(|n| atoms.len() < n) {
            let Some(line) = self.lines.get(self.next) else {
                break;
            };
            let trimmed = line.trim();
            let tokens: Vec<&str> = trimmed.split_whitespace().collect();
            let looks_like_atom =
                matches!(tokens.len(), 4 | 7) && species_element(tokens[0]).is_some();
            if expected.is_none() && !looks_like_atom {
                break;
            }
            self.next += 1;
            let line_number = self.next;
            if trimmed.is_empty() || trimmed.starts_with('#') {
                continue;
            }
            if !looks_like_atom {
                return Err(error(
                    line_number,
                    "atom line needs a species and 3 (or 6) numbers",
                ));
            }
            for token in &tokens[1..] {
                number(token, line_number)?;
            }
            let triple = |a: &[&str]| [a[0].to_string(), a[1].to_string(), a[2].to_string()];
            atoms.push(XsfAtom {
                species: tokens[0].to_string(),
                position: triple(&tokens[1..4]),
                force: (tokens.len() == 7).then(|| triple(&tokens[4..7])),
            });
            self.atoms_total += 1;
            if self.atoms_total > self.limits.max_atoms {
                return Err(error(line_number, "atom limit exceeded"));
            }
        }
        if let Some(n) = expected
            && atoms.len() != n
        {
            return Err(error(
                header,
                format!("PRIMCOORD has {} of {n} atoms", atoms.len()),
            ));
        }
        Ok(atoms)
    }

    fn push_frame(
        &mut self,
        step: Option<usize>,
        coordinates: XsfCoordinates,
        atoms: Vec<XsfAtom>,
        line: usize,
    ) -> Result<(), XsfError> {
        if self.record.frames.len() >= self.limits.max_frames {
            return Err(error(line, "frame limit exceeded"));
        }
        let cell = step
            .and_then(|s| self.pending.remove(&s))
            .unwrap_or_default();
        self.record.frames.push(XsfFrame {
            step,
            primvec: cell.primvec,
            convvec: cell.convvec,
            coordinates,
            atoms,
        });
        Ok(())
    }

    fn block(&mut self, start: usize, first: &str, keyword: &str) -> Result<(), XsfError> {
        let end = keyword.replacen("BEGIN", "END", 1);
        let mut lines = vec![first.to_string()];
        loop {
            let Some((_, line)) = self.take() else {
                return Err(error(start, format!("{keyword} has no {end}")));
            };
            lines.push(line.to_string());
            if line.trim().eq_ignore_ascii_case(&end) {
                break;
            }
        }
        self.record.blocks.push(lines);
        Ok(())
    }
}
