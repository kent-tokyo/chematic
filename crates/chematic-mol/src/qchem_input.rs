//! Q-Chem Cartesian molecule and REM input sections.
use serde::{Deserialize, Serialize};

/// Atomic numbers and Cartesian positions in angstroms.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct QchemAtom {
    pub atomic_number: u8,
    pub position: [f64; 3],
}

/// The molecule and user-supplied REM keywords for a Q-Chem job.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct QchemInput {
    pub charge: i32,
    pub multiplicity: u32,
    pub atoms: Vec<QchemAtom>,
    /// Optional comment section, stored as ordered lines.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub comment: Option<Vec<String>>,
    /// Ordered keyword lines without section delimiters.
    pub rem: Vec<String>,
}

fn write_rem(output: &mut String, lines: &[String]) -> Result<(), String> {
    use std::fmt::Write;
    let mut rem_bytes = 0usize;
    for line in lines {
        rem_bytes = rem_bytes
            .checked_add(line.len())
            .ok_or("REM input exceeds size limit")?;
        let mut fields = line
            .split(|c: char| c.is_ascii_whitespace() || c == '=' || c == ',')
            .filter(|field| !field.is_empty());
        let key = fields.next().unwrap_or("");
        let unsafe_units = if key.eq_ignore_ascii_case("input_bohr") {
            let value = fields.next();
            !value.is_some_and(|v| v.eq_ignore_ascii_case("false") || v == "0")
                || fields.next().is_some()
        } else {
            false
        };
        if unsafe_units
            || key.is_empty()
            || !key.chars().all(|c| c.is_ascii_alphanumeric() || c == '_')
            || line.len() > 1024
            || rem_bytes > 1_000_000
            || line.trim().is_empty()
            || line.contains('$')
            || line.chars().any(char::is_control)
            || line.contains('#')
        {
            return Err("invalid or unsupported REM keyword line".into());
        }
        writeln!(output, "{line}").unwrap();
    }
    Ok(())
}

/// Serialize a single Cartesian job, rejecting invalid and ambiguous fields.
pub fn write_qchem_input(input: &QchemInput) -> Result<String, String> {
    use std::fmt::Write;
    if input.multiplicity == 0
        || input.atoms.is_empty()
        || input.atoms.len() > 100_000
        || input.rem.len() > 10_000
    {
        return Err("invalid multiplicity or atom count".into());
    }
    let mut output = String::new();
    if let Some(comment) = &input.comment {
        if comment.len() > 10_000 {
            return Err("comment line limit exceeded".into());
        }
        let mut bytes = 0usize;
        output.push_str("$comment\n");
        for line in comment {
            bytes = bytes
                .checked_add(line.len())
                .ok_or("comment size limit exceeded")?;
            if bytes > 1_000_000
                || line.len() > 1024
                || line.contains('$')
                || line.chars().any(char::is_control)
            {
                return Err("invalid comment line".into());
            }
            writeln!(output, "{line}").unwrap();
        }
        output.push_str("$end\n\n");
    }
    write!(
        output,
        "$molecule\n{} {}\n",
        input.charge, input.multiplicity
    )
    .unwrap();
    for atom in &input.atoms {
        if !(1..=118).contains(&atom.atomic_number) || atom.position.iter().any(|x| !x.is_finite())
        {
            return Err("invalid atomic number or coordinate".into());
        }
        writeln!(
            output,
            "{} {} {} {}",
            atom.atomic_number, atom.position[0], atom.position[1], atom.position[2]
        )
        .unwrap();
    }
    output.push_str("$end\n\n$rem\n");
    write_rem(&mut output, &input.rem)?;
    output.push_str("$end\n");
    Ok(output)
}

fn parse_atom(row: &str) -> Result<QchemAtom, String> {
    use chematic_core::Element;
    let fields: Vec<_> = row
        .split(|c: char| c.is_whitespace() || c == ',' || c == '=')
        .filter(|field| !field.is_empty())
        .collect();
    if fields.len() != 4 {
        return Err("invalid Cartesian atom row".into());
    }
    let atomic_number = if let Ok(number) = fields[0].parse::<u8>() {
        number
    } else {
        let symbol = fields[0];
        if symbol.is_empty() || symbol.len() > 2 || !symbol.bytes().all(|b| b.is_ascii_alphabetic())
        {
            return Err("invalid element symbol".into());
        }
        let mut canonical = symbol.to_ascii_lowercase();
        canonical
            .get_mut(0..1)
            .ok_or("invalid element symbol")?
            .make_ascii_uppercase();
        Element::from_symbol(&canonical)
            .ok_or("invalid element symbol")?
            .atomic_number()
    };
    let mut position = [0.; 3];
    for (value, field) in position.iter_mut().zip(&fields[1..]) {
        *value = field
            .replace(['D', 'd'], "E")
            .parse::<f64>()
            .map_err(|_| "invalid coordinate")?;
    }
    Ok(QchemAtom {
        atomic_number,
        position,
    })
}

fn section_name(
    trimmed: &str,
    molecule_seen: bool,
    rem_seen: bool,
    comment_seen: bool,
) -> Result<&'static str, String> {
    if trimmed.eq_ignore_ascii_case("$molecule") && !molecule_seen {
        Ok("molecule")
    } else if trimmed.eq_ignore_ascii_case("$rem") && !rem_seen {
        Ok("rem")
    } else if trimmed.eq_ignore_ascii_case("$comment") && !comment_seen {
        Ok("comment")
    } else {
        Err("unsupported or repeated Q-Chem section".into())
    }
}

/// Read one Cartesian Q-Chem job with optional comment and REM sections.
/// Unrepresented sections, bohr units, mixed jobs and non-Cartesian atoms refuse.
pub fn parse_qchem_input(text: &str) -> Result<QchemInput, String> {
    if text.len() > 16 * 1024 * 1024 {
        return Err("Q-Chem input exceeds byte limit".into());
    }
    let mut active: Option<&str> = None;
    let mut molecule: Option<Vec<String>> = None;
    let mut rem: Option<Vec<String>> = None;
    let mut comment: Option<Vec<String>> = None;
    let mut body = Vec::new();
    for line in text.lines() {
        let trimmed = line.trim();
        if let Some(section) = active {
            if trimmed.eq_ignore_ascii_case("$end") {
                match section {
                    "molecule" => molecule = Some(std::mem::take(&mut body)),
                    "rem" => rem = Some(std::mem::take(&mut body)),
                    "comment" => comment = Some(std::mem::take(&mut body)),
                    _ => unreachable!(),
                }
                active = None;
            } else if trimmed.starts_with('$') {
                return Err("unsupported or nested Q-Chem section".into());
            } else {
                body.push(line.to_string());
                if body.len() > 100_001 {
                    return Err("Q-Chem section line limit exceeded".into());
                }
            }
        } else if !trimmed.is_empty() {
            active = Some(section_name(
                trimmed,
                molecule.is_some(),
                rem.is_some(),
                comment.is_some(),
            )?);
        }
    }
    if active.is_some() {
        return Err("unterminated Q-Chem section".into());
    }
    let molecule = molecule.ok_or("missing molecule section")?;
    let mut rows = molecule.iter().map(|s| s.trim()).filter(|s| !s.is_empty());
    let header: Vec<_> = rows
        .next()
        .ok_or("missing charge and multiplicity")?
        .split(|c: char| c.is_whitespace() || c == ',' || c == '=')
        .filter(|field| !field.is_empty())
        .collect();
    if header.len() != 2 {
        return Err("invalid charge and multiplicity".into());
    }
    let charge = header[0].parse().map_err(|_| "invalid charge")?;
    let multiplicity = header[1].parse().map_err(|_| "invalid multiplicity")?;
    let mut atoms = Vec::new();
    for row in rows {
        atoms.push(parse_atom(row)?);
    }
    let rem = rem
        .ok_or("missing REM section")?
        .into_iter()
        .map(|s| s.trim().to_string())
        .filter(|s| !s.is_empty())
        .collect();
    let record = QchemInput {
        charge,
        multiplicity,
        atoms,
        comment,
        rem,
    };
    // Keep read and write validation consistent, including units and finite values.
    write_qchem_input(&record)?;
    Ok(record)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn water_and_invalid_input() {
        let mut input = QchemInput {
            charge: -1,
            multiplicity: 2,
            atoms: vec![
                QchemAtom {
                    atomic_number: 8,
                    position: [0.0, 1.25, -0.5],
                },
                QchemAtom {
                    atomic_number: 1,
                    position: [0.0, 0.0, 0.0],
                },
            ],
            comment: None,
            rem: vec!["method hf".into(), "basis sto-3g".into()],
        };
        assert_eq!(
            write_qchem_input(&input).unwrap(),
            "$molecule\n-1 2\n8 0 1.25 -0.5\n1 0 0 0\n$end\n\n$rem\nmethod hf\nbasis sto-3g\n$end\n"
        );
        input.rem.push("$end".into());
        assert!(write_qchem_input(&input).is_err());
        input.rem.clear();
        input.rem.push("InPuT_bOhR = TRUE".into());
        assert!(write_qchem_input(&input).is_err());
        input.rem.clear();
        input.atoms[0].position[0] = f64::NAN;
        assert!(write_qchem_input(&input).is_err());
    }
}
