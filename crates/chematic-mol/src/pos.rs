//! POS crystal text: primitive vectors and a seven-column basis table.
use chematic_core::Element;
use serde::{Deserialize, Serialize};

/// One POS basis row. Fractional and Cartesian columns are retained separately.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct PosAtom {
    pub atomic_number: u8,
    pub fractional: [f64; 3],
    pub cartesian: [f64; 3],
}

/// One POS record; uninterpreted sections remain available in `source_text`.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct PosRecord {
    pub title: String,
    pub primitive_vectors: Option<[[f64; 3]; 3]>,
    pub atoms: Vec<PosAtom>,
    pub source_text: String,
}

fn error(message: &str) -> String {
    format!("POS: {message}")
}

fn number(token: &str) -> Result<f64, String> {
    let value: f64 = token.parse().map_err(|_| error("invalid number"))?;
    if !value.is_finite() {
        return Err(error("non-finite number"));
    }
    Ok(value)
}

fn vector(tokens: &[&str]) -> Result<[f64; 3], String> {
    Ok([number(tokens[0])?, number(tokens[1])?, number(tokens[2])?])
}

fn basis_table(
    lines: &[&str],
    index: usize,
    count: usize,
) -> Result<(Vec<PosAtom>, usize), String> {
    let header: Vec<_> = lines
        .get(index + 1)
        .ok_or_else(|| error("missing basis header"))?
        .split_whitespace()
        .collect();
    if header != ["Atom", "Lattice", "Coordinates", "Cartesian", "Coordinates"]
        || !lines.get(index + 2).is_some_and(|s| s.trim().is_empty())
    {
        return Err(error("unsupported basis table header"));
    }
    let mut found = Vec::with_capacity(count);
    for row in 0..count {
        let fields: Vec<_> = lines
            .get(index + 3 + row)
            .ok_or_else(|| error("incomplete basis table"))?
            .split_whitespace()
            .collect();
        if fields.len() != 7 {
            return Err(error("invalid basis row"));
        }
        let element = Element::from_symbol(fields[0]).ok_or_else(|| error("unknown element"))?;
        found.push(PosAtom {
            atomic_number: element.atomic_number(),
            fractional: vector(&fields[1..4])?,
            cartesian: vector(&fields[4..7])?,
        });
    }
    let next_index = index + 3 + count;
    if lines.get(next_index).is_some_and(|s| !s.trim().is_empty()) {
        return Err(error("basis table must end after declared atom count"));
    }
    Ok((found, next_index))
}

/// Read a bounded POS record containing one basis table and optional primitive vectors.
/// No units, bonding, space-group interpretation or coordinate conversion is inferred.
pub fn parse_pos(text: &str) -> Result<PosRecord, String> {
    if text.len() > 16 * 1024 * 1024 {
        return Err(error("input byte limit exceeded"));
    }
    if text
        .chars()
        .any(|c| c.is_control() && !matches!(c, '\n' | '\r' | '\t'))
    {
        return Err(error("unsupported control character"));
    }
    let lines: Vec<_> = text.lines().collect();
    let count: usize = lines
        .first()
        .ok_or_else(|| error("missing atom count"))?
        .trim()
        .parse()
        .map_err(|_| error("invalid atom count"))?;
    if count == 0 || count > 100_000 {
        return Err(error("atom count limit exceeded"));
    }
    let title = lines
        .get(1)
        .ok_or_else(|| error("missing title"))?
        .to_string();
    let mut cell = None;
    let mut atoms = None;
    let mut index = 2;
    while index < lines.len() {
        let line = lines[index].trim();
        if line == "Primitive vectors" {
            if cell.is_some() {
                return Err(error("repeated primitive vectors"));
            }
            let mut rows = [[0.0; 3]; 3];
            for (i, row) in rows.iter_mut().enumerate() {
                let fields: Vec<_> = lines
                    .get(index + i + 1)
                    .ok_or_else(|| error("incomplete primitive vectors"))?
                    .split_whitespace()
                    .collect();
                if fields.len() != 5 || fields[0] != format!("a({})", i + 1) || fields[1] != "=" {
                    return Err(error("invalid primitive vector row"));
                }
                *row = vector(&fields[2..])?;
            }
            cell = Some(rows);
            index += 4;
            continue;
        }
        if line == "Basis Vectors:" {
            if atoms.is_some() {
                return Err(error("repeated basis table"));
            }
            let (found, next_index) = basis_table(&lines, index, count)?;
            index = next_index;
            atoms = Some(found);
            continue;
        }
        index += 1;
    }
    Ok(PosRecord {
        title,
        primitive_vectors: cell,
        atoms: atoms.ok_or_else(|| error("missing basis table"))?,
        source_text: text.to_owned(),
    })
}
