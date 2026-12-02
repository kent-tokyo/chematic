//! Bounded reader/writer for the Cartesian ADF input emitted by Open Babel.
use chematic_core::Element;
use serde::{Deserialize, Serialize};

use crate::QchemAtom;

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct AdfInput {
    pub title: String,
    pub charge: i32,
    pub multiplicity: u32,
    pub atoms: Vec<QchemAtom>,
    /// Uninterpreted, nonempty lines inside the Basis block.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub basis_lines: Vec<String>,
    /// Uninterpreted, nonempty lines inside the Geometry block.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub geometry_lines: Vec<String>,
}

fn err(message: &str) -> String {
    format!("ADF input: {message}")
}

fn validate_block(lines: &[String]) -> Result<(), String> {
    let mut bytes = 0usize;
    if lines.len() > 10_000 {
        return Err(err("block line limit exceeded"));
    }
    for line in lines {
        bytes = bytes
            .checked_add(line.len())
            .ok_or_else(|| err("block size limit exceeded"))?;
        if bytes > 1_000_000
            || line.is_empty()
            || line.trim() != line
            || line.chars().any(char::is_control)
            || line
                .split_whitespace()
                .next()
                .is_some_and(|part| part.eq_ignore_ascii_case("end"))
        {
            return Err(err("invalid block line"));
        }
    }
    Ok(())
}

fn read_block<'a>(
    lines: &mut impl Iterator<Item = &'a str>,
    name: &str,
) -> Result<Vec<String>, String> {
    if !lines
        .next()
        .is_some_and(|line| line.eq_ignore_ascii_case(name))
    {
        return Err(err("missing template block"));
    }
    let mut content = Vec::new();
    loop {
        let line = lines
            .next()
            .ok_or_else(|| err("unterminated template block"))?;
        if line.eq_ignore_ascii_case("end") {
            break;
        }
        content.push(line.to_string());
        if content.len() > 10_000 {
            return Err(err("block line limit exceeded"));
        }
    }
    validate_block(&content)?;
    Ok(content)
}

fn parse_atom(line: &str) -> Result<QchemAtom, String> {
    let fields: Vec<_> = line.split_whitespace().collect();
    if fields.len() != 4 {
        return Err(err("invalid atom row"));
    }
    let atomic_number = Element::from_symbol(fields[0])
        .ok_or_else(|| err("invalid element"))?
        .atomic_number();
    let mut position = [0.; 3];
    for (value, field) in position.iter_mut().zip(&fields[1..]) {
        *value = field
            .replace(['D', 'd'], "E")
            .parse::<f64>()
            .map_err(|_| err("invalid coordinate"))?;
        if !value.is_finite() {
            return Err(err("nonfinite coordinate"));
        }
    }
    Ok(QchemAtom {
        atomic_number,
        position,
    })
}

fn read_title_charge<'a>(
    lines: &mut impl Iterator<Item = &'a str>,
) -> Result<(String, i32, u32), String> {
    let title_line = lines.next().ok_or_else(|| err("missing TITLE"))?;
    let mut title_parts = title_line.splitn(2, char::is_whitespace);
    if !title_parts
        .next()
        .unwrap_or("")
        .eq_ignore_ascii_case("title")
    {
        return Err(err("expected TITLE"));
    }
    let title = title_parts.next().unwrap_or("").trim().to_string();
    if title.chars().any(char::is_control) {
        return Err(err("invalid title"));
    }
    let charge_fields: Vec<_> = lines
        .next()
        .ok_or_else(|| err("missing CHARGE"))?
        .split_whitespace()
        .collect();
    if charge_fields.len() != 3 || !charge_fields[0].eq_ignore_ascii_case("charge") {
        return Err(err("expected charge and unpaired-spin count"));
    }
    let charge = charge_fields[1]
        .parse()
        .map_err(|_| err("invalid charge"))?;
    let spins: u32 = charge_fields[2]
        .parse()
        .map_err(|_| err("invalid unpaired-spin count"))?;
    let multiplicity = spins
        .checked_add(1)
        .filter(|n| *n <= i32::MAX as u32)
        .ok_or_else(|| err("invalid multiplicity"))?;
    Ok((title, charge, multiplicity))
}

/// Read the Cartesian Open Babel ADF template and retain flat Basis/Geometry lines.
/// Unrecognized top-level controls and nested blocks are refused.
pub fn parse_adf_input(text: &str) -> Result<AdfInput, String> {
    if text.len() > 16 * 1024 * 1024 {
        return Err(err("input exceeds byte limit"));
    }
    let mut lines = text.lines().map(str::trim).filter(|line| !line.is_empty());
    let (title, charge, multiplicity) = read_title_charge(&mut lines)?;
    if !lines
        .next()
        .ok_or_else(|| err("missing atom-count header"))?
        .eq_ignore_ascii_case("number of atoms")
    {
        return Err(err("expected atom-count header"));
    }
    let count: usize = lines
        .next()
        .ok_or_else(|| err("missing atom count"))?
        .parse()
        .map_err(|_| err("invalid atom count"))?;
    if count == 0 || count > 100_000 {
        return Err(err("invalid atom count"));
    }
    let atom_header: Vec<_> = lines
        .next()
        .ok_or_else(|| err("missing ATOMS"))?
        .split_whitespace()
        .collect();
    if atom_header.len() != 2
        || !atom_header[0].eq_ignore_ascii_case("atoms")
        || !atom_header[1].eq_ignore_ascii_case("cartesian")
    {
        return Err(err("expected Cartesian ATOMS"));
    }
    let mut atoms = Vec::with_capacity(count);
    for _ in 0..count {
        let line = lines.next().ok_or_else(|| err("missing atom"))?;
        atoms.push(parse_atom(line)?);
    }
    if !lines
        .next()
        .is_some_and(|line| line.eq_ignore_ascii_case("end"))
    {
        return Err(err("unterminated ATOMS section"));
    }
    let basis_lines = read_block(&mut lines, "Basis")?;
    let geometry_lines = read_block(&mut lines, "Geometry")?;
    if lines.next().is_some() {
        return Err(err("unexpected trailing content"));
    }
    Ok(AdfInput {
        title,
        charge,
        multiplicity,
        atoms,
        basis_lines,
        geometry_lines,
    })
}

/// Write the Open Babel Cartesian ADF template, retaining its title.
pub fn write_adf_input(input: &AdfInput) -> Result<String, String> {
    if input.title.trim() != input.title || input.title.chars().any(char::is_control) {
        return Err(err("invalid title"));
    }
    validate_block(&input.basis_lines)?;
    validate_block(&input.geometry_lines)?;
    let mut output = crate::write_openbabel_adf(
        &input
            .atoms
            .iter()
            .map(|atom| (atom.atomic_number, atom.position))
            .collect::<Vec<_>>(),
        input.charge,
        input.multiplicity,
    )?;
    if !input.title.is_empty() {
        output.insert_str("TITLE".len(), &format!(" {}", input.title));
    }
    let block = |name: &str, lines: &[String]| {
        let mut text = format!("{name}\n");
        for line in lines {
            text.push_str("  ");
            text.push_str(line);
            text.push('\n');
        }
        text.push_str("End");
        text
    };
    let replacement = format!(
        "{}\n\n{}",
        block("Basis", &input.basis_lines),
        block("Geometry", &input.geometry_lines)
    );
    output = output.replacen("Basis\nEnd\n\nGeometry\nEnd", &replacement, 1);
    Ok(output)
}
