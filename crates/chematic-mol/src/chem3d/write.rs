//! Chem3D Cartesian writer (Open Babel's column layout).

use std::collections::HashSet;
use std::fmt::Write as _;

use super::{Chem3dError, Chem3dRecord, error};
use crate::exact_decimal::exact_decimal;

/// Right-aligned in `width`, or after one space when wider.
fn pad(text: String, width: usize) -> String {
    if text.len() < width {
        format!("{text:>width$}")
    } else {
        format!(" {text}")
    }
}

fn coordinate(value: f64, width: usize) -> Result<String, Chem3dError> {
    let text = exact_decimal(value, 4)
        .ok_or_else(|| error(0, format!("coordinate {value} is not finite")))?;
    Ok(pad(text, width))
}

/// Write a record: the atom count line, then atoms as
/// `%-3s %-5d%9.4f%10.4f%10.4f%6d` plus `%6d` per neighbor, with more
/// decimals (and a separating space) where a value needs them to read back
/// unchanged. Refuses neighbors without an atom type, symbols with whitespace, duplicate or zero serials,
/// neighbors that are not atoms of the record and non-finite coordinates.
pub fn write_chem3d(record: &Chem3dRecord) -> Result<String, Chem3dError> {
    if record.header_rest.contains(['\n', '\r'])
        || record.header_rest.starts_with(|c: char| c.is_ascii_digit())
    {
        return Err(error(
            0,
            "header text contains a line break or starts with a digit",
        ));
    }
    let serials: HashSet<u32> = record.atoms.iter().map(|a| a.serial).collect();
    if serials.len() != record.atoms.len() || serials.contains(&0) {
        return Err(error(0, "atom serials must be unique and positive"));
    }
    let mut out = String::new();
    let _ = writeln!(out, "{}{}", record.atoms.len(), record.header_rest);
    for a in &record.atoms {
        if a.symbol.is_empty() || !a.symbol.bytes().all(|b| b.is_ascii_graphic()) {
            return Err(error(
                0,
                format!(
                    "atom {}: symbol must be printable ASCII without spaces",
                    a.serial
                ),
            ));
        }
        if let Some(n) = a
            .neighbors
            .iter()
            .find(|n| **n == 0 || !serials.contains(n))
        {
            return Err(error(
                0,
                format!("atom {}: neighbor {n} is not an atom", a.serial),
            ));
        }
        let _ = write!(
            out,
            "{:<3} {:<5}{}{}{}",
            a.symbol,
            a.serial,
            coordinate(a.position[0], 9)?,
            coordinate(a.position[1], 10)?,
            coordinate(a.position[2], 10)?,
        );
        match a.atom_type {
            Some(t) => out.push_str(&pad(t.to_string(), 6)),
            None if a.neighbors.is_empty() => {}
            None => {
                return Err(error(
                    0,
                    format!("atom {}: neighbors need an atom type", a.serial),
                ));
            }
        }
        for n in &a.neighbors {
            out.push_str(&pad(n.to_string(), 6));
        }
        out.push('\n');
    }
    Ok(out)
}
