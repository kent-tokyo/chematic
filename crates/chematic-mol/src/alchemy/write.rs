//! Alchemy writer (Open Babel's column layout).

use std::collections::HashSet;
use std::fmt::Write as _;

use super::{AlchemyError, AlchemyRecord, error};
use crate::exact_decimal::exact_decimal;

/// Right-aligned in `width`, or after one space when wider.
fn field(value: f64, width: usize, what: &str) -> Result<String, AlchemyError> {
    let text =
        exact_decimal(value, 4).ok_or_else(|| error(0, format!("{what} {value} is not finite")))?;
    Ok(if text.len() < width {
        format!("{text:>width$}")
    } else {
        format!(" {text}")
    })
}

/// Write a record: `%5d ATOMS, %5d BONDS, %5d CHARGES`, atoms as
/// `%5d %-4s%10.4f%9.4f%9.4f%11.4f` and bonds as `%5d %5d %5d  KIND`,
/// with more decimals (and a separating space) where a value needs them
/// to read back unchanged. Refuses types with whitespace, duplicate atom
/// serials, bonds to unknown atoms and non-finite numbers.
pub fn write_alchemy(record: &AlchemyRecord) -> Result<String, AlchemyError> {
    if record.header_rest.contains(['\n', '\r']) {
        return Err(error(0, "header text contains a line break"));
    }
    let serials: HashSet<u32> = record.atoms.iter().map(|a| a.serial).collect();
    if serials.len() != record.atoms.len() || serials.contains(&0) {
        return Err(error(0, "atom serials must be unique and positive"));
    }
    let mut out = String::new();
    let _ = writeln!(
        out,
        "{:5} ATOMS, {:5} BONDS, {:5} CHARGES{}",
        record.atoms.len(),
        record.bonds.len(),
        record.charges,
        record.header_rest
    );
    for a in &record.atoms {
        if a.atom_type.is_empty() || !a.atom_type.bytes().all(|b| b.is_ascii_graphic()) {
            return Err(error(
                0,
                format!(
                    "atom {}: type must be printable ASCII without spaces",
                    a.serial
                ),
            ));
        }
        let _ = writeln!(
            out,
            "{:5} {:<4}{}{}{}{}",
            a.serial,
            a.atom_type,
            field(a.position[0], 10, "x")?,
            field(a.position[1], 9, "y")?,
            field(a.position[2], 9, "z")?,
            field(a.charge, 11, "charge")?,
        );
    }
    for b in &record.bonds {
        if b.serial == 0 || b.atoms[0] == b.atoms[1] || !b.atoms.iter().all(|a| serials.contains(a))
        {
            return Err(error(
                0,
                format!("bond {}: must join two different known atoms", b.serial),
            ));
        }
        let _ = writeln!(
            out,
            "{:5} {:5} {:5}  {}",
            b.serial,
            b.atoms[0],
            b.atoms[1],
            b.kind.keyword()
        );
    }
    Ok(out)
}
