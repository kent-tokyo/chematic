//! CSSR writer (CCDC column layout).

use std::collections::HashSet;
use std::fmt::Write as _;

use super::{CssrCoordinates, CssrError, CssrRecord, error};
use crate::exact_decimal::exact_decimal;

fn exact(value: f64, min: usize, what: &str) -> Result<String, CssrError> {
    exact_decimal(value, min)
        .ok_or_else(|| error(0, format!("{what} {value} has no exact decimal text")))
}

/// Right-aligned in `width`, or after one space when wider.
fn field(text: String, width: usize) -> String {
    if text.len() < width {
        format!("{text:>width$}")
    } else {
        format!(" {text}")
    }
}

fn one_line(text: &str, what: &str) -> Result<(), CssrError> {
    if text.contains(['\n', '\r']) {
        return Err(error(0, format!("{what} contains a line break")));
    }
    Ok(())
}

/// Write a record in the CCDC layout (`F8.3` cell, `F9.5` coordinates,
/// `8I4` neighbors, `F7.3` charge), widening a field when a value needs
/// more decimals so that reading the file gives the same numbers back.
/// Refuses labels with whitespace, more than eight or unknown neighbors,
/// duplicate serials and non-finite numbers.
pub fn write_cssr(record: &CssrRecord) -> Result<String, CssrError> {
    validate(record)?;
    let mut out = String::new();
    let lengths: Vec<String> = record
        .cell_lengths
        .iter()
        .map(|&v| exact(v, 3, "cell length").map(|t| field(t, 8)))
        .collect::<Result<_, _>>()?;
    let angles: Vec<String> = record
        .cell_angles
        .iter()
        .map(|&v| exact(v, 3, "cell angle").map(|t| field(t, 8)))
        .collect::<Result<_, _>>()?;
    let _ = writeln!(out, "{:38}{}", "", lengths.concat());
    let _ = write!(out, "{:21}{}", "", angles.concat());
    if let Some(sg) = &record.space_group {
        let _ = write!(out, "    SPGR = {sg}");
    }
    out.push('\n');
    let flag = match record.coordinates {
        CssrCoordinates::Fractional => 0,
        CssrCoordinates::Cartesian => 1,
    };
    let _ = writeln!(out, "{:4}{:4} {}", record.atoms.len(), flag, record.title);
    let _ = writeln!(out, "{}", record.title2);
    for atom in &record.atoms {
        let _ = write!(out, "{:4} {:<4}  ", atom.serial, atom.label);
        // `{:4}` widens a 5-digit serial; the space after it keeps it apart.
        for &v in &atom.position {
            let _ = write!(out, "{:>9} ", exact(v, 5, "coordinate")?);
        }
        for k in 0..8 {
            let n = atom.neighbors.get(k).copied().unwrap_or(0);
            out.push_str(&field(n.to_string(), 4));
        }
        if let Some(q) = atom.charge {
            let _ = write!(out, " {:>7}", exact(q, 3, "charge")?);
        }
        out.push('\n');
    }
    Ok(out)
}

fn validate(record: &CssrRecord) -> Result<(), CssrError> {
    one_line(&record.title, "title")?;
    one_line(&record.title2, "title2")?;
    if let Some(sg) = &record.space_group {
        one_line(sg, "space group")?;
        if sg.trim().is_empty() || sg.contains("OPT") {
            return Err(error(0, "space group text is empty or contains OPT"));
        }
    }
    let serials: HashSet<u32> = record.atoms.iter().map(|a| a.serial).collect();
    if serials.len() != record.atoms.len() || serials.contains(&0) {
        return Err(error(0, "atom serials must be unique and positive"));
    }
    for atom in &record.atoms {
        if atom.label.is_empty() || !atom.label.bytes().all(|b| b.is_ascii_graphic()) {
            return Err(error(
                0,
                format!(
                    "atom {}: label must be printable ASCII without spaces",
                    atom.serial
                ),
            ));
        }
        if atom.neighbors.len() > 8 || atom.neighbors.iter().any(|n| !serials.contains(n)) {
            return Err(error(
                0,
                format!("atom {}: more than eight or unknown neighbors", atom.serial),
            ));
        }
    }
    Ok(())
}
