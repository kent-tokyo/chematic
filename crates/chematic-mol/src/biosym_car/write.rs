//! CAR writer (Materials Studio column layout).

use std::fmt::Write as _;

use super::{BiosymCarError, BiosymCarRecord, error};
use crate::exact_decimal::exact_decimal;

fn decimal(value: f64, min: usize, what: &str) -> Result<String, BiosymCarError> {
    exact_decimal(value, min).ok_or_else(|| error(0, format!("{what} {value} is not finite")))
}

fn token(text: &str, what: &str) -> Result<(), BiosymCarError> {
    if text.is_empty() || !text.bytes().all(|b| b.is_ascii_graphic()) {
        return Err(error(
            0,
            format!("{what} '{text}' must be printable ASCII without spaces"),
        ));
    }
    if text == "end" {
        return Err(error(0, format!("{what} cannot be 'end'")));
    }
    Ok(())
}

fn one_line(text: &str, what: &str) -> Result<(), BiosymCarError> {
    if text.contains(['\n', '\r']) {
        return Err(error(0, format!("{what} contains a line break")));
    }
    Ok(())
}

/// Write a record in the Materials Studio layout: the four header lines,
/// `PBC%10.4f…%10.4f (group)` when there is a cell, atoms as
/// `%-5s %14.9f %14.9f %14.9f %-4s %-6s %-7s %-2s %6.3f` (more decimals
/// where a value needs them to read back unchanged), `end` after each
/// molecule and a final `end`. Refuses fields with whitespace, a cell on a
/// `PBC=OFF` record (or none on a periodic one), empty molecules and
/// non-finite numbers.
pub fn write_biosym_car(record: &BiosymCarRecord) -> Result<String, BiosymCarError> {
    one_line(&record.archive, "archive")?;
    one_line(&record.title, "title")?;
    one_line(record.date.as_deref().unwrap_or(""), "date")?;
    token(&record.pbc, "PBC")?;
    if (record.pbc == "OFF") != record.cell.is_none() {
        return Err(error(0, "a cell is needed exactly when PBC is not OFF"));
    }
    let mut out = String::new();
    let _ = writeln!(out, "!BIOSYM archive {}", record.archive);
    let _ = writeln!(out, "PBC={}", record.pbc);
    let _ = writeln!(out, "{}", record.title);
    if let Some(date) = &record.date {
        let _ = writeln!(out, "!DATE{date}");
    }
    if let Some(cell) = &record.cell {
        out.push_str("PBC");
        for v in cell.lengths.iter().chain(&cell.angles) {
            let _ = write!(out, "{:>10}", format!(" {}", decimal(*v, 4, "cell value")?));
        }
        if let Some(group) = &cell.space_group {
            if group.contains(['(', ')', '\n', '\r']) {
                return Err(error(0, "space group contains a parenthesis or line break"));
            }
            let _ = write!(out, " ({group})");
        }
        out.push('\n');
    }
    for molecule in &record.molecules {
        if molecule.is_empty() {
            return Err(error(0, "a molecule has no atoms"));
        }
        for a in molecule {
            token(&a.name, "atom name")?;
            token(&a.residue_name, "residue name")?;
            token(&a.residue_number, "residue number")?;
            token(&a.potential_type, "potential type")?;
            token(&a.element, "element")?;
            let p = a
                .position
                .iter()
                .map(|v| decimal(*v, 9, "coordinate"))
                .collect::<Result<Vec<_>, _>>()?;
            let _ = writeln!(
                out,
                "{:<5} {:>14} {:>14} {:>14} {:<4} {:<6} {:<7} {:<2} {:>6}",
                a.name,
                p[0],
                p[1],
                p[2],
                a.residue_name,
                a.residue_number,
                a.potential_type,
                a.element,
                decimal(a.charge, 3, "charge")?,
            );
        }
        out.push_str("end\n");
    }
    out.push_str("end\n");
    Ok(out)
}
