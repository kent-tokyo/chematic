//! CSSR reader.

use std::collections::HashSet;

use super::{CssrAtom, CssrCoordinates, CssrError, CssrLimits, CssrRecord, error};

/// Read a CSSR file with default limits.
pub fn parse_cssr(input: &str) -> Result<CssrRecord, CssrError> {
    parse_cssr_with_limits(input, &CssrLimits::default())
}

fn number(token: &str, line: usize) -> Result<f64, CssrError> {
    match token.parse::<f64>() {
        Ok(v) if v.is_finite() => Ok(v),
        _ => Err(error(line, format!("invalid number '{token}'"))),
    }
}

/// The last three numbers of a line (`… A,B,C = 1 2 3`).
fn last_three(line: &str, n: usize) -> Result<[f64; 3], CssrError> {
    let tokens: Vec<&str> = line.split_whitespace().collect();
    if tokens.len() < 3 {
        return Err(error(n, "expected three cell lengths"));
    }
    let t = &tokens[tokens.len() - 3..];
    Ok([number(t[0], n)?, number(t[1], n)?, number(t[2], n)?])
}

/// `ALPHA,BETA,GAMMA = 90 90 90    SPGR =  1 P 1   OPT = 1`.
fn angles_and_space_group(line: &str, n: usize) -> Result<([f64; 3], Option<String>), CssrError> {
    let (head, spgr) = match line.split_once("SPGR =") {
        Some((head, tail)) => (head, Some(tail)),
        None => (line, None),
    };
    let head = head.rsplit('=').next().unwrap_or(head);
    let tokens: Vec<&str> = head.split_whitespace().collect();
    if tokens.len() != 3 {
        return Err(error(n, "expected three cell angles"));
    }
    let angles = [
        number(tokens[0], n)?,
        number(tokens[1], n)?,
        number(tokens[2], n)?,
    ];
    let space_group = spgr.map(|t| t.split("OPT").next().unwrap_or("").trim().to_string());
    Ok((angles, space_group.filter(|s| !s.is_empty())))
}

/// Read a CSSR file: four header lines, then (after any blank lines) one
/// line per atom: serial, label, three coordinates, then optionally up to
/// eight integer neighbor serials and a charge (later fields, such as Open
/// Babel's group number, are ignored). Neighbors must name atoms of the
/// file. Errors carry the 1-based line.
pub fn parse_cssr_with_limits(input: &str, limits: &CssrLimits) -> Result<CssrRecord, CssrError> {
    if input.len() > limits.max_input_bytes {
        return Err(error(0, "input byte limit exceeded"));
    }
    let lines: Vec<&str> = input.lines().collect();
    if lines.len() < 4 {
        return Err(error(lines.len(), "expected four header lines"));
    }
    let cell_lengths = last_three(lines[0], 1)?;
    let (cell_angles, space_group) = angles_and_space_group(lines[1], 2)?;
    let mut head = lines[2].split_whitespace();
    let count = head
        .next()
        .and_then(|t| t.parse::<usize>().ok())
        .ok_or_else(|| error(3, "expected the atom count"))?;
    let coordinates = match head.next().unwrap_or("0") {
        "0" => CssrCoordinates::Fractional,
        "1" => CssrCoordinates::Cartesian,
        other => return Err(error(3, format!("coordinate flag '{other}' is not 0 or 1"))),
    };
    let title = head.collect::<Vec<_>>().join(" ");
    if count > limits.max_atoms {
        return Err(error(3, "atom limit exceeded"));
    }
    let mut atoms = Vec::with_capacity(count);
    let mut index = 4;
    while atoms.len() < count {
        let text = lines.get(index).ok_or_else(|| {
            error(
                index,
                format!("expected {count} atoms, found {}", atoms.len()),
            )
        })?;
        index += 1;
        if text.trim().is_empty() {
            continue;
        }
        atoms.push(atom(text, index)?);
    }
    let serials: HashSet<u32> = atoms.iter().map(|a| a.serial).collect();
    if serials.len() != atoms.len() {
        return Err(error(0, "atom serials are not unique"));
    }
    for a in &atoms {
        if let Some(n) = a.neighbors.iter().find(|n| !serials.contains(n)) {
            return Err(error(
                0,
                format!("atom {} lists unknown neighbor {n}", a.serial),
            ));
        }
    }
    Ok(CssrRecord {
        cell_lengths,
        cell_angles,
        space_group,
        title,
        title2: lines[3].trim().to_string(),
        coordinates,
        atoms,
    })
}

fn atom(text: &str, n: usize) -> Result<CssrAtom, CssrError> {
    let mut tokens: Vec<&str> = text.split_whitespace().collect();
    // Open Babel writes `%4d%-4s`, so `   1Cl1` is serial 1, label Cl1.
    if let Some(first) = tokens.first().copied() {
        let digits = first.bytes().take_while(u8::is_ascii_digit).count();
        if digits > 0 && digits < first.len() && first.as_bytes()[digits].is_ascii_alphabetic() {
            tokens.splice(0..1, [&first[..digits], &first[digits..]]);
        }
    }
    if tokens.len() < 5 {
        return Err(error(n, "expected 'serial label x y z'"));
    }
    let serial = tokens[0]
        .parse::<u32>()
        .ok()
        .filter(|&s| s > 0)
        .ok_or_else(|| error(n, format!("invalid serial '{}'", tokens[0])))?;
    let position = [
        number(tokens[2], n)?,
        number(tokens[3], n)?,
        number(tokens[4], n)?,
    ];
    let rest = &tokens[5..];
    let links = rest
        .iter()
        .take(8)
        .take_while(|t| t.parse::<u32>().is_ok())
        .count();
    let neighbors: Vec<u32> = rest[..links]
        .iter()
        .filter_map(|t| t.parse::<u32>().ok())
        .filter(|&v| v != 0)
        .collect();
    let charge = match rest.get(links) {
        Some(t) => Some(number(t, n)?),
        None => None,
    };
    Ok(CssrAtom {
        serial,
        label: tokens[1].to_string(),
        position,
        neighbors,
        charge,
    })
}
