//! CAR reader.

use super::{
    BiosymCarAtom, BiosymCarCell, BiosymCarError, BiosymCarLimits, BiosymCarRecord, error,
};

/// Read a CAR file with default limits.
pub fn parse_biosym_car(input: &str) -> Result<BiosymCarRecord, BiosymCarError> {
    parse_biosym_car_with_limits(input, &BiosymCarLimits::default())
}

fn number(token: &str, line: usize) -> Result<f64, BiosymCarError> {
    match token.parse::<f64>() {
        Ok(v) if v.is_finite() => Ok(v),
        _ => Err(error(line, format!("invalid number '{token}'"))),
    }
}

/// `PBC a b c alpha beta gamma [(group)]`.
fn cell(text: &str, line: usize) -> Result<BiosymCarCell, BiosymCarError> {
    let rest = text
        .strip_prefix("PBC")
        .filter(|r| r.starts_with([' ', '\t']))
        .ok_or_else(|| error(line, "expected the 'PBC a b c alpha beta gamma' cell line"))?;
    let (numbers, group) = match rest.split_once('(') {
        Some((n, g)) => {
            let g = g
                .trim_end()
                .strip_suffix(')')
                .ok_or_else(|| error(line, "unclosed space group parenthesis"))?;
            (n, Some(g.to_string()))
        }
        None => (rest, None),
    };
    let v = numbers
        .split_whitespace()
        .map(|t| number(t, line))
        .collect::<Result<Vec<_>, _>>()?;
    if v.len() != 6 {
        return Err(error(line, "expected six cell numbers"));
    }
    Ok(BiosymCarCell {
        lengths: [v[0], v[1], v[2]],
        angles: [v[3], v[4], v[5]],
        space_group: group,
    })
}

fn atom(text: &str, line: usize) -> Result<BiosymCarAtom, BiosymCarError> {
    let t: Vec<&str> = text.split_whitespace().collect();
    if t.len() != 9 {
        return Err(error(
            line,
            "expected 'name x y z residue number type element charge'",
        ));
    }
    Ok(BiosymCarAtom {
        name: t[0].to_string(),
        position: [
            number(t[1], line)?,
            number(t[2], line)?,
            number(t[3], line)?,
        ],
        residue_name: t[4].to_string(),
        residue_number: t[5].to_string(),
        potential_type: t[6].to_string(),
        element: t[7].to_string(),
        charge: number(t[8], line)?,
    })
}

/// Read a CAR file: `!BIOSYM archive`, `PBC=`, the title, an optional
/// `!DATE` line, the `PBC` cell line when `PBC=` is not `OFF`, then atom
/// lines with `end` after each molecule and a final `end`. Missing `end`
/// lines at the end of the file are accepted; anything after the final
/// `end` (such as a second frame of an `.arc` trajectory) is refused.
/// Errors carry the 1-based line.
pub fn parse_biosym_car_with_limits(
    input: &str,
    limits: &BiosymCarLimits,
) -> Result<BiosymCarRecord, BiosymCarError> {
    if input.len() > limits.max_input_bytes {
        return Err(error(0, "input byte limit exceeded"));
    }
    let lines: Vec<&str> = input.lines().map(str::trim_end).collect();
    let line = |k: usize| lines.get(k).copied().unwrap_or("");
    let archive = line(0)
        .strip_prefix("!BIOSYM archive")
        .ok_or_else(|| error(1, "expected '!BIOSYM archive'"))?
        .trim()
        .to_string();
    let pbc = line(1)
        .strip_prefix("PBC=")
        .ok_or_else(|| error(2, "expected 'PBC=ON', 'PBC=OFF' or 'PBC=2D'"))?
        .trim()
        .to_string();
    if lines.len() < 3 {
        return Err(error(lines.len(), "unexpected end of file"));
    }
    let title = line(2).to_string();
    let mut k = 3;
    let date = line(k).strip_prefix("!DATE").map(|d| {
        k += 1;
        d.to_string()
    });
    let cell = if pbc == "OFF" {
        None
    } else {
        k += 1;
        Some(cell(line(k - 1), k)?)
    };
    let mut molecules = Vec::new();
    let mut current = Vec::new();
    let mut atoms = 0usize;
    let mut finished = false;
    for (k, text) in lines.iter().enumerate().skip(k) {
        let n = k + 1;
        if text.trim().is_empty() {
            continue;
        }
        if finished {
            return Err(error(n, "text after the final 'end'"));
        }
        if text.trim() == "end" {
            if current.is_empty() {
                finished = true;
            } else {
                molecules.push(std::mem::take(&mut current));
            }
            continue;
        }
        atoms += 1;
        if atoms > limits.max_atoms {
            return Err(error(n, "atom limit exceeded"));
        }
        current.push(atom(text, n)?);
    }
    if !current.is_empty() {
        molecules.push(current);
    }
    Ok(BiosymCarRecord {
        archive,
        pbc,
        title,
        date,
        cell,
        molecules,
    })
}
