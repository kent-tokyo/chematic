//! Chem3D Cartesian reader.

use std::collections::HashSet;

use super::{Chem3dAtom, Chem3dError, Chem3dLimits, Chem3dRecord, error};

/// Read a Chem3D Cartesian file with default limits.
pub fn parse_chem3d(input: &str) -> Result<Chem3dRecord, Chem3dError> {
    parse_chem3d_with_limits(input, &Chem3dLimits::default())
}

fn number(token: &str, line: usize) -> Result<f64, Chem3dError> {
    match token.parse::<f64>() {
        Ok(v) if v.is_finite() => Ok(v),
        _ => Err(error(line, format!("invalid number '{token}'"))),
    }
}

fn integer<T: std::str::FromStr>(token: &str, line: usize, what: &str) -> Result<T, Chem3dError> {
    token
        .parse::<T>()
        .map_err(|_| error(line, format!("invalid {what} '{token}'")))
}

/// Read a Chem3D Cartesian file (`c3d1` or `c3d2`): the atom count (text
/// after it is kept), then one `symbol serial x y z [type neighbors…]`
/// line per atom. Blank lines after the atoms are ignored. Serials must be
/// unique and positive, and neighbors must be atoms of the file. Errors
/// carry the 1-based line.
pub fn parse_chem3d_with_limits(
    input: &str,
    limits: &Chem3dLimits,
) -> Result<Chem3dRecord, Chem3dError> {
    if input.len() > limits.max_input_bytes {
        return Err(error(0, "input byte limit exceeded"));
    }
    let lines: Vec<&str> = input.lines().collect();
    let first = lines.first().copied().unwrap_or("").trim_start();
    let end = first
        .find(|c: char| !c.is_ascii_digit())
        .unwrap_or(first.len());
    let count: usize = first[..end]
        .parse()
        .map_err(|_| error(1, "expected the atom count"))?;
    if count > limits.max_atoms {
        return Err(error(1, "atom limit exceeded"));
    }
    let header_rest = first[end..].trim_end_matches('\r').to_string();
    let mut atoms = Vec::with_capacity(count);
    for k in 1..=count {
        let n = k + 1;
        let text = lines
            .get(k)
            .ok_or_else(|| error(lines.len(), "unexpected end of file"))?;
        let t: Vec<&str> = text.split_whitespace().collect();
        if t.len() < 5 {
            return Err(error(n, "expected 'symbol serial x y z type neighbors'"));
        }
        let serial: u32 = integer(t[1], n, "serial")?;
        if serial == 0 {
            return Err(error(n, "invalid serial '0'"));
        }
        let neighbors = t
            .get(6..)
            .unwrap_or_default()
            .iter()
            .map(|s| integer::<u32>(s, n, "neighbor"))
            .filter(|r| !matches!(r, Ok(0)))
            .collect::<Result<Vec<_>, _>>()?;
        atoms.push(Chem3dAtom {
            symbol: t[0].to_string(),
            serial,
            position: [number(t[2], n)?, number(t[3], n)?, number(t[4], n)?],
            atom_type: t.get(5).map(|s| integer(s, n, "atom type")).transpose()?,
            neighbors,
        });
    }
    if let Some(k) = (count + 1..lines.len()).find(|&k| !lines[k].trim().is_empty()) {
        return Err(error(k + 1, "text after the atoms"));
    }
    let serials: HashSet<u32> = atoms.iter().map(|a| a.serial).collect();
    if serials.len() != atoms.len() {
        return Err(error(0, "atom serials are not unique"));
    }
    for (k, a) in atoms.iter().enumerate() {
        if let Some(n) = a.neighbors.iter().find(|n| !serials.contains(n)) {
            return Err(error(
                k + 2,
                format!("neighbor {n} is not an atom of the file"),
            ));
        }
    }
    Ok(Chem3dRecord { header_rest, atoms })
}
