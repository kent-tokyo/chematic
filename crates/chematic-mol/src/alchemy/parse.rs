//! Alchemy reader.

use std::collections::HashSet;

use super::{
    AlchemyAtom, AlchemyBond, AlchemyBondKind, AlchemyError, AlchemyLimits, AlchemyRecord, error,
};

/// Read an Alchemy file with default limits.
pub fn parse_alchemy(input: &str) -> Result<AlchemyRecord, AlchemyError> {
    parse_alchemy_with_limits(input, &AlchemyLimits::default())
}

fn number(token: &str, line: usize) -> Result<f64, AlchemyError> {
    match token.parse::<f64>() {
        Ok(v) if v.is_finite() => Ok(v),
        _ => Err(error(line, format!("invalid number '{token}'"))),
    }
}

fn serial(token: &str, line: usize) -> Result<u32, AlchemyError> {
    token
        .parse::<u32>()
        .ok()
        .filter(|&v| v > 0)
        .ok_or_else(|| error(line, format!("invalid serial '{token}'")))
}

/// `   15 ATOMS,    15 BONDS,     0 CHARGES[rest]`.
fn header(line: &str) -> Result<(usize, usize, u32, String), AlchemyError> {
    let bad = || error(1, "expected 'n ATOMS, m BONDS, k CHARGES'");
    let (atoms, rest) = line.split_once("ATOMS").ok_or_else(bad)?;
    let (bonds, rest) = rest.split_once("BONDS").ok_or_else(bad)?;
    let (charges, rest) = rest.split_once("CHARGES").ok_or_else(bad)?;
    let count = |t: &str| {
        t.trim()
            .trim_start_matches(',')
            .trim()
            .parse::<usize>()
            .map_err(|_| bad())
    };
    let charges = u32::try_from(count(charges)?).map_err(|_| bad())?;
    Ok((count(atoms)?, count(bonds)?, charges, rest.to_string()))
}

/// Read an Alchemy file: the counts header, one `serial type x y z charge`
/// line per atom, then one `serial atom atom KIND` line per bond. Bonds
/// must join two different atoms of the file. Errors carry the 1-based
/// line.
pub fn parse_alchemy_with_limits(
    input: &str,
    limits: &AlchemyLimits,
) -> Result<AlchemyRecord, AlchemyError> {
    if input.len() > limits.max_input_bytes {
        return Err(error(0, "input byte limit exceeded"));
    }
    let lines: Vec<&str> = input.lines().collect();
    let (n_atoms, n_bonds, charges, header_rest) = header(lines.first().copied().unwrap_or(""))?;
    if n_atoms > limits.max_atoms || n_bonds > limits.max_bonds {
        return Err(error(1, "atom or bond limit exceeded"));
    }
    let row = |k: usize| -> Result<(usize, Vec<&str>), AlchemyError> {
        let text = lines
            .get(k)
            .ok_or_else(|| error(lines.len(), "unexpected end of file"))?;
        Ok((k + 1, text.split_whitespace().collect()))
    };
    let mut atoms = Vec::with_capacity(n_atoms);
    for k in 1..=n_atoms {
        let (n, t) = row(k)?;
        if t.len() != 6 {
            return Err(error(n, "expected 'serial type x y z charge'"));
        }
        atoms.push(AlchemyAtom {
            serial: serial(t[0], n)?,
            atom_type: t[1].to_string(),
            position: [number(t[2], n)?, number(t[3], n)?, number(t[4], n)?],
            charge: number(t[5], n)?,
        });
    }
    let serials: HashSet<u32> = atoms.iter().map(|a| a.serial).collect();
    if serials.len() != atoms.len() {
        return Err(error(0, "atom serials are not unique"));
    }
    let mut bonds = Vec::with_capacity(n_bonds);
    for k in n_atoms + 1..=n_atoms + n_bonds {
        let (n, t) = row(k)?;
        if t.len() != 4 {
            return Err(error(n, "expected 'serial atom atom KIND'"));
        }
        let pair = [serial(t[1], n)?, serial(t[2], n)?];
        if pair[0] == pair[1] || !pair.iter().all(|a| serials.contains(a)) {
            return Err(error(n, "bond must join two different atoms of the file"));
        }
        let kind = match t[3] {
            "SINGLE" => AlchemyBondKind::Single,
            "DOUBLE" => AlchemyBondKind::Double,
            "TRIPLE" => AlchemyBondKind::Triple,
            "AROMATIC" => AlchemyBondKind::Aromatic,
            other => return Err(error(n, format!("unknown bond kind '{other}'"))),
        };
        bonds.push(AlchemyBond {
            serial: serial(t[0], n)?,
            atoms: pair,
            kind,
        });
    }
    Ok(AlchemyRecord {
        charges,
        header_rest,
        atoms,
        bonds,
    })
}
