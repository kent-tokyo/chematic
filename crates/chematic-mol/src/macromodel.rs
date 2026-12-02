//! MacroModel atom-type, connectivity and coordinate records.
use serde::{Deserialize, Serialize};

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct MacroModelConnection {
    pub atom: u32,
    pub order: i32,
}
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct MacroModelAtom {
    /// MacroModel force-field atom type; not an atomic number.
    pub atom_type: i32,
    /// Six one-based neighbor/order slots; 0/0 denotes an empty slot.
    pub connections: [MacroModelConnection; 6],
    pub position: [f64; 3],
    /// Two integer columns following the coordinates, retained without interpretation.
    pub extra: [i32; 2],
    pub partial_charge: f64,
}
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct MacroModelRecord {
    /// Text after the atom count on the header line.
    pub header_rest: String,
    pub atoms: Vec<MacroModelAtom>,
}
fn err(s: &str) -> String {
    format!("MacroModel: {s}")
}
impl MacroModelRecord {
    fn validate(&self) -> Result<(), String> {
        if (!self.header_rest.is_empty() && !self.header_rest.as_bytes()[0].is_ascii_whitespace())
            || self.header_rest.len() > 4096
            || self.header_rest.contains(['\r', '\n', '\0'])
        {
            return Err(err("invalid header"));
        }
        if self.atoms.is_empty() || self.atoms.len() > 99_999 {
            return Err(err("invalid atom count"));
        }
        for (index, atom) in self.atoms.iter().enumerate() {
            if atom.atom_type <= 0
                || !atom.partial_charge.is_finite()
                || atom.position.iter().any(|v| !v.is_finite())
            {
                return Err(err("invalid atom type, coordinate or charge"));
            }
            let mut seen = std::collections::HashSet::new();
            for c in &atom.connections {
                if c.atom == 0 {
                    if c.order != 0 {
                        return Err(err("empty connection has nonzero order"));
                    }
                } else if c.atom as usize > self.atoms.len()
                    || c.atom as usize == index + 1
                    || c.order <= 0
                    || !seen.insert(c.atom)
                {
                    return Err(err("invalid or duplicate connection"));
                }
            }
        }
        Ok(())
    }
}
fn float(s: &str) -> Result<f64, String> {
    s.replace(['d', 'D'], "E")
        .parse()
        .map_err(|_| err("invalid number"))
}
fn integer<T: std::str::FromStr>(s: &str) -> Result<T, String> {
    s.parse().map_err(|_| err("invalid integer"))
}
/// Read one bounded MacroModel record with six connection slots per atom.
pub fn parse_macromodel(input: &str) -> Result<MacroModelRecord, String> {
    if input.len() > 16 * 1024 * 1024 {
        return Err(err("input byte limit exceeded"));
    }
    let mut lines = input.lines();
    let header = lines.next().ok_or_else(|| err("missing header"))?;
    let offset = header
        .find(|c: char| !c.is_ascii_whitespace())
        .ok_or_else(|| err("missing atom count"))?;
    let after = &header[offset..];
    let end = after
        .find(|c: char| c.is_ascii_whitespace())
        .unwrap_or(after.len());
    let count: usize = integer(&after[..end])?;
    if count == 0 || count > 99_999 {
        return Err(err("atom count out of range"));
    }
    let header_rest = after[end..].to_owned();
    let mut atoms = Vec::with_capacity(count);
    for _ in 0..count {
        let fields: Vec<_> = lines
            .next()
            .ok_or_else(|| err("truncated atom list"))?
            .split_whitespace()
            .collect();
        if fields.len() != 19 {
            return Err(err("unsupported atom row"));
        }
        let mut connections = [MacroModelConnection { atom: 0, order: 0 }; 6];
        for (i, c) in connections.iter_mut().enumerate() {
            c.atom = integer(fields[1 + i * 2])?;
            c.order = integer(fields[2 + i * 2])?;
        }
        atoms.push(MacroModelAtom {
            atom_type: integer(fields[0])?,
            connections,
            position: [float(fields[13])?, float(fields[14])?, float(fields[15])?],
            extra: [integer(fields[16])?, integer(fields[17])?],
            partial_charge: float(fields[18])?,
        });
    }
    if lines.any(|s| !s.trim().is_empty()) {
        return Err(err("unsupported trailing content or multiple records"));
    }
    let doc = MacroModelRecord { header_rest, atoms };
    doc.validate()?;
    Ok(doc)
}
/// Write a MacroModel record, preserving types, slots and partial charges.
pub fn write_macromodel(doc: &MacroModelRecord) -> Result<String, String> {
    doc.validate()?;
    let mut out = format!("{:>6}{}\n", doc.atoms.len(), doc.header_rest);
    for a in &doc.atoms {
        if a.atom_type.to_string().len() > 4
            || a.extra.iter().any(|n| n.to_string().len() > 5)
            || a.connections.iter().any(|c| c.order.to_string().len() > 1)
        {
            return Err(err("integer exceeds fixed column width"));
        }
        let format_exact = |value: f64, digits: usize, width: usize| -> Result<String, String> {
            let text = format!("{value:.digits$}");
            if text.len() > width || text.parse::<f64>().ok() != Some(value) {
                return Err(err(
                    "value cannot be represented without loss in fixed columns",
                ));
            }
            Ok(format!("{text:>width$}"))
        };
        let x = format_exact(a.position[0], 6, 11)?;
        let y = format_exact(a.position[1], 6, 11)?;
        let z = format_exact(a.position[2], 6, 11)?;
        let charge = format_exact(a.partial_charge, 5, 8)?;
        out.push_str(&format!("{:>4}", a.atom_type));
        for c in &a.connections {
            out.push_str(&format!(" {:>5} {}", c.atom, c.order));
        }
        out.push_str(&format!(
            " {x} {y} {z} {:>5} {:>5} {charge} \n",
            a.extra[0], a.extra[1]
        ));
    }
    if out.len() > 16 * 1024 * 1024 {
        return Err(err("output byte limit exceeded"));
    }
    Ok(out)
}
