//! PCModel typed atom and connectivity records.
use serde::{Deserialize, Serialize};
use std::collections::HashSet;

#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct PcmodelBond {
    pub atom: u32,
    pub order: u32,
}
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct PcmodelAtom {
    /// PCModel atom type code, not an atomic number.
    pub atom_type: u32,
    pub position: [f64; 3],
    /// One-based bond targets, retained in input order.
    pub bonds: Vec<PcmodelBond>,
    pub partial_charge: f64,
}
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct PcmodelRecord {
    pub title: String,
    pub atoms: Vec<PcmodelAtom>,
}
fn err(s: &str) -> String {
    format!("PCModel: {s}")
}
impl PcmodelRecord {
    fn validate(&self) -> Result<(), String> {
        if self.title.len() > 4096 || self.title.contains(['\n', '\r', '\0']) {
            return Err(err("invalid title"));
        }
        if self.atoms.is_empty() || self.atoms.len() > 100_000 {
            return Err(err("invalid atom count"));
        }
        let mut total = 0usize;
        for (i, atom) in self.atoms.iter().enumerate() {
            if atom.atom_type == 0
                || !atom.partial_charge.is_finite()
                || atom.position.iter().any(|v| !v.is_finite())
            {
                return Err(err("invalid atom type, coordinate or charge"));
            }
            total = total
                .checked_add(atom.bonds.len())
                .ok_or_else(|| err("bond count overflow"))?;
            if total > 1_000_000 {
                return Err(err("bond limit exceeded"));
            }
            let mut seen = HashSet::new();
            for b in &atom.bonds {
                if b.atom == 0
                    || b.atom as usize > self.atoms.len()
                    || b.atom as usize == i + 1
                    || b.order == 0
                    || !seen.insert(b.atom)
                {
                    return Err(err("invalid or repeated bond"));
                }
            }
        }
        Ok(())
    }
}
fn int<T: std::str::FromStr>(s: &str) -> Result<T, String> {
    s.parse().map_err(|_| err("invalid integer"))
}
fn float(s: &str) -> Result<f64, String> {
    s.replace(['d', 'D'], "E")
        .parse()
        .map_err(|_| err("invalid number"))
}
fn pair(s: &str) -> Result<(u32, u32), String> {
    let (a, b) = s.split_once(',').ok_or_else(|| err("invalid pair"))?;
    Ok((int(a)?, int(b)?))
}
fn header_count(line: &str, key: &str) -> Result<usize, String> {
    let f: Vec<_> = line.split_whitespace().collect();
    if f.len() != 2 || f[0] != key {
        return Err(err("unexpected header"));
    }
    int(f[1])
}
/// Read one bounded PCModel ATOMTYPES 1 record with explicit partial charges.
pub fn parse_pcmodel(text: &str) -> Result<PcmodelRecord, String> {
    if text.len() > 16 * 1024 * 1024 {
        return Err(err("input byte limit exceeded"));
    }
    let mut lines = text.lines();
    let header = lines.next().ok_or_else(|| err("missing PCM header"))?;
    let title = if header == "{PCM" {
        ""
    } else {
        header
            .strip_prefix("{PCM ")
            .ok_or_else(|| err("invalid PCM header"))?
    }
    .to_owned();
    let count = header_count(lines.next().ok_or_else(|| err("missing NA"))?, "NA")?;
    if count == 0 || count > 100_000 {
        return Err(err("atom count out of range"));
    }
    if header_count(
        lines.next().ok_or_else(|| err("missing ATOMTYPES"))?,
        "ATOMTYPES",
    )? != 1
    {
        return Err(err("unsupported atom type scheme"));
    }
    let mut atoms = Vec::with_capacity(count);
    let mut total = 0usize;
    for i in 0..count {
        let row = lines.next().ok_or_else(|| err("truncated atom list"))?;
        let fields: Vec<_> = row.split_whitespace().collect();
        if fields.len() < 4 || fields[0] != "AT" {
            return Err(err("invalid AT row"));
        }
        let (head, xyz) = fields[1]
            .split_once(':')
            .ok_or_else(|| err("missing coordinate separator"))?;
        let (id, atom_type) = pair(head)?;
        if id as usize != i + 1 {
            return Err(err("atom IDs must be sequential"));
        }
        let xyz: Vec<_> = xyz.split(',').collect();
        if xyz.len() != 3 {
            return Err(err("expected three coordinates"));
        }
        let position = [float(xyz[0])?, float(xyz[1])?, float(xyz[2])?];
        let mut idx = 2;
        let mut bonds = Vec::new();
        if fields[idx] == "B" {
            idx += 1;
            while idx < fields.len() && fields[idx] != "C" {
                let (atom, order) = pair(fields[idx])?;
                bonds.push(PcmodelBond { atom, order });
                total += 1;
                if total > 1_000_000 {
                    return Err(err("bond limit exceeded"));
                }
                idx += 1;
            }
            if bonds.is_empty() {
                return Err(err("empty bond list"));
            }
        }
        if idx + 2 != fields.len() || fields[idx] != "C" {
            return Err(err("unsupported atom fields or missing charge"));
        }
        atoms.push(PcmodelAtom {
            atom_type,
            position,
            bonds,
            partial_charge: float(fields[idx + 1])?,
        });
    }
    if lines.next().map(str::trim) != Some("}") || lines.any(|s| !s.trim().is_empty()) {
        return Err(err("missing closing brace or unsupported trailing content"));
    }
    let doc = PcmodelRecord { title, atoms };
    doc.validate()?;
    Ok(doc)
}
/// Write an ATOMTYPES 1 PCModel record without interpreting atom type codes.
pub fn write_pcmodel(doc: &PcmodelRecord) -> Result<String, String> {
    doc.validate()?;
    let mut out = format!("{{PCM {}\nNA {}\nATOMTYPES 1\n", doc.title, doc.atoms.len());
    for (i, a) in doc.atoms.iter().enumerate() {
        out.push_str(&format!(
            "AT {},{}:{:.17e},{:.17e},{:.17e}",
            i + 1,
            a.atom_type,
            a.position[0],
            a.position[1],
            a.position[2]
        ));
        if !a.bonds.is_empty() {
            out.push_str(" B");
            for b in &a.bonds {
                out.push_str(&format!(" {},{}", b.atom, b.order));
            }
        }
        out.push_str(&format!(" C {:.17e}\n", a.partial_charge));
    }
    out.push_str("}\n");
    if out.len() > 16 * 1024 * 1024 {
        return Err(err("output byte limit exceeded"));
    }
    Ok(out)
}
