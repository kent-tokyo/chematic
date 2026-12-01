//! Ball and Stick atom coordinates and neighbor lists.
use chematic_core::Element;
use serde::{Deserialize, Serialize};

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct BallStickAtom {
    pub atomic_number: u8,
    /// Cartesian position in angstroms.
    pub position: [f64; 3],
    /// One-based atom indices, retained in file order.
    pub neighbors: Vec<usize>,
}
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct BallStickRecord {
    pub title: String,
    pub atoms: Vec<BallStickAtom>,
}
fn err(message: &str) -> String {
    format!("Ball and Stick: {message}")
}
impl BallStickRecord {
    fn validate(&self) -> Result<(), String> {
        if self.title.len() > 4096 || self.title.contains(['\n', '\r', '\0']) {
            return Err(err("invalid title"));
        }
        if self.atoms.is_empty() || self.atoms.len() > 100_000 {
            return Err(err("invalid atom count"));
        }
        let mut neighbor_count = 0usize;
        for (i, a) in self.atoms.iter().enumerate() {
            if Element::from_atomic_number(a.atomic_number).is_none()
                || a.position.iter().any(|x| !x.is_finite())
            {
                return Err(err("invalid element or coordinate"));
            }
            neighbor_count = neighbor_count
                .checked_add(a.neighbors.len())
                .ok_or_else(|| err("neighbor count overflow"))?;
            if neighbor_count > 1_000_000 {
                return Err(err("neighbor limit exceeded"));
            }
            if a.neighbors
                .iter()
                .any(|&n| n == 0 || n > self.atoms.len() || n == i + 1)
            {
                return Err(err("invalid neighbor index"));
            }
        }
        Ok(())
    }
}
/// Read a bounded single Ball and Stick record, retaining neighbor lists as
/// supplied. Bond order and atom charges are not represented or inferred.
pub fn parse_ball_stick(input: &str) -> Result<BallStickRecord, String> {
    if input.len() > 16 * 1024 * 1024 {
        return Err(err("input byte limit exceeded"));
    }
    let mut lines = input.lines();
    let title = lines.next().ok_or_else(|| err("missing title"))?.to_owned();
    let count: usize = lines
        .next()
        .ok_or_else(|| err("missing atom count"))?
        .trim()
        .parse()
        .map_err(|_| err("invalid atom count"))?;
    if count == 0 || count > 100_000 {
        return Err(err("invalid atom count"));
    }
    let mut atoms = Vec::with_capacity(count);
    let mut total = 0usize;
    for _ in 0..count {
        let row = lines.next().ok_or_else(|| err("truncated atom list"))?;
        let mut fields = row.split_whitespace();
        let symbol = fields.next().ok_or_else(|| err("missing element"))?;
        if !symbol.is_ascii()
            || symbol.is_empty()
            || symbol.len() > 2
            || !symbol.bytes().all(|b| b.is_ascii_alphabetic())
        {
            return Err(err("invalid element"));
        }
        let mut symbol = symbol.to_ascii_lowercase();
        symbol
            .get_mut(0..1)
            .expect("ASCII symbol")
            .make_ascii_uppercase();
        let element = Element::from_symbol(&symbol).ok_or_else(|| err("unknown element"))?;
        let mut position = [0.0; 3];
        for value in &mut position {
            *value = fields
                .next()
                .ok_or_else(|| err("missing coordinate"))?
                .replace(['D', 'd'], "E")
                .parse()
                .map_err(|_| err("invalid coordinate"))?;
        }
        let mut neighbors = Vec::new();
        for f in fields {
            neighbors.push(f.parse().map_err(|_| err("invalid neighbor"))?);
            total += 1;
            if total > 1_000_000 {
                return Err(err("neighbor limit exceeded"));
            }
        }
        atoms.push(BallStickAtom {
            atomic_number: element.atomic_number(),
            position,
            neighbors,
        });
    }
    if lines.any(|s| !s.trim().is_empty()) {
        return Err(err("unsupported trailing content"));
    }
    let record = BallStickRecord { title, atoms };
    record.validate()?;
    Ok(record)
}
/// Write a Ball and Stick record without inferring bond order.
pub fn write_ball_stick(record: &BallStickRecord) -> Result<String, String> {
    record.validate()?;
    let mut out = format!("{}\n{}\n", record.title, record.atoms.len());
    for atom in &record.atoms {
        let symbol = Element::from_atomic_number(atom.atomic_number)
            .ok_or_else(|| err("unknown element"))?
            .symbol();
        out.push_str(&format!(
            "{} {:.17e} {:.17e} {:.17e}",
            symbol, atom.position[0], atom.position[1], atom.position[2]
        ));
        for neighbor in &atom.neighbors {
            out.push_str(&format!(" {neighbor}"));
        }
        out.push('\n');
    }
    if out.len() > 16 * 1024 * 1024 {
        return Err(err("output byte limit exceeded"));
    }
    Ok(out)
}
