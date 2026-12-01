//! Bounded Cacao Cartesian DIST records.
use chematic_core::Element;
use serde::{Deserialize, Serialize};

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct CacaoAtom {
    pub atomic_number: u8,
    pub position: [f64; 3],
}
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct CacaoRecord {
    pub title: String,
    /// Six numeric CELL fields as given; their physical interpretation is not inferred.
    pub cell: [f64; 6],
    pub atoms: Vec<CacaoAtom>,
}
fn err(s: &str) -> String {
    format!("Cacao Cartesian: {s}")
}
impl CacaoRecord {
    fn validate(&self) -> Result<(), String> {
        if self.title.len() > 4096 || self.title.contains(['\n', '\r', '\0']) {
            return Err(err("invalid title"));
        }
        if self.cell.iter().any(|x| !x.is_finite())
            || self.atoms.is_empty()
            || self.atoms.len() > 100_000
        {
            return Err(err("invalid cell or atom count"));
        }
        for atom in &self.atoms {
            if Element::from_atomic_number(atom.atomic_number).is_none()
                || atom.position.iter().any(|v| !v.is_finite())
            {
                return Err(err("invalid element or coordinates"));
            }
        }
        Ok(())
    }
}
fn number(s: &str) -> Result<f64, String> {
    s.replace(['d', 'D'], "E")
        .parse()
        .map_err(|_| err("invalid number"))
}
/// Read the DIST 0 0 0 Cartesian layout, retaining all six CELL fields.
pub fn parse_cacao(input: &str) -> Result<CacaoRecord, String> {
    if input.len() > 16 * 1024 * 1024 {
        return Err(err("input byte limit exceeded"));
    }
    let mut lines = input.lines();
    let title = lines.next().ok_or_else(|| err("missing title"))?.to_owned();
    let header: Vec<_> = lines
        .next()
        .ok_or_else(|| err("missing header"))?
        .split_whitespace()
        .collect();
    if header.len() != 5
        || !header[1].eq_ignore_ascii_case("DIST")
        || header[2..] != ["0", "0", "0"]
    {
        return Err(err("unsupported geometry mode or flags"));
    }
    let count: usize = header[0].parse().map_err(|_| err("invalid atom count"))?;
    if count == 0 || count > 100_000 {
        return Err(err("atom count out of range"));
    }
    let cell_line = lines.next().ok_or_else(|| err("missing CELL"))?.trim();
    let (key, rest) = cell_line
        .split_once(char::is_whitespace)
        .ok_or_else(|| err("invalid CELL"))?;
    if !key.eq_ignore_ascii_case("CELL") {
        return Err(err("expected CELL"));
    }
    let vals: Vec<_> = rest.split(',').map(str::trim).collect();
    if vals.len() != 6 {
        return Err(err("CELL requires six comma-separated values"));
    }
    let mut cell = [0.0; 6];
    for (out, value) in cell.iter_mut().zip(vals) {
        *out = number(value)?;
    }
    let mut atoms = Vec::with_capacity(count);
    for _ in 0..count {
        let row = lines
            .next()
            .ok_or_else(|| err("truncated atom list"))?
            .trim();
        let (symbol, rest) = row
            .split_once(char::is_whitespace)
            .ok_or_else(|| err("invalid atom row"))?;
        if symbol.is_empty() || symbol.len() > 2 || !symbol.bytes().all(|b| b.is_ascii_alphabetic())
        {
            return Err(err("invalid element symbol"));
        }
        let mut normalized = symbol.to_ascii_lowercase();
        normalized
            .get_mut(0..1)
            .expect("ASCII")
            .make_ascii_uppercase();
        let element = Element::from_symbol(&normalized).ok_or_else(|| err("unknown element"))?;
        let values: Vec<_> = rest.split(',').map(str::trim).collect();
        if values.len() != 3 {
            return Err(err("expected three comma-separated coordinates"));
        }
        atoms.push(CacaoAtom {
            atomic_number: element.atomic_number(),
            position: [number(values[0])?, number(values[1])?, number(values[2])?],
        });
    }
    if lines.any(|l| !l.trim().is_empty()) {
        return Err(err("unsupported trailing content"));
    }
    let record = CacaoRecord { title, cell, atoms };
    record.validate()?;
    Ok(record)
}
/// Write a Cacao DIST 0 0 0 record without inferring bonding or cell semantics.
pub fn write_cacao(doc: &CacaoRecord) -> Result<String, String> {
    doc.validate()?;
    let mut out = format!("{}\n{} DIST 0 0 0\nCELL ", doc.title, doc.atoms.len());
    for (i, value) in doc.cell.iter().enumerate() {
        if i > 0 {
            out.push(',');
        }
        out.push_str(&format!("{value:.17e}"));
    }
    out.push('\n');
    for atom in &doc.atoms {
        let symbol = Element::from_atomic_number(atom.atomic_number)
            .ok_or_else(|| err("unknown element"))?
            .symbol();
        out.push_str(&format!(
            " {symbol} {:.17e}, {:.17e}, {:.17e}\n",
            atom.position[0], atom.position[1], atom.position[2]
        ));
    }
    if out.len() > 16 * 1024 * 1024 {
        return Err(err("output byte limit exceeded"));
    }
    Ok(out)
}
