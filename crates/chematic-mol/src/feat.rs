//! Feature format, using the single-frame XYZ layout.
use chematic_core::Element;
use serde::{Deserialize, Serialize};

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct FeatAtom {
    pub atomic_number: u8,
    pub position: [f64; 3],
}
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct FeatRecord {
    pub title: String,
    pub atoms: Vec<FeatAtom>,
}
fn err(s: &str) -> String {
    format!("Feature format: {s}")
}
impl FeatRecord {
    fn validate(&self) -> Result<(), String> {
        if self.title.len() > 4096 || self.title.contains(['\n', '\r', '\0']) {
            return Err(err("invalid title"));
        }
        if self.atoms.is_empty() || self.atoms.len() > 100_000 {
            return Err(err("invalid atom count"));
        }
        for a in &self.atoms {
            if Element::from_atomic_number(a.atomic_number).is_none()
                || a.position.iter().any(|x| !x.is_finite())
            {
                return Err(err("invalid element or position"));
            }
        }
        Ok(())
    }
}
/// Read one Feature record via the shared XYZ parser, refusing extra columns
/// and trailing records instead of dropping them.
pub fn parse_feat(text: &str) -> Result<FeatRecord, String> {
    if text.len() > 16 * 1024 * 1024 {
        return Err(err("input byte limit exceeded"));
    }
    let mut lines = text.lines();
    let count: usize = lines
        .next()
        .ok_or_else(|| err("missing count"))?
        .trim()
        .parse()
        .map_err(|_| err("invalid count"))?;
    if count == 0 || count > 100_000 {
        return Err(err("invalid atom count"));
    }
    lines.next().ok_or_else(|| err("missing title"))?;
    for _ in 0..count {
        if lines
            .next()
            .ok_or_else(|| err("truncated atom list"))?
            .split_whitespace()
            .count()
            != 4
        {
            return Err(err("unsupported atom columns"));
        }
    }
    if lines.any(|s| !s.trim().is_empty()) {
        return Err(err("unsupported trailing content or multiple records"));
    }
    let limits = crate::XyzParseLimits {
        max_input_bytes: 16 * 1024 * 1024,
        max_atoms_per_frame: 100_000,
        max_frames: 1,
        max_line_bytes: 1024 * 1024,
    };
    let frame =
        crate::parse_xyz_with_limits(text, &limits).map_err(|e| format!("Feature format: {e}"))?;
    let record = FeatRecord {
        title: frame.comment,
        atoms: frame
            .atoms
            .into_iter()
            .map(|a| FeatAtom {
                atomic_number: a.element.atomic_number(),
                position: [a.x, a.y, a.z],
            })
            .collect(),
    };
    record.validate()?;
    Ok(record)
}
/// Write one Feature record, preserving finite f64 coordinates.
pub fn write_feat(doc: &FeatRecord) -> Result<String, String> {
    doc.validate()?;
    let mut out = format!("{}\n{}\n", doc.atoms.len(), doc.title);
    for a in &doc.atoms {
        let symbol = Element::from_atomic_number(a.atomic_number)
            .ok_or_else(|| err("invalid element"))?
            .symbol();
        out.push_str(&format!(
            "{symbol} {:.17e} {:.17e} {:.17e}\n",
            a.position[0], a.position[1], a.position[2]
        ));
    }
    if out.len() > 16 * 1024 * 1024 {
        return Err(err("output byte limit exceeded"));
    }
    Ok(out)
}
