//! Bounded PQS inline Cartesian geometry input.
use chematic_core::Element;
use serde::{Deserialize, Serialize};

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct PqsAtom {
    pub atomic_number: u8,
    /// Cartesian coordinates in angstroms.
    pub position: [f64; 3],
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct PqsInput {
    /// Value of the TEXT card.
    pub title: String,
    pub atoms: Vec<PqsAtom>,
}

fn error(message: &str) -> String {
    format!("PQS: {message}")
}

impl PqsInput {
    fn validate(&self) -> Result<(), String> {
        if self.title.contains(['\n', '\r', '\0']) || self.title.len() > 4096 {
            return Err(error("invalid title"));
        }
        if self.atoms.is_empty() || self.atoms.len() > 100_000 {
            return Err(error("invalid atom count"));
        }
        for atom in &self.atoms {
            if Element::from_atomic_number(atom.atomic_number).is_none()
                || atom.position.iter().any(|v| !v.is_finite())
            {
                return Err(error("invalid element or coordinates"));
            }
        }
        Ok(())
    }
}

/// Read a TEXT and GEOM=PQS inline Cartesian template. Other cards, external
/// files, unit modifiers, comments, atom labels and additional columns are
/// refused rather than discarded. Coordinates are in angstroms.
pub fn parse_pqs(input: &str) -> Result<PqsInput, String> {
    if input.len() > 16 * 1024 * 1024 {
        return Err(error("input byte limit exceeded"));
    }
    let mut lines = input.lines();
    let title_line = lines.next().ok_or_else(|| error("missing TEXT card"))?;
    let (key, title) = title_line
        .split_once('=')
        .ok_or_else(|| error("missing TEXT card"))?;
    if !key.trim().eq_ignore_ascii_case("TEXT") {
        return Err(error("expected TEXT card"));
    }
    let geometry = lines.next().ok_or_else(|| error("missing GEOM card"))?;
    let (key, value) = geometry
        .split_once('=')
        .ok_or_else(|| error("missing GEOM card"))?;
    if !key.trim().eq_ignore_ascii_case("GEOM") || !value.trim().eq_ignore_ascii_case("PQS") {
        return Err(error("expected inline GEOM=PQS in angstroms"));
    }
    let mut atoms = Vec::new();
    for line in lines {
        let fields: Vec<_> = line.split_whitespace().collect();
        if fields.len() != 4 {
            return Err(error("unsupported coordinate line or input card"));
        }
        let symbol = fields[0];
        if symbol.is_empty() || symbol.len() > 2 || !symbol.bytes().all(|b| b.is_ascii_alphabetic())
        {
            return Err(error("invalid element symbol"));
        }
        let mut normalized = symbol.to_ascii_lowercase();
        normalized
            .get_mut(0..1)
            .expect("ASCII symbol")
            .make_ascii_uppercase();
        let element = Element::from_symbol(&normalized).ok_or_else(|| error("unknown element"))?;
        let mut position = [0.0; 3];
        for (out, value) in position.iter_mut().zip(&fields[1..]) {
            *out = value
                .replace(['d', 'D'], "E")
                .parse()
                .map_err(|_| error("invalid coordinate"))?;
        }
        atoms.push(PqsAtom {
            atomic_number: element.atomic_number(),
            position,
        });
        if atoms.len() > 100_000 {
            return Err(error("atom limit exceeded"));
        }
    }
    let record = PqsInput {
        title: title.to_owned(),
        atoms,
    };
    record.validate()?;
    Ok(record)
}

/// Write an inline PQS Cartesian template with coordinates in angstroms.
pub fn write_pqs(record: &PqsInput) -> Result<String, String> {
    record.validate()?;
    let mut output = format!("TEXT={}\nGEOM=PQS\n", record.title);
    for atom in &record.atoms {
        let element = Element::from_atomic_number(atom.atomic_number)
            .ok_or_else(|| error("unknown element"))?;
        output.push_str(&format!(
            "{} {:.17e} {:.17e} {:.17e}\n",
            element.symbol(),
            atom.position[0],
            atom.position[1],
            atom.position[2]
        ));
    }
    if output.len() > 16 * 1024 * 1024 {
        return Err(error("output byte limit exceeded"));
    }
    Ok(output)
}
