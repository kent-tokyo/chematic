//! Jaguar single-geometry Cartesian input sections.
use chematic_core::Element;
use serde::{Deserialize, Serialize};

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct JaguarAtom {
    pub atomic_number: u8,
    pub position: [f64; 3],
}
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct JaguarInput {
    /// Optional title preceding the input sections.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub title: Option<String>,
    pub charge: i32,
    pub multiplicity: u32,
    pub atoms: Vec<JaguarAtom>,
}

fn err(s: &str) -> String {
    format!("Jaguar: {s}")
}
impl JaguarInput {
    fn validate(&self) -> Result<(), String> {
        if self.atoms.is_empty() || self.atoms.len() > 100_000 || self.multiplicity == 0 {
            return Err(err("invalid atom count or multiplicity"));
        }
        if self.title.as_ref().is_some_and(|title| {
            title.trim().is_empty()
                || title.contains(['\n', '\r', '#'])
                || title.trim_start().starts_with('&')
        }) {
            return Err(err("invalid title"));
        }
        let electrons = self
            .atoms
            .iter()
            .map(|a| i64::from(a.atomic_number))
            .sum::<i64>()
            - i64::from(self.charge);
        let unpaired = i64::from(self.multiplicity) - 1;
        if electrons < 0 || unpaired > electrons || (electrons - unpaired) % 2 != 0 {
            return Err(err(
                "charge and multiplicity inconsistent with electron count",
            ));
        }
        for atom in &self.atoms {
            if Element::from_atomic_number(atom.atomic_number).is_none()
                || atom.position.iter().any(|x| !x.is_finite())
            {
                return Err(err("invalid atom or position"));
            }
        }
        Ok(())
    }
}

/// Write `&gen` and `&zmat` Cartesian sections in angstroms.
pub fn write_jaguar_input(input: &JaguarInput) -> Result<String, String> {
    use std::fmt::Write;
    input.validate()?;
    let mut out = String::new();
    if let Some(title) = &input.title {
        writeln!(out, "{title}").unwrap();
    }
    write!(
        out,
        "&gen\niunit=1 molchg={} multip={}\n&\n&zmat\n",
        input.charge, input.multiplicity
    )
    .unwrap();
    for (i, atom) in input.atoms.iter().enumerate() {
        let element = Element::from_atomic_number(atom.atomic_number).expect("validated element");
        writeln!(
            out,
            "{}{} {} {} {}",
            element.symbol(),
            i + 1,
            atom.position[0],
            atom.position[1],
            atom.position[2]
        )
        .unwrap();
    }
    out.push_str("&\n");
    Ok(out)
}

/// Read Cartesian `&gen` and `&zmat` sections with default angstrom units.
pub fn parse_jaguar_input(text: &str) -> Result<JaguarInput, String> {
    if text.len() > 16 * 1024 * 1024 {
        return Err(err("input byte limit exceeded"));
    }
    let mut section = "";
    let mut saw_gen = false;
    let mut saw_zmat = false;
    let mut closed = false;
    let mut title = None;
    let mut charge = 0;
    let mut multiplicity = 1;
    let mut seen_gen = std::collections::HashSet::new();
    let mut atoms = Vec::new();
    let mut labels = std::collections::HashSet::new();
    for original in text.lines() {
        if original.trim_start().starts_with('#') {
            continue;
        }
        if original.contains('#') {
            return Err(err(
                "inline comments and coordinate constraints are unsupported",
            ));
        }
        let line = original.replace([',', '='], " ");
        let tokens: Vec<&str> = line.split_whitespace().collect();
        if tokens.is_empty() {
            continue;
        }
        if tokens[0].starts_with('&') {
            if tokens.len() != 1 {
                return Err(err("section delimiter must occupy its own line"));
            }
            match tokens[0].to_ascii_lowercase().as_str() {
                "&gen" if !saw_gen && section.is_empty() && !closed => {
                    section = "gen";
                    saw_gen = true;
                }
                "&zmat" if !saw_zmat && section.is_empty() && !closed => {
                    section = "zmat";
                    saw_zmat = true;
                }
                "&" if !section.is_empty() => {
                    if section == "zmat" {
                        closed = true;
                    }
                    section = "";
                }
                _ => return Err(err("unknown, nested or repeated section")),
            }
            continue;
        }
        match section {
            "gen" => {
                if !tokens.len().is_multiple_of(2) {
                    return Err(err("keyword needs a value"));
                }
                for pair in tokens.as_chunks::<2>().0 {
                    if !seen_gen.insert(pair[0].to_ascii_lowercase()) {
                        return Err(err("repeated Jaguar keyword"));
                    }
                    match pair[0].to_ascii_lowercase().as_str() {
                        "iunit" if pair[1] == "1" => {}
                        "molchg" => {
                            charge = pair[1]
                                .parse()
                                .map_err(|_| err("invalid molecular charge"))?
                        }
                        "multip" => {
                            multiplicity =
                                pair[1].parse().map_err(|_| err("invalid multiplicity"))?
                        }
                        _ => return Err(err("unsupported Jaguar keyword")),
                    }
                }
            }
            "zmat" => {
                if tokens.len() != 4
                    || tokens[0].len() > 8
                    || !tokens[0].is_ascii()
                    || !tokens[0].bytes().all(|b| b.is_ascii_alphanumeric())
                {
                    return Err(err("invalid atom label or coordinates"));
                }
                let label = tokens[0];
                if !labels.insert(label.to_ascii_lowercase()) {
                    return Err(err("duplicate atom label"));
                }
                let symbol = (1..=2)
                    .rev()
                    .filter_map(|n| label.get(..n).and_then(Element::from_symbol))
                    .next()
                    .ok_or_else(|| err("invalid atom label"))?;
                let mut position = [0.; 3];
                for (v, t) in position.iter_mut().zip(&tokens[1..]) {
                    *v = t
                        .replace(['d', 'D'], "E")
                        .parse()
                        .map_err(|_| err("invalid coordinate"))?;
                }
                atoms.push(JaguarAtom {
                    atomic_number: symbol.atomic_number(),
                    position,
                });
            }
            "" if !saw_gen && !saw_zmat && title.is_none() => {
                title = Some(original.to_string());
            }
            _ => return Err(err("records must occur inside a section")),
        }
    }
    if !saw_zmat || !section.is_empty() || !closed {
        return Err(err("incomplete Jaguar input"));
    }
    let input = JaguarInput {
        title,
        charge,
        multiplicity,
        atoms,
    };
    input.validate()?;
    Ok(input)
}
