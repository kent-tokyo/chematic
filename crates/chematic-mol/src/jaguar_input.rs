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
    /// Original atom labels, omitted when they match generated labels.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub atom_labels: Option<Vec<String>>,
}

fn err(s: &str) -> String {
    format!("Jaguar: {s}")
}
fn label_element(label: &str) -> Option<Element> {
    if label.is_empty() || label.len() > 8 || !label.is_ascii() {
        return None;
    }
    let symbol_end = label
        .bytes()
        .position(|b| b.is_ascii_digit())
        .unwrap_or(label.len());
    let (symbol, number) = label.split_at(symbol_end);
    if symbol.is_empty()
        || symbol.len() > 2
        || !symbol.bytes().all(|b| b.is_ascii_alphabetic())
        || !number.bytes().all(|b| b.is_ascii_digit())
    {
        return None;
    }
    let mut canonical = symbol.to_ascii_lowercase();
    canonical.get_mut(0..1)?.make_ascii_uppercase();
    Element::from_symbol(&canonical)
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
        if let Some(labels) = &self.atom_labels {
            if labels.len() != self.atoms.len() {
                return Err(err("atom label count does not match atoms"));
            }
            let mut seen = std::collections::HashSet::new();
            for (label, atom) in labels.iter().zip(&self.atoms) {
                if label_element(label).map(|e| e.atomic_number()) != Some(atom.atomic_number)
                    || !seen.insert(label.to_ascii_lowercase())
                {
                    return Err(err("invalid, repeated or mismatched atom label"));
                }
            }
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
            "{} {} {} {}",
            input.atom_labels.as_ref().map_or_else(
                || format!("{}{}", element.symbol(), i + 1),
                |labels| labels[i].clone(),
            ),
            atom.position[0],
            atom.position[1],
            atom.position[2]
        )
        .unwrap();
    }
    out.push_str("&\n");
    Ok(out)
}

fn parse_gen(
    tokens: &[&str],
    seen_gen: &mut std::collections::HashSet<String>,
    charge: &mut i32,
    multiplicity: &mut u32,
) -> Result<(), String> {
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
                *charge = pair[1]
                    .parse()
                    .map_err(|_| err("invalid molecular charge"))?
            }
            "multip" => *multiplicity = pair[1].parse().map_err(|_| err("invalid multiplicity"))?,
            _ => return Err(err("unsupported Jaguar keyword")),
        }
    }
    Ok(())
}

fn canonical_labels(labels: &[String], atoms: &[JaguarAtom]) -> bool {
    labels
        .iter()
        .zip(atoms)
        .enumerate()
        .all(|(i, (label, atom))| {
            Element::from_atomic_number(atom.atomic_number)
                .is_some_and(|element| *label == format!("{}{}", element.symbol(), i + 1))
        })
}

fn complete_sections(saw_zmat: bool, section: &str, closed: bool) -> bool {
    saw_zmat && section.is_empty() && closed
}

fn parse_zmat_atom(
    tokens: &[&str],
    seen_labels: &mut std::collections::HashSet<String>,
    labels: &mut Vec<String>,
    atoms: &mut Vec<JaguarAtom>,
) -> Result<(), String> {
    if tokens.len() != 4 {
        return Err(err("invalid atom label or coordinates"));
    }
    let label = tokens[0];
    if !seen_labels.insert(label.to_ascii_lowercase()) {
        return Err(err("duplicate atom label"));
    }
    let symbol = label_element(label).ok_or_else(|| err("invalid atom label"))?;
    labels.push(label.to_string());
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
    Ok(())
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
    let mut seen_labels = std::collections::HashSet::new();
    let mut labels = Vec::new();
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
                parse_gen(&tokens, &mut seen_gen, &mut charge, &mut multiplicity)?;
            }
            "zmat" => {
                parse_zmat_atom(&tokens, &mut seen_labels, &mut labels, &mut atoms)?;
            }
            "" if !saw_gen && !saw_zmat && title.is_none() => {
                title = Some(original.to_string());
            }
            _ => return Err(err("records must occur inside a section")),
        }
    }
    if !complete_sections(saw_zmat, section, closed) {
        return Err(err("incomplete Jaguar input"));
    }
    let canonical = canonical_labels(&labels, &atoms);
    let input = JaguarInput {
        title,
        charge,
        multiplicity,
        atoms,
        atom_labels: (!canonical).then_some(labels),
    };
    input.validate()?;
    Ok(input)
}
