//! MDFF POSFF/CONTFF Cartesian and fractional coordinate records.
use chematic_core::Element;
use serde::{Deserialize, Serialize};

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct MdffAtom {
    /// Index into `MdffRecord::types`.
    pub type_index: usize,
    /// Coordinates in angstroms if Cartesian, otherwise fractional.
    pub position: [f64; 3],
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct MdffRecord {
    pub title: String,
    /// Cell vectors, in angstroms.
    pub cell: [[f64; 3]; 3],
    pub types: Vec<u8>,
    pub atoms: Vec<MdffAtom>,
    pub fractional: bool,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub masses: Option<Vec<f64>>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub charges: Option<Vec<f64>>,
}

fn err(detail: &str) -> String {
    format!("MDFF: {detail}")
}

impl MdffRecord {
    fn validate(&self) -> Result<(), String> {
        if self.title.contains(['\n', '\r'])
            || self.atoms.is_empty()
            || self.atoms.len() > 100_000
            || self.types.is_empty()
            || self.types.len() > 100_000
        {
            return Err(err("invalid title or count"));
        }
        for &t in &self.types {
            if Element::from_atomic_number(t).is_none() {
                return Err(err("invalid atom type"));
            }
        }
        if self.cell.iter().flatten().any(|v| !v.is_finite()) {
            return Err(err("nonfinite cell"));
        }
        for values in [&self.masses, &self.charges].into_iter().flatten() {
            if values.len() != self.types.len() || values.iter().any(|v| !v.is_finite()) {
                return Err(err("IONS.POT values must be finite and match type count"));
            }
        }
        if self
            .masses
            .as_ref()
            .is_some_and(|v| v.iter().any(|x| *x <= 0.))
        {
            return Err(err("IONS.POT masses must be positive"));
        }
        for atom in &self.atoms {
            if atom.type_index >= self.types.len() || atom.position.iter().any(|x| !x.is_finite()) {
                return Err(err("invalid atom type or position"));
            }
        }
        Ok(())
    }
}

/// Write a POSFF/CONTFF record, preserving atom order and cell vectors.
/// Charges and masses require a separate IONS.POT file.
pub fn write_mdff(record: &MdffRecord) -> Result<String, String> {
    use std::fmt::Write;
    record.validate()?;
    if record.masses.is_some() || record.charges.is_some() {
        return Err(err("IONS.POT data requires write_mdff_with_ions"));
    }
    let mut out = format!("{}\n", record.atoms.len());
    out.push_str(&record.title);
    out.push('\n');
    for row in record.cell {
        writeln!(out, "{} {} {}", row[0], row[1], row[2]).unwrap();
    }
    writeln!(out, "{}", record.types.len()).unwrap();
    for &t in &record.types {
        write!(out, "{} ", Element::from_atomic_number(t).unwrap().symbol()).unwrap();
    }
    out.push('\n');
    // POSFF associates coordinate rows with types by the type counts, not by
    // the element labels alone. Interleaving types would silently change their
    // identities on reread, particularly when two types share an element.
    if record
        .atoms
        .windows(2)
        .any(|pair| pair[0].type_index > pair[1].type_index)
    {
        return Err(err("atom rows must be grouped in type order"));
    }
    let mut counts = vec![0usize; record.types.len()];
    for atom in &record.atoms {
        counts[atom.type_index] += 1;
    }
    if counts.contains(&0) {
        return Err(err("every atom type must be used"));
    }
    for count in counts {
        write!(out, "{count} ").unwrap();
    }
    out.push('\n');
    out.push_str(if record.fractional {
        "Fractional\n"
    } else {
        "Cartesian\n"
    });
    for atom in &record.atoms {
        writeln!(
            out,
            "{} {} {} {}",
            Element::from_atomic_number(record.types[atom.type_index])
                .unwrap()
                .symbol(),
            atom.position[0],
            atom.position[1],
            atom.position[2]
        )
        .unwrap();
    }
    Ok(out)
}

fn read_types<'a>(
    lines: &mut impl Iterator<Item = &'a str>,
    count: usize,
) -> Result<(Vec<u8>, Vec<usize>), String> {
    let count_types: usize = lines
        .next()
        .ok_or_else(|| err("missing type count"))?
        .trim()
        .parse()
        .map_err(|_| err("invalid type count"))?;
    if count_types == 0 || count_types > count {
        return Err(err("invalid type count"));
    }
    let labels: Vec<_> = lines
        .next()
        .ok_or_else(|| err("missing atom type labels"))?
        .split_whitespace()
        .collect();
    let counts: Vec<_> = lines
        .next()
        .ok_or_else(|| err("missing atom type counts"))?
        .split_whitespace()
        .collect();
    if labels.len() != count_types || counts.len() != count_types {
        return Err(err("invalid type labels or counts"));
    }
    let types: Vec<u8> = labels
        .iter()
        .map(|s| {
            Element::from_symbol(s)
                .map(|e| e.atomic_number())
                .ok_or_else(|| err("invalid element symbol"))
        })
        .collect::<Result<_, _>>()?;
    let mut expanded = Vec::with_capacity(count);
    for (idx, n) in counts.iter().enumerate() {
        let n: usize = n.parse().map_err(|_| err("invalid atom type count"))?;
        if n == 0 || n > count.saturating_sub(expanded.len()) {
            return Err(err("invalid atom type count"));
        }
        expanded.extend(std::iter::repeat_n(idx, n));
    }
    if expanded.len() != count {
        return Err(err("atom type counts do not match atom count"));
    }
    Ok((types, expanded))
}

fn coordinate_mode(mode_text: &str) -> Result<bool, String> {
    let mode = if mode_text.eq_ignore_ascii_case("cartesian")
        || mode_text.eq_ignore_ascii_case("c")
        || mode_text.eq_ignore_ascii_case("k")
    {
        false
    } else if mode_text.is_empty()
        || mode_text.eq_ignore_ascii_case("fractional")
        || mode_text.eq_ignore_ascii_case("direct")
    {
        true
    } else {
        return Err(err("unknown coordinate mode"));
    };
    Ok(mode)
}

fn parse_atom(line: &str, type_index: usize, types: &[u8]) -> Result<MdffAtom, String> {
    let fields: Vec<_> = line.split_whitespace().collect();
    if fields.len() != 4
        || Element::from_symbol(fields[0]).map(|e| e.atomic_number()) != Some(types[type_index])
    {
        return Err(err("coordinate element mismatch"));
    }
    let mut position = [0.; 3];
    for (v, field) in position.iter_mut().zip(&fields[1..]) {
        *v = field
            .replace(['D', 'd'], "E")
            .parse()
            .map_err(|_| err("invalid atom position"))?;
    }
    Ok(MdffAtom {
        type_index,
        position,
    })
}

/// Read a POSFF/CONTFF record without guessing a companion IONS.POT file.
pub fn parse_mdff(text: &str) -> Result<MdffRecord, String> {
    if text.len() > 16 * 1024 * 1024 {
        return Err(err("input exceeds byte limit"));
    }
    let mut lines = text.lines();
    let count: usize = lines
        .next()
        .ok_or_else(|| err("missing atom count"))?
        .trim()
        .parse()
        .map_err(|_| err("invalid atom count"))?;
    if count == 0 || count > 100_000 {
        return Err(err("invalid atom count"));
    }
    let title = lines
        .next()
        .ok_or_else(|| err("missing title"))?
        .to_string();
    let mut cell = [[0.; 3]; 3];
    for row in &mut cell {
        let fields: Vec<_> = lines
            .next()
            .ok_or_else(|| err("missing cell vector"))?
            .split_whitespace()
            .collect();
        if fields.len() != 3 {
            return Err(err("invalid cell vector"));
        }
        for (value, field) in row.iter_mut().zip(fields) {
            *value = field
                .replace(['D', 'd'], "E")
                .parse()
                .map_err(|_| err("invalid cell vector"))?;
        }
    }
    let (types, expanded) = read_types(&mut lines, count)?;
    let mode_text = lines
        .next()
        .ok_or_else(|| err("missing coordinate mode"))?
        .trim();
    let mode = coordinate_mode(mode_text)?;
    let mut atoms = Vec::with_capacity(count);
    for type_index in expanded {
        let line = lines.next().ok_or_else(|| err("missing atom coordinate"))?;
        atoms.push(parse_atom(line, type_index, &types)?);
    }
    if lines.any(|l| !l.trim().is_empty()) {
        return Err(err("unexpected trailing records"));
    }
    let record = MdffRecord {
        title,
        cell,
        types,
        atoms,
        fractional: mode,
        masses: None,
        charges: None,
    };
    record.validate()?;
    Ok(record)
}

/// Write a POSFF/CONTFF and, when provided, its separate IONS.POT companion.
pub fn write_mdff_with_ions(record: &MdffRecord) -> Result<(String, Option<String>), String> {
    use std::fmt::Write;
    record.validate()?;
    let mut geometry = record.clone();
    geometry.masses = None;
    geometry.charges = None;
    let primary = write_mdff(&geometry)?;
    if record.masses.is_none() && record.charges.is_none() {
        return Ok((primary, None));
    }
    let mut ions = String::from("! ");
    for &number in &record.types {
        write!(
            ions,
            "{} ",
            Element::from_atomic_number(number).unwrap().symbol()
        )
        .unwrap();
    }
    ions.push('\n');
    for (prefix, values) in [("mass", &record.masses), ("qch", &record.charges)] {
        if let Some(values) = values {
            write!(ions, " {prefix} = ").unwrap();
            for value in values {
                write!(ions, "{value}d0 ").unwrap();
            }
            ions.push('\n');
        }
    }
    Ok((primary, Some(ions)))
}

/// Read a POSFF/CONTFF record and an optional IONS.POT companion.
pub fn parse_mdff_with_ions(text: &str, ions: Option<&str>) -> Result<MdffRecord, String> {
    let mut record = parse_mdff(text)?;
    let Some(ions) = ions else {
        return Ok(record);
    };
    if ions.len() > 16 * 1024 * 1024 {
        return Err(err("IONS.POT exceeds byte limit"));
    }
    let mut saw_mass = false;
    let mut saw_charge = false;
    let mut labels_seen = false;
    for line in ions.lines() {
        let trimmed = line.trim();
        let line = if !labels_seen && trimmed.starts_with('!') && !trimmed.contains('=') {
            trimmed.trim_start_matches('!').trim()
        } else {
            line.split('!').next().unwrap_or("").trim()
        };
        if line.is_empty() {
            continue;
        }
        if let Some((key, values)) = line.split_once('=') {
            let target = match key.trim().to_ascii_lowercase().as_str() {
                "mass" if !saw_mass => {
                    saw_mass = true;
                    &mut record.masses
                }
                "qch" if !saw_charge => {
                    saw_charge = true;
                    &mut record.charges
                }
                _ => return Err(err("unknown or duplicate IONS.POT entry")),
            };
            let parsed: Vec<f64> = values
                .split_whitespace()
                .map(|v| {
                    let token = v
                        .strip_suffix("d0")
                        .or_else(|| v.strip_suffix("D0"))
                        .unwrap_or(v);
                    token
                        .replace(['d', 'D'], "E")
                        .parse::<f64>()
                        .map_err(|_| err("invalid IONS.POT numeric value"))
                })
                .collect::<Result<_, _>>()?;
            *target = Some(parsed);
        } else {
            if labels_seen {
                return Err(err("duplicate IONS.POT labels"));
            }
            let labels: Vec<_> = line.split_whitespace().collect();
            if labels.len() != record.types.len()
                || labels
                    .iter()
                    .zip(&record.types)
                    .any(|(s, n)| Element::from_symbol(s).map(|e| e.atomic_number()) != Some(*n))
            {
                return Err(err("IONS.POT labels must match atom types"));
            }
            labels_seen = true;
        }
    }
    if !labels_seen && !saw_mass && !saw_charge {
        return Err(err("IONS.POT requires labels, mass or qch values"));
    }
    // Unlabeled companions follow POSFF's declared atom-type order. When
    // labels are present they are checked above; without them, callers must
    // ensure they supplied the matching companion file.
    record.validate()?;
    Ok(record)
}

#[cfg(test)]
mod tests;
