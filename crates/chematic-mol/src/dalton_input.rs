//! Bounded DALTON molecular geometry input with global or per-type basis.
use chematic_core::Element;
use serde::{Deserialize, Serialize};

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct DaltonAtom {
    pub label: String,
    pub position: [f64; 3],
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct DaltonAtomType {
    pub atomic_number: u8,
    /// Present for ATOMBASIS, absent for BASIS.
    pub basis: Option<String>,
    pub atoms: Vec<DaltonAtom>,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct DaltonInput {
    /// Global basis; absent for ATOMBASIS.
    pub basis: Option<String>,
    pub title: String,
    pub comment: String,
    pub charge: i32,
    /// `true` for Angstrom, `false` for atomic units (bohr).
    pub angstrom: bool,
    pub atom_types: Vec<DaltonAtomType>,
}

fn err(s: &str) -> String {
    format!("DALTON: {s}")
}
fn token(s: &str) -> bool {
    !s.is_empty() && s.len() <= 128 && s.bytes().all(|b| b.is_ascii_graphic() && b != b'=')
}
fn line(s: &str) -> bool {
    s.len() <= 4096 && !s.contains(['\r', '\n', '\0'])
}
impl DaltonInput {
    fn validate(&self) -> Result<(), String> {
        if !line(&self.title)
            || !line(&self.comment)
            || self.atom_types.is_empty()
            || self.atom_types.len() > 100_000
        {
            return Err(err("invalid title, comment or atom type count"));
        }
        if self
            .basis
            .as_deref()
            .is_some_and(|s| !token(s) || s.eq_ignore_ascii_case("pointcharge"))
        {
            return Err(err("invalid global basis"));
        }
        let mut total = 0usize;
        for group in &self.atom_types {
            if Element::from_atomic_number(group.atomic_number).is_none()
                || group.atoms.is_empty()
                || group
                    .basis
                    .as_deref()
                    .is_some_and(|s| !token(s) || s.eq_ignore_ascii_case("pointcharge"))
                || self.basis.is_some() == group.basis.is_some()
            {
                return Err(err("invalid atomic number, basis or empty atom type"));
            }
            total = total
                .checked_add(group.atoms.len())
                .ok_or_else(|| err("atom count overflow"))?;
            if total > 100_000 {
                return Err(err("atom limit exceeded"));
            }
            for atom in &group.atoms {
                if !token(&atom.label) || atom.position.iter().any(|x| !x.is_finite()) {
                    return Err(err("invalid atom label or position"));
                }
            }
        }
        Ok(())
    }
}

fn key_value<'a>(s: &'a str, key: &str) -> Result<&'a str, String> {
    let (actual, value) = s.split_once('=').ok_or_else(|| err("expected key=value"))?;
    if !actual.eq_ignore_ascii_case(key) || value.is_empty() {
        return Err(err("unexpected key or empty value"));
    }
    Ok(value)
}
fn count(s: &str) -> Result<usize, String> {
    let n: usize = s.parse().map_err(|_| err("invalid count"))?;
    if n == 0 || n > 100_000 {
        return Err(err("count out of range"));
    }
    Ok(n)
}
fn field<'a>(lines: &mut impl Iterator<Item = &'a str>) -> Result<&'a str, String> {
    lines.next().ok_or_else(|| err("unexpected end of input"))
}

fn parse_header(header: &str) -> Result<(usize, i32, bool), String> {
    let mut type_count = None;
    let mut charge = None;
    let mut angstrom = false;
    let mut no_symmetry = false;
    for part in header.split_whitespace() {
        if part.eq_ignore_ascii_case("NoSymmetry") && !no_symmetry {
            no_symmetry = true;
        } else if part.eq_ignore_ascii_case("Angstrom") && !angstrom {
            angstrom = true;
        } else if let Some((key, value)) = part.split_once('=') {
            if key.eq_ignore_ascii_case("AtomTypes") && type_count.is_none() {
                type_count = Some(count(value)?);
            } else if key.eq_ignore_ascii_case("Charge") && charge.is_none() {
                charge = Some(value.parse().map_err(|_| err("invalid molecular charge"))?);
            } else {
                return Err(err("unknown or duplicate header field"));
            }
        } else {
            return Err(err("unknown or duplicate header field"));
        }
    }
    if !no_symmetry {
        return Err(err("explicit NoSymmetry is required"));
    }
    let type_count = type_count.ok_or_else(|| err("missing AtomTypes"))?;
    let charge = charge.unwrap_or(0);
    Ok((type_count, charge, angstrom))
}

fn read_atom_type<'a>(
    lines: &mut impl Iterator<Item = &'a str>,
    global_basis: bool,
    total: &mut usize,
) -> Result<DaltonAtomType, String> {
    let row: Vec<_> = field(lines)?.split_whitespace().collect();
    if row.len() != if global_basis { 2 } else { 3 } {
        return Err(err("unsupported atom type header"));
    }
    let z: f64 = key_value(row[0], "Charge")?
        .parse()
        .map_err(|_| err("invalid nuclear charge"))?;
    if !z.is_finite() || z.fract() != 0.0 || !(1.0..=118.0).contains(&z) {
        return Err(err("unsupported nuclear charge"));
    }
    let n = count(key_value(row[1], "Atoms")?)?;
    *total = total
        .checked_add(n)
        .ok_or_else(|| err("atom count overflow"))?;
    if *total > 100_000 {
        return Err(err("atom limit exceeded"));
    }
    let group_basis = if !global_basis {
        Some(key_value(row[2], "Basis")?.to_owned())
    } else {
        None
    };
    let mut atoms = Vec::with_capacity(n);
    for _ in 0..n {
        let coords: Vec<_> = field(lines)?.split_whitespace().collect();
        if coords.len() != 4 {
            return Err(err("unsupported atom row"));
        }
        let mut position = [0.0; 3];
        for (v, s) in position.iter_mut().zip(&coords[1..]) {
            *v = s
                .replace(['d', 'D'], "E")
                .parse()
                .map_err(|_| err("invalid coordinate"))?;
        }
        atoms.push(DaltonAtom {
            label: coords[0].to_owned(),
            position,
        })
    }
    Ok(DaltonAtomType {
        atomic_number: z as u8,
        basis: group_basis,
        atoms,
    })
}

/// Read the NoSymmetry Cartesian BASIS or ATOMBASIS template. Units are
/// retained exactly as specified rather than silently converted.
pub fn parse_dalton_input(input: &str) -> Result<DaltonInput, String> {
    if input.len() > 16 * 1024 * 1024 {
        return Err(err("input byte limit exceeded"));
    }
    let mut lines = input.lines();
    let mode = field(&mut lines)?.trim();
    let basis = if mode.eq_ignore_ascii_case("BASIS") {
        Some(field(&mut lines)?.to_owned())
    } else if mode.eq_ignore_ascii_case("ATOMBASIS") {
        None
    } else {
        return Err(err("expected BASIS or ATOMBASIS"));
    };
    let title = field(&mut lines)?.to_owned();
    let comment = field(&mut lines)?.to_owned();
    let (type_count, charge, angstrom) = parse_header(field(&mut lines)?)?;
    let mut atom_types = Vec::new();
    let mut total = 0usize;
    for _ in 0..type_count {
        atom_types.push(read_atom_type(&mut lines, basis.is_some(), &mut total)?);
    }
    if lines.any(|s| !s.trim().is_empty()) {
        return Err(err("unsupported trailing content"));
    }
    let output = DaltonInput {
        basis,
        title,
        comment,
        charge,
        angstrom,
        atom_types,
    };
    output.validate()?;
    Ok(output)
}

/// Write the bounded NoSymmetry Cartesian DALTON molecular input profile.
pub fn write_dalton_input(doc: &DaltonInput) -> Result<String, String> {
    doc.validate()?;
    let mut out = match &doc.basis {
        Some(b) => format!("BASIS\n{b}\n"),
        None => "ATOMBASIS\n".to_owned(),
    };
    out.push_str(&format!(
        "{}\n{}\nAtomTypes={} Charge={} NoSymmetry{}\n",
        doc.title,
        doc.comment,
        doc.atom_types.len(),
        doc.charge,
        if doc.angstrom { " Angstrom" } else { "" }
    ));
    for group in &doc.atom_types {
        out.push_str(&format!(
            "Charge={}.0 Atoms={}",
            group.atomic_number,
            group.atoms.len()
        ));
        if let Some(basis) = &group.basis {
            out.push_str(&format!(" Basis={basis}"));
        }
        out.push('\n');
        for atom in &group.atoms {
            out.push_str(&format!(
                "{} {:.17e} {:.17e} {:.17e}\n",
                atom.label, atom.position[0], atom.position[1], atom.position[2]
            ));
        }
    }
    if out.len() > 16 * 1024 * 1024 {
        return Err(err("output byte limit exceeded"));
    }
    Ok(out)
}
