//! Tripos MOL2 format reader and writer.
//!
//! Supports the three mandatory sections of the Tripos MOL2 format:
//! `@<TRIPOS>MOLECULE`, `@<TRIPOS>ATOM`, and `@<TRIPOS>BOND`.
//!
//! Reference: Tripos MOL2 format specification (SYBYL 7.x).

mod atom_index;
/// Bounded diagnostics for loss-prone MOL2 input.
pub mod audit;

use atom_index::{mol2_atom_index, prepare_atom_ids};
use core::fmt::Write as _;

use chematic_core::{
    Atom, AtomIdx, BondIdx, BondOrder, Coords3D, Element, Molecule, MoleculeBuilder, Point3,
};

/// MOL2 has no wedge/parity field. A non-coplanar conformer can still specify
/// tetrahedral configuration; planar depictions and degenerate coordinates
/// must not acquire an arbitrary tag.
pub(crate) fn perceive_mol2_tetrahedral_from_3d(
    mol: &mut Molecule,
    coordinates: &[(f64, f64, f64)],
) {
    let points: Vec<_> = coordinates
        .iter()
        .map(|&(x, y, z)| Point3::new(x, y, z))
        .collect();
    if crate::mol2000::classify_geometry_rank(&points) != crate::mol2000::GeometryRank::ThreeD {
        return;
    }
    crate::mol2000::perceive_tetrahedral_from_3d_mol2(mol, &Coords3D { points });
}

pub(crate) fn perceive_mol2_stereo_from_coordinates(
    mol: &mut Molecule,
    coordinates: &[(f64, f64, f64)],
) {
    perceive_mol2_tetrahedral_from_3d(mol, coordinates);
    chematic_perception::apply_ez_directions_from_3d(mol, coordinates);
}

/// MOL2 carries no implicit-H count or radical field. A record with explicit
/// hydrogen atoms uses its atom/bond inventory as the hydrogen authority;
/// otherwise a valence deficit is indistinguishable from an omitted H and
/// the usual implicit-H rules remain in effect. Apply this before 3D stereo
/// perception so the candidate-center calculation sees the same graph that
/// SMILES output will use.
pub(crate) fn preserve_mol2_explicit_hydrogen_inventory(mol: &mut Molecule) {
    if !mol.atoms().any(|(_, atom)| atom.element == Element::H) {
        return;
    }
    let heavy_atoms: Vec<_> = mol
        .atoms()
        .filter(|(_, atom)| atom.element != Element::H)
        .map(|(idx, _)| idx)
        .collect();
    for idx in heavy_atoms {
        mol.set_hydrogen_count(idx, Some(0));
    }
}

/// Open Babel writes both carboxylate C--O bonds as `ar` when the oxygen type
/// is `O.co2`. A formal -1 charge identifies the single-bonded oxygen; keep
/// the original bond tokens in the source record while projecting the graph.
pub(crate) fn restore_mol2_carboxylate_orders(
    mol: &mut Molecule,
    is_co2_oxygen: impl Fn(AtomIdx) -> bool,
) {
    let corrections: Vec<_> = mol
        .atoms()
        .filter(|(center, atom)| {
            atom.element == Element::C && atom.charge == 0 && mol.degree(*center) == 3
        })
        .filter_map(|(center, _)| {
            let oxygen_bonds: Vec<_> = mol
                .neighbors(center)
                .filter(|&(neighbor, bond)| {
                    is_co2_oxygen(neighbor)
                        && mol.atom(neighbor).element == Element::O
                        && mol.degree(neighbor) == 1
                        && mol.bond(bond).order == BondOrder::Aromatic
                })
                .collect();
            if oxygen_bonds.len() != 2 {
                return None;
            }
            let first = oxygen_bonds[0];
            let second = oxygen_bonds[1];
            if mol.neighbors(center).any(|(_, bond)| {
                bond != first.1 && bond != second.1 && mol.bond(bond).order != BondOrder::Single
            }) {
                return None;
            }
            let first_charge = mol.atom(first.0).charge;
            let second_charge = mol.atom(second.0).charge;
            match (first_charge, second_charge) {
                (-1, 0) => Some((first.1, second.1)),
                (0, -1) => Some((second.1, first.1)),
                _ => None,
            }
        })
        .collect();
    for (single, double) in corrections {
        mol.set_bond_order(single, BondOrder::Single);
        mol.set_bond_order(double, BondOrder::Double);
    }
}

/// One `@<TRIPOS>ATOM` row whose interchange fields are not representable by
/// [`Molecule`]. The vector is index-aligned with [`Mol2Record::molecule`].
#[derive(Debug, Clone, PartialEq)]
pub struct Mol2AtomRecord {
    pub atom_id: u32,
    pub atom_name: String,
    pub atom_type: String,
    pub subst_id: Option<i32>,
    pub subst_name: Option<String>,
    pub partial_charge: Option<f64>,
    pub status_bits: Vec<String>,
}

/// One `@<TRIPOS>BOND` row whose source identifier and status bits are not
/// represented by [`Molecule`]. The vector is index-aligned with its bonds.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Mol2BondRecord {
    pub bond_id: u32,
    pub atom1_id: u32,
    pub atom2_id: u32,
    pub bond_type: String,
    pub status_bits: Vec<String>,
}

/// An untyped Tripos section retained verbatim across a checked MOL2
/// parse/write round trip.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Mol2OpaqueSection {
    pub name: String,
    pub lines: Vec<String>,
}

/// One `UNITY_ATOM_ATTR` group. Unknown attributes remain explicit instead of
/// being dropped while the recognized `charge` attribute feeds `Atom.charge`.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Mol2UnityAtomAttributes {
    pub atom_id: u32,
    pub attributes: Vec<(String, String)>,
}

/// Loss-aware Tripos MOL2 record.
///
/// The ordinary [`parse_mol2`] API remains available for graph-only callers.
/// Interchange code should use this type so atom types, partial charges,
/// residue labels, status bits, and extension sections are not silently lost.
#[derive(Clone)]
pub struct Mol2Record {
    pub molecule: Molecule,
    pub coords: Vec<(f64, f64, f64)>,
    pub name: String,
    pub molecule_type: String,
    pub charge_type: String,
    pub molecule_tail: Vec<String>,
    pub atoms: Vec<Mol2AtomRecord>,
    pub bonds: Vec<Mol2BondRecord>,
    pub duplicate_bonds: Vec<Mol2BondRecord>,
    pub unity_atom_attributes: Vec<Mol2UnityAtomAttributes>,
    pub opaque_sections: Vec<Mol2OpaqueSection>,
}

/// Resource limits for Tripos MOL2 parsing.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Mol2ParseLimits {
    pub max_input_bytes: usize,
    pub max_line_bytes: usize,
    pub max_lines: usize,
    pub max_sections: usize,
    pub max_atoms: usize,
    pub max_bonds: usize,
}

impl Default for Mol2ParseLimits {
    fn default() -> Self {
        Self {
            max_input_bytes: 256 * 1024 * 1024,
            max_line_bytes: 1024 * 1024,
            max_lines: 1_000_000,
            max_sections: 256,
            max_atoms: 1_000_000,
            max_bonds: 2_000_000,
        }
    }
}

// ---------------------------------------------------------------------------
// Error type
// ---------------------------------------------------------------------------

/// Error returned when parsing a Tripos MOL2 file fails.
#[derive(Debug, Clone, PartialEq, Eq)]
#[non_exhaustive]
pub enum Mol2Error {
    /// Required section not found.
    MissingSection(String),
    /// This one-record API received a multi-molecule MOL2 stream.
    MultipleMolecules { count: usize },
    /// An atom line is malformed.
    InvalidAtomLine { line: usize, detail: String },
    /// A bond line is malformed.
    InvalidBondLine { line: usize, detail: String },
    /// Unknown element symbol.
    UnknownElement { symbol: String, line: usize },
    /// The input exceeded a configured resource limit.
    ResourceLimit {
        resource: &'static str,
        actual: usize,
        limit: usize,
    },
}

impl core::fmt::Display for Mol2Error {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        match self {
            Self::MissingSection(s) => write!(f, "MOL2: missing section @<TRIPOS>{s}"),
            Self::MultipleMolecules { count } => write!(
                f,
                "MOL2: this API accepts one molecule, but the input contains {count} MOLECULE sections"
            ),
            Self::InvalidAtomLine { line, detail } => {
                write!(f, "MOL2: invalid atom line {line}: {detail}")
            }
            Self::InvalidBondLine { line, detail } => {
                write!(f, "MOL2: invalid bond line {line}: {detail}")
            }
            Self::UnknownElement { symbol, line } => {
                write!(f, "MOL2: unknown element '{symbol}' at line {line}")
            }
            Self::ResourceLimit {
                resource,
                actual,
                limit,
            } => write!(
                f,
                "MOL2: {resource} has size {actual}, exceeding limit {limit}"
            ),
        }
    }
}

impl std::error::Error for Mol2Error {}

// ---------------------------------------------------------------------------
// Parser helpers
// ---------------------------------------------------------------------------

/// Extract all lines belonging to a named `@<TRIPOS>SECTION` block.
///
/// Returns the (1-based line number, content) pairs starting immediately
/// after the section header, stopping at the next `@<TRIPOS>` header or EOF.
fn section_lines<'a>(lines: &'a [(usize, &'a str)], name: &str) -> Vec<(usize, &'a str)> {
    let header = format!("@<TRIPOS>{name}");
    let mut in_section = false;
    let mut result = Vec::new();
    for &(lineno, line) in lines {
        let trimmed = line.trim();
        if trimmed.eq_ignore_ascii_case(&header) {
            in_section = true;
            continue;
        }
        if in_section {
            if trimmed
                .get(..9)
                .is_some_and(|prefix| prefix.eq_ignore_ascii_case("@<TRIPOS>"))
            {
                break;
            }
            // Skip blank lines and comment lines (starting with #).
            if !trimmed.is_empty() && !trimmed.starts_with('#') {
                result.push((lineno, line));
            }
        }
    }
    result
}

/// Strip a Tripos atom type suffix (e.g. `C.ar` → `C`, `N.am` → `N`, `N.3` → `N`).
fn strip_atom_type(sym: &str) -> &str {
    sym.split('.').next().unwrap_or(sym)
}

pub(crate) fn parse_unity_formal_charges(
    lines: &[(usize, &str)],
) -> Result<
    (
        std::collections::HashMap<u32, i8>,
        Vec<Mol2UnityAtomAttributes>,
    ),
    Mol2Error,
> {
    let mut sections = lines
        .iter()
        .filter(|(_, text)| text.trim().eq_ignore_ascii_case("@<TRIPOS>UNITY_ATOM_ATTR"));
    if let Some((line, _)) = sections.nth(1) {
        return Err(Mol2Error::InvalidAtomLine {
            line: *line,
            detail: "multiple UNITY_ATOM_ATTR sections are unsupported".into(),
        });
    }
    let rows = section_lines(lines, "UNITY_ATOM_ATTR");
    if rows.is_empty() {
        return Ok((std::collections::HashMap::new(), Vec::new()));
    }
    let atom_ids = section_lines(lines, "ATOM")
        .iter()
        .filter_map(|(_, text)| text.split_whitespace().next()?.parse::<u32>().ok())
        .collect::<std::collections::HashSet<_>>();
    let mut charges = std::collections::HashMap::new();
    let mut groups = Vec::new();
    let mut seen_ids = std::collections::HashSet::new();
    let mut cursor = 0usize;
    while cursor < rows.len() {
        let (line_no, header) = rows[cursor];
        let fields = header.split_whitespace().collect::<Vec<_>>();
        if fields.len() != 2 {
            return Err(Mol2Error::InvalidAtomLine {
                line: line_no,
                detail: "UNITY_ATOM_ATTR header must be '<atom_id> <attribute_count>'".into(),
            });
        }
        let atom_id = fields[0]
            .parse::<u32>()
            .map_err(|_| Mol2Error::InvalidAtomLine {
                line: line_no,
                detail: format!("cannot parse UNITY atom_id from '{}'", fields[0]),
            })?;
        let count = fields[1]
            .parse::<usize>()
            .map_err(|_| Mol2Error::InvalidAtomLine {
                line: line_no,
                detail: format!("cannot parse UNITY attribute count from '{}'", fields[1]),
            })?;
        if !seen_ids.insert(atom_id) {
            return Err(Mol2Error::InvalidAtomLine {
                line: line_no,
                detail: format!("duplicate UNITY attribute group for atom_id {atom_id}"),
            });
        }
        cursor += 1;
        if cursor.saturating_add(count) > rows.len() {
            return Err(Mol2Error::InvalidAtomLine {
                line: line_no,
                detail: "UNITY_ATOM_ATTR ends before all declared attributes".into(),
            });
        }
        let mut attributes = Vec::with_capacity(count);
        for &(attribute_line, attribute) in &rows[cursor..cursor + count] {
            let mut parts = attribute.split_whitespace();
            let Some(name) = parts.next() else { continue };
            let value = attribute.trim().get(name.len()..).unwrap_or("").trim();
            attributes.push((name.to_string(), value.to_string()));
            if name.eq_ignore_ascii_case("charge") {
                if atom_id == 0 || !atom_ids.contains(&atom_id) {
                    return Err(Mol2Error::InvalidAtomLine {
                        line: attribute_line,
                        detail: format!(
                            "UNITY charge atom_id {atom_id} does not reference an existing atom"
                        ),
                    });
                }
                let charge = value
                    .parse::<i8>()
                    .map_err(|_| Mol2Error::InvalidAtomLine {
                        line: attribute_line,
                        detail: format!("cannot parse formal charge from '{value}'"),
                    })?;
                if charges.insert(atom_id, charge).is_some() {
                    return Err(Mol2Error::InvalidAtomLine {
                        line: attribute_line,
                        detail: format!("duplicate formal charge for atom_id {atom_id}"),
                    });
                }
            }
        }
        groups.push(Mol2UnityAtomAttributes {
            atom_id,
            attributes,
        });
        cursor += count;
    }
    Ok((charges, groups))
}

fn opaque_sections(lines: &[(usize, &str)]) -> Vec<Mol2OpaqueSection> {
    let mut sections = Vec::new();
    let mut current: Option<Mol2OpaqueSection> = None;
    for &(_, line) in lines {
        let trimmed = line.trim();
        if let Some(name) = trimmed.strip_prefix("@<TRIPOS>") {
            if let Some(section) = current.take() {
                sections.push(section);
            }
            current =
                (!matches!(name, "MOLECULE" | "ATOM" | "BOND" | "UNITY_ATOM_ATTR")).then(|| {
                    Mol2OpaqueSection {
                        name: name.to_string(),
                        lines: Vec::new(),
                    }
                });
        } else if let Some(section) = current.as_mut() {
            section.lines.push(line.to_string());
        }
    }
    if let Some(section) = current {
        sections.push(section);
    }
    sections
}

// ---------------------------------------------------------------------------
// Public API
// ---------------------------------------------------------------------------

/// Parse a Tripos MOL2 string into a `(Molecule, 3D-coordinates)` pair.
///
/// Only the `MOLECULE`, `ATOM`, and `BOND` sections are required; all other
/// sections (SUBSTRUCTURE, SET, …) are silently ignored.
///
/// 3D coordinates are returned as `Vec<(f64, f64, f64)>` aligned with the
/// molecule's atom indices.
#[allow(clippy::type_complexity)]
pub fn parse_mol2(s: &str) -> Result<(Molecule, Vec<(f64, f64, f64)>), Mol2Error> {
    parse_mol2_record(s).map(|record| (record.molecule, record.coords))
}

/// Parse a Tripos MOL2 string with explicit resource limits.
#[allow(clippy::type_complexity)]
pub fn parse_mol2_with_limits(
    s: &str,
    limits: &Mol2ParseLimits,
) -> Result<(Molecule, Vec<(f64, f64, f64)>), Mol2Error> {
    parse_mol2_record_with_limits(s, limits).map(|record| (record.molecule, record.coords))
}

/// Parse a MOL2 string without discarding interchange-only fields.
pub fn parse_mol2_record(s: &str) -> Result<Mol2Record, Mol2Error> {
    parse_mol2_record_with_limits(s, &Mol2ParseLimits::default())
}

struct Mol2Header {
    name: String,
    molecule_type: String,
    charge_type: String,
    tail: Vec<String>,
}

struct Mol2Atoms {
    builder: MoleculeBuilder,
    coords: Vec<(f64, f64, f64)>,
    records: Vec<Mol2AtomRecord>,
    ids: Vec<(u32, AtomIdx)>,
}

struct ParsedMol2Atom {
    atom: Atom,
    coords: (f64, f64, f64),
    record: Mol2AtomRecord,
}

fn mol2_lines<'a>(
    input: &'a str,
    limits: &Mol2ParseLimits,
) -> Result<Vec<(usize, &'a str)>, Mol2Error> {
    if input.len() > limits.max_input_bytes {
        return Err(Mol2Error::ResourceLimit {
            resource: "input bytes",
            actual: input.len(),
            limit: limits.max_input_bytes,
        });
    }
    // Check the line count before allocating a vector for attacker-controlled input.
    let line_count = input.lines().count();
    let constraints = [
        ("lines", line_count, limits.max_lines),
        (
            "line bytes",
            input.lines().map(|line| line.len()).max().unwrap_or(0),
            limits.max_line_bytes,
        ),
        (
            "sections",
            input
                .lines()
                .filter(|line| line.trim_start().starts_with("@<TRIPOS>"))
                .count(),
            limits.max_sections,
        ),
    ];
    if let Some((resource, actual, limit)) = constraints
        .into_iter()
        .find(|(_, actual, limit)| actual > limit)
    {
        return Err(Mol2Error::ResourceLimit {
            resource,
            actual,
            limit,
        });
    }
    let molecule_count = input
        .lines()
        .filter(|line| line.trim().eq_ignore_ascii_case("@<TRIPOS>MOLECULE"))
        .count();
    if molecule_count > 1 {
        return Err(Mol2Error::MultipleMolecules {
            count: molecule_count,
        });
    }
    Ok(input
        .lines()
        .enumerate()
        .map(|(index, line)| (index + 1, line))
        .collect())
}

fn mol2_header(lines: &[(usize, &str)]) -> Result<Mol2Header, Mol2Error> {
    let rows = section_lines(lines, "MOLECULE");
    if rows.is_empty() {
        return Err(Mol2Error::MissingSection("MOLECULE".into()));
    }
    Ok(Mol2Header {
        name: rows
            .first()
            .map(|(_, line)| line.trim().to_owned())
            .unwrap_or_default(),
        molecule_type: rows
            .get(2)
            .map(|(_, line)| line.trim().to_owned())
            .unwrap_or_else(|| "SMALL".to_owned()),
        charge_type: rows
            .get(3)
            .map(|(_, line)| line.trim().to_owned())
            .unwrap_or_else(|| "NO_CHARGES".to_owned()),
        tail: rows
            .iter()
            .skip(4)
            .map(|(_, line)| (*line).to_owned())
            .collect(),
    })
}

fn mol2_symbol(atom_type: &str) -> String {
    let mut chars = strip_atom_type(atom_type).chars();
    chars
        .next()
        .map(|first| first.to_uppercase().collect::<String>() + chars.as_str())
        .unwrap_or_default()
}

/// The element column of an atom: `Du` is the SYBYL dummy atom (`*`).
pub(crate) fn atom_symbol(atom: &Atom) -> &'static str {
    if atom.wildcard {
        "Du"
    } else {
        atom.element.symbol()
    }
}

/// The atom for a capitalised SYBYL element symbol.
pub(crate) fn atom_for_symbol(symbol: &str) -> Option<Atom> {
    if symbol == "Du" {
        let mut dummy = Atom::new(Element::C);
        dummy.wildcard = true;
        return Some(dummy);
    }
    Element::from_symbol(symbol).map(Atom::new)
}

fn parse_mol2_atom(
    number: usize,
    line: &str,
    formal_charges: &std::collections::HashMap<u32, i8>,
) -> Result<ParsedMol2Atom, Mol2Error> {
    let fields = line.split_whitespace().collect::<Vec<_>>();
    if fields.len() < 6 {
        return Err(Mol2Error::InvalidAtomLine {
            line: number,
            detail: format!("expected at least 6 fields, got {}", fields.len()),
        });
    }
    let invalid = |detail| Mol2Error::InvalidAtomLine {
        line: number,
        detail,
    };
    let atom_id = fields[0]
        .parse::<u32>()
        .map_err(|_| invalid(format!("cannot parse atom_id from '{}'", fields[0])))?;
    let coordinate = |index: usize, axis: &str| {
        fields[index]
            .parse::<f64>()
            .map_err(|_| invalid(format!("cannot parse {axis} from '{}'", fields[index])))
    };
    let coords = (
        coordinate(2, "x")?,
        coordinate(3, "y")?,
        coordinate(4, "z")?,
    );
    if !coords.0.is_finite() || !coords.1.is_finite() || !coords.2.is_finite() {
        return Err(invalid("coordinates must be finite".into()));
    }
    let symbol = mol2_symbol(fields[5]);
    let mut atom = atom_for_symbol(&symbol).ok_or(Mol2Error::UnknownElement {
        symbol,
        line: number,
    })?;
    atom.charge = formal_charges
        .get(&atom_id)
        .copied()
        .unwrap_or_else(|| i8::from(fields[5] == "N.4"));
    atom.aromatic = fields[5]
        .split_once('.')
        .is_some_and(|(_, suffix)| suffix.eq_ignore_ascii_case("ar"));
    let partial_charge = fields
        .get(8)
        .map(|value| {
            value
                .parse::<f64>()
                .map_err(|_| invalid(format!("cannot parse partial charge from '{value}'")))
        })
        .transpose()?;
    Ok(ParsedMol2Atom {
        atom,
        coords,
        record: Mol2AtomRecord {
            atom_id,
            atom_name: fields[1].to_owned(),
            atom_type: fields[5].to_owned(),
            subst_id: fields.get(6).and_then(|value| value.parse().ok()),
            subst_name: fields.get(7).map(|value| (*value).to_owned()),
            partial_charge,
            status_bits: fields
                .iter()
                .skip(9)
                .map(|value| (*value).to_owned())
                .collect(),
        },
    })
}

fn parse_mol2_atoms(
    lines: &[(usize, &str)],
    limits: &Mol2ParseLimits,
    formal_charges: &std::collections::HashMap<u32, i8>,
) -> Result<Mol2Atoms, Mol2Error> {
    let rows = section_lines(lines, "ATOM");
    if rows.is_empty() {
        return Err(Mol2Error::MissingSection("ATOM".into()));
    }
    if rows.len() > limits.max_atoms {
        return Err(Mol2Error::ResourceLimit {
            resource: "atom records",
            actual: rows.len(),
            limit: limits.max_atoms,
        });
    }
    let mut parsed = Mol2Atoms {
        builder: MoleculeBuilder::new(),
        coords: Vec::with_capacity(rows.len()),
        records: Vec::with_capacity(rows.len()),
        ids: Vec::with_capacity(rows.len()),
    };
    for (number, line) in rows {
        let atom = parse_mol2_atom(number, line, formal_charges)?;
        let index = parsed.builder.add_atom(atom.atom);
        parsed.ids.push((atom.record.atom_id, index));
        parsed.coords.push(atom.coords);
        parsed.records.push(atom.record);
    }
    prepare_atom_ids(&mut parsed.ids);
    Ok(parsed)
}

fn parse_mol2_bond(
    number: usize,
    line: &str,
    ids: &[(u32, AtomIdx)],
) -> Result<(AtomIdx, AtomIdx, BondOrder, Mol2BondRecord), Mol2Error> {
    let fields = line.split_whitespace().collect::<Vec<_>>();
    if fields.len() < 4 {
        return Err(Mol2Error::InvalidBondLine {
            line: number,
            detail: format!("expected at least 4 fields, got {}", fields.len()),
        });
    }
    let parse_id = |index: usize, label: &str| {
        fields[index]
            .parse::<u32>()
            .map_err(|_| Mol2Error::InvalidBondLine {
                line: number,
                detail: format!("cannot parse {label} from '{}'", fields[index]),
            })
    };
    let bond_id = parse_id(0, "bond_id")?;
    let a1_id = parse_id(1, "origin atom_id")?;
    let a2_id = parse_id(2, "target atom_id")?;
    let order = match fields[3] {
        "1" | "1.5" | "am" => BondOrder::Single,
        "2" => BondOrder::Double,
        "3" => BondOrder::Triple,
        "4" => BondOrder::Quadruple,
        "ar" => BondOrder::Aromatic,
        "un" => BondOrder::QueryAny,
        "du" | "nc" => BondOrder::Zero,
        _ => BondOrder::Single,
    };
    Ok((
        mol2_atom_index(ids, a1_id, number)?,
        mol2_atom_index(ids, a2_id, number)?,
        order,
        Mol2BondRecord {
            bond_id,
            atom1_id: a1_id,
            atom2_id: a2_id,
            bond_type: fields[3].to_owned(),
            status_bits: fields
                .iter()
                .skip(4)
                .map(|value| (*value).to_owned())
                .collect(),
        },
    ))
}

fn add_mol2_bonds(
    lines: &[(usize, &str)],
    limits: &Mol2ParseLimits,
    atoms: &mut Mol2Atoms,
) -> Result<(Vec<Mol2BondRecord>, Vec<Mol2BondRecord>), Mol2Error> {
    let rows = section_lines(lines, "BOND");
    if rows.len() > limits.max_bonds {
        return Err(Mol2Error::ResourceLimit {
            resource: "bond records",
            actual: rows.len(),
            limit: limits.max_bonds,
        });
    }
    let mut bonds = Vec::new();
    let mut duplicates = Vec::new();
    for (number, line) in rows {
        let (source, target, order, record) = parse_mol2_bond(number, line, &atoms.ids)?;
        if atoms.builder.add_bond(source, target, order).is_ok() {
            bonds.push(record);
        } else {
            duplicates.push(record);
        }
    }
    Ok((bonds, duplicates))
}

/// Parse a loss-aware MOL2 record with explicit resource limits.
///
/// If any H atom is present, its explicit atom/bond inventory defines the
/// hydrogen count for all heavy atoms. With no H atoms, normal valence-based
/// implicit-H inference applies. Mixed-H sources are ambiguous in MOL2.
pub fn parse_mol2_record_with_limits(
    s: &str,
    limits: &Mol2ParseLimits,
) -> Result<Mol2Record, Mol2Error> {
    let all_lines = mol2_lines(s, limits)?;
    let header = mol2_header(&all_lines)?;
    let (unity_formal_charges, unity_atom_attributes) = parse_unity_formal_charges(&all_lines)?;
    let mut atoms = parse_mol2_atoms(&all_lines, limits, &unity_formal_charges)?;
    let (bond_records, duplicate_bonds) = add_mol2_bonds(&all_lines, limits, &mut atoms)?;
    let mut molecule = atoms.builder.build();
    preserve_mol2_explicit_hydrogen_inventory(&mut molecule);
    restore_mol2_carboxylate_orders(&mut molecule, |idx| {
        atoms.records[idx.0 as usize]
            .atom_type
            .eq_ignore_ascii_case("O.co2")
    });
    perceive_mol2_stereo_from_coordinates(&mut molecule, &atoms.coords);
    Ok(Mol2Record {
        molecule,
        coords: atoms.coords,
        name: header.name,
        molecule_type: header.molecule_type,
        charge_type: header.charge_type,
        molecule_tail: header.tail,
        atoms: atoms.records,
        bonds: bond_records,
        duplicate_bonds,
        unity_atom_attributes,
        opaque_sections: opaque_sections(&all_lines),
    })
}

/// Write a molecule and its 3D coordinates to Tripos MOL2 format.
///
/// `coords` must have one entry per atom in `mol`.  Missing entries use
/// `(0.0, 0.0, 0.0)`. Finite coordinate values retain binary64 precision.
pub fn write_mol2(mol: &Molecule, coords: &[(f64, f64, f64)]) -> String {
    write_mol2_with_section_order(mol, coords, Mol2SectionOrder::default())
}

/// Write graph output with an explicit section-order compatibility policy.
pub fn write_mol2_with_section_order(
    mol: &Molecule,
    coords: &[(f64, f64, f64)],
    order: Mol2SectionOrder,
) -> String {
    let record = Mol2Record {
        molecule: mol.clone(),
        coords: coords.to_vec(),
        name: "chematic".into(),
        molecule_type: "SMALL".into(),
        charge_type: "NO_CHARGES".into(),
        molecule_tail: Vec::new(),
        atoms: mol
            .atoms()
            .map(|(idx, atom)| Mol2AtomRecord {
                atom_id: idx.0 + 1,
                atom_name: format!("{}{}", atom_symbol(atom), idx.0 + 1),
                atom_type: atom_symbol(atom).to_string(),
                subst_id: Some(1),
                subst_name: Some("LIG".into()),
                partial_charge: Some(0.0),
                status_bits: Vec::new(),
            })
            .collect(),
        bonds: mol
            .bonds()
            .map(|(idx, bond)| Mol2BondRecord {
                bond_id: idx.0 + 1,
                atom1_id: bond.atom1.0 + 1,
                atom2_id: bond.atom2.0 + 1,
                bond_type: bond_type_token(bond.order).to_string(),
                status_bits: Vec::new(),
            })
            .collect(),
        duplicate_bonds: Vec::new(),
        unity_atom_attributes: Vec::new(),
        opaque_sections: Vec::new(),
    };
    write_mol2_record_with_section_order(&record, order)
}

fn bond_type_token(order: BondOrder) -> &'static str {
    match order {
        BondOrder::Zero => "nc",
        BondOrder::Single | BondOrder::Up | BondOrder::Down | BondOrder::Dative => "1",
        BondOrder::Double => "2",
        BondOrder::Triple => "3",
        BondOrder::Aromatic => "ar",
        BondOrder::Quadruple => "4",
        BondOrder::QueryAny
        | BondOrder::QuerySingleOrDouble
        | BondOrder::QuerySingleOrAromatic
        | BondOrder::QueryDoubleOrAromatic => "un",
    }
}

fn mol2_substructure_count(record: &Mol2Record) -> usize {
    record
        .opaque_sections
        .iter()
        .find(|section| section.name.eq_ignore_ascii_case("SUBSTRUCTURE"))
        .map_or(0, |section| {
            section
                .lines
                .iter()
                .filter(|line| !line.trim().is_empty())
                .count()
        })
}

fn write_mol2_header(record: &Mol2Record, out: &mut String) {
    let mol = &record.molecule;
    out.push_str("@<TRIPOS>MOLECULE\n");
    out.push_str(&record.name);
    out.push('\n');
    let _ = writeln!(
        out,
        "{} {} {} 0 0",
        mol.atom_count(),
        mol.bond_count() + record.duplicate_bonds.len(),
        mol2_substructure_count(record)
    );
    out.push_str(&record.molecule_type);
    out.push('\n');
    out.push_str(&record.charge_type);
    out.push('\n');
    for line in &record.molecule_tail {
        out.push_str(line);
        out.push('\n');
    }
    out.push('\n');
}

/// MOL2 real fields are whitespace-delimited, unlike V2000 fixed fields.
/// Keep legacy four-decimal bytes when they already round trip exactly;
/// otherwise use Rust's round-trip decimal spelling, including signed zero.
pub(crate) fn push_mol2_real(out: &mut String, value: f64) {
    let start = out.len();
    crate::mol2000::push_fixed4(out, value, 10);
    if value.is_finite()
        && !out[start..]
            .trim()
            .parse::<f64>()
            .is_ok_and(|parsed| parsed.to_bits() == value.to_bits())
    {
        out.truncate(start);
        let _ = write!(out, "{value:>10}");
    }
}

fn write_mol2_atom(record: &Mol2Record, idx: AtomIdx, out: &mut String) {
    let atom = record.molecule.atom(idx);
    let source = record.atoms.get(idx.0 as usize);
    let atom_id = source.map_or(idx.0 + 1, |row| row.atom_id);
    let atom_name = source
        .map(|row| row.atom_name.as_str())
        .unwrap_or_else(|| atom_symbol(atom));
    let atom_type = source
        .map(|row| row.atom_type.as_str())
        .unwrap_or_else(|| atom_symbol(atom));
    let (x, y, z) = record
        .coords
        .get(idx.0 as usize)
        .copied()
        .unwrap_or((0.0, 0.0, 0.0));
    let subst_id = source.and_then(|row| row.subst_id).unwrap_or(1);
    let subst_name = source
        .and_then(|row| row.subst_name.as_deref())
        .unwrap_or("LIG");
    let partial_charge = source.and_then(|row| row.partial_charge).unwrap_or(0.0);
    let _ = write!(out, "{atom_id:>6} {atom_name:<8} ");
    for value in [x, y, z] {
        push_mol2_real(out, value);
        out.push(' ');
    }
    let _ = write!(out, "{atom_type:<8} {subst_id:>4}  {subst_name:<8} ");
    push_mol2_real(out, partial_charge);
    if let Some(row) = source {
        for status in &row.status_bits {
            out.push(' ');
            out.push_str(status);
        }
    }
    out.push('\n');
}

fn write_mol2_atoms(record: &Mol2Record, out: &mut String) {
    out.push_str("@<TRIPOS>ATOM\n");
    for (idx, _) in record.molecule.atoms() {
        write_mol2_atom(record, idx, out);
    }
}

fn mol2_unity_groups(record: &Mol2Record) -> Vec<Mol2UnityAtomAttributes> {
    let mol = &record.molecule;
    let mut groups = record.unity_atom_attributes.clone();
    for group in &mut groups {
        let Some((_, atom)) = mol.atoms().find(|(idx, _)| {
            record
                .atoms
                .get(idx.0 as usize)
                .is_some_and(|row| row.atom_id == group.atom_id)
        }) else {
            continue;
        };
        if let Some((_, value)) = group
            .attributes
            .iter_mut()
            .find(|(name, _)| name.eq_ignore_ascii_case("charge"))
        {
            *value = atom.charge.to_string();
        } else if atom.charge != 0 {
            group
                .attributes
                .push(("charge".into(), atom.charge.to_string()));
        }
    }
    for (idx, atom) in mol.atoms().filter(|(_, atom)| atom.charge != 0) {
        let atom_id = mol2_atom_id(record, idx);
        if !groups.iter().any(|group| group.atom_id == atom_id) {
            groups.push(Mol2UnityAtomAttributes {
                atom_id,
                attributes: vec![("charge".into(), atom.charge.to_string())],
            });
        }
    }
    groups
}

fn write_mol2_unity(groups: &[Mol2UnityAtomAttributes], out: &mut String) {
    if groups.is_empty() {
        return;
    }
    out.push_str("@<TRIPOS>UNITY_ATOM_ATTR\n");
    for group in groups {
        let _ = writeln!(out, "{} {}", group.atom_id, group.attributes.len());
        for (name, value) in &group.attributes {
            let _ = writeln!(out, "{name} {value}");
        }
    }
}

fn mol2_atom_id(record: &Mol2Record, atom: AtomIdx) -> u32 {
    record
        .atoms
        .get(atom.0 as usize)
        .map_or(atom.0 + 1, |row| row.atom_id)
}

fn write_mol2_bond(record: &Mol2Record, idx: BondIdx, out: &mut String) {
    let bond = record.molecule.bond(idx);
    let source = record.bonds.get(idx.0 as usize);
    let bond_id = source.map_or(idx.0 + 1, |row| row.bond_id);
    let atom1_id = mol2_atom_id(record, bond.atom1);
    let atom2_id = mol2_atom_id(record, bond.atom2);
    let bond_type = source
        .map(|row| row.bond_type.as_str())
        .unwrap_or_else(|| bond_type_token(bond.order));
    let _ = write!(out, "{bond_id:>6} {atom1_id:>6} {atom2_id:>6} {bond_type}");
    if let Some(row) = source {
        for status in &row.status_bits {
            out.push(' ');
            out.push_str(status);
        }
    }
    out.push('\n');
}

fn write_mol2_bonds(record: &Mol2Record, out: &mut String) {
    out.push_str("@<TRIPOS>BOND\n");
    for (idx, _) in record.molecule.bonds() {
        write_mol2_bond(record, idx, out);
    }
    for bond in &record.duplicate_bonds {
        let _ = write!(
            out,
            "{:>6} {:>6} {:>6} {}",
            bond.bond_id, bond.atom1_id, bond.atom2_id, bond.bond_type
        );
        for status in &bond.status_bits {
            out.push(' ');
            out.push_str(status);
        }
        out.push('\n');
    }
}

fn write_mol2_opaque_sections(record: &Mol2Record, out: &mut String) {
    for section in &record.opaque_sections {
        out.push_str("@<TRIPOS>");
        out.push_str(&section.name);
        out.push('\n');
        for line in &section.lines {
            out.push_str(line);
            out.push('\n');
        }
    }
}

/// Serialize a loss-aware MOL2 record, retaining atom types, partial charges,
/// residue fields, status bits, formal-charge attributes, and opaque sections.
/// Finite coordinates and partial charges reparse to the same binary64 bits.
/// This is a numeric guarantee, not validation of arbitrary editable records.
pub fn write_mol2_record(record: &Mol2Record) -> String {
    write_mol2_record_with_section_order(record, Mol2SectionOrder::default())
}

/// Output compatibility policy for editable/generated MOL2 records.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub enum Mol2SectionOrder {
    /// Retain the existing ATOM → UNITY → BOND order. Open Babel 3.2.1 reads
    /// UNITY formal charges only before BOND in the tested graph controls.
    #[default]
    UnityBeforeBonds,
    /// Emit ATOM → BOND → UNITY for readers requiring adjacent core sections
    /// (Open Babel #2350). Open Babel 3.2.1 may ignore these UNITY charges.
    AtomBondAdjacent,
}

/// Serialize an editable record with an explicit section-order policy.
/// All section contents are retained; this does not assign SYBYL atom types
/// or calculate partial charges. Immutable source writers remain separate.
pub fn write_mol2_record_with_section_order(
    record: &Mol2Record,
    order: Mol2SectionOrder,
) -> String {
    let mol = &record.molecule;
    let mut out = String::with_capacity(
        256 + mol.atom_count().saturating_mul(96) + mol.bond_count().saturating_mul(32),
    );
    write_mol2_header(record, &mut out);
    write_mol2_atoms(record, &mut out);
    if order == Mol2SectionOrder::UnityBeforeBonds {
        write_mol2_unity(&mol2_unity_groups(record), &mut out);
    }
    write_mol2_bonds(record, &mut out);
    if order == Mol2SectionOrder::AtomBondAdjacent {
        write_mol2_unity(&mol2_unity_groups(record), &mut out);
    }
    write_mol2_opaque_sections(record, &mut out);
    out
}

// ---------------------------------------------------------------------------
// Tests
// ---------------------------------------------------------------------------

#[cfg(test)]
mod tests {
    use super::*;

    const ETHANOL_MOL2: &str = "\
@<TRIPOS>MOLECULE
ethanol
 3 2 0 0 0
SMALL
GASTEIGER

@<TRIPOS>ATOM
      1 C1          0.0000    0.0000    0.0000 C.3     1  LIG1        0.0000
      2 C2          1.5000    0.0000    0.0000 C.3     1  LIG1        0.0000
      3 O1          3.0000    0.0000    0.0000 O.3     1  LIG1       -0.3940
@<TRIPOS>BOND
     1     1     2    1
     2     2     3    1
";

    #[test]
    fn test_parse_mol2_atom_count() {
        let (mol, coords) = parse_mol2(ETHANOL_MOL2).unwrap();
        assert_eq!(mol.atom_count(), 3);
        assert_eq!(mol.bond_count(), 2);
        assert_eq!(coords.len(), 3);
    }

    #[test]
    fn test_parse_mol2_coords() {
        let (_, coords) = parse_mol2(ETHANOL_MOL2).unwrap();
        assert!((coords[0].0 - 0.0).abs() < 1e-4);
        assert!((coords[1].0 - 1.5).abs() < 1e-4);
        assert!((coords[2].0 - 3.0).abs() < 1e-4);
    }

    #[test]
    fn test_parse_mol2_elements() {
        let (mol, _) = parse_mol2(ETHANOL_MOL2).unwrap();
        assert_eq!(mol.atom(AtomIdx(0)).element.symbol(), "C");
        assert_eq!(mol.atom(AtomIdx(1)).element.symbol(), "C");
        assert_eq!(mol.atom(AtomIdx(2)).element.symbol(), "O");
    }

    #[test]
    fn test_write_mol2_roundtrip() {
        let (mol, coords) = parse_mol2(ETHANOL_MOL2).unwrap();
        let written = write_mol2(&mol, &coords);
        let (mol2, coords2) = parse_mol2(&written).unwrap();
        assert_eq!(mol.atom_count(), mol2.atom_count());
        assert_eq!(mol.bond_count(), mol2.bond_count());
        // Coordinates should survive round-trip.
        for (a, b) in coords.iter().zip(coords2.iter()) {
            assert!((a.0 - b.0).abs() < 0.01);
            assert!((a.1 - b.1).abs() < 0.01);
            assert!((a.2 - b.2).abs() < 0.01);
        }
    }

    #[test]
    fn partial_charge_is_not_guessed_as_formal_charge() {
        let input = ETHANOL_MOL2.replace("-0.3940", "-0.7500");
        let record = parse_mol2_record(&input).unwrap();
        assert_eq!(record.molecule.atom(AtomIdx(2)).charge, 0);
        assert_eq!(record.atoms[2].partial_charge, Some(-0.75));
    }

    #[test]
    fn record_roundtrip_preserves_interchange_fields() {
        let input = ETHANOL_MOL2.replace(
            "@<TRIPOS>BOND",
            "@<TRIPOS>SUBSTRUCTURE\n     1 LIG1        1 RESIDUE\n@<TRIPOS>BOND",
        );
        let record = parse_mol2_record(&input).unwrap();
        assert_eq!(record.name, "ethanol");
        assert_eq!(record.molecule_type, "SMALL");
        assert_eq!(record.charge_type, "GASTEIGER");
        assert_eq!(record.atoms[0].atom_name, "C1");
        assert_eq!(record.atoms[0].atom_type, "C.3");
        assert_eq!(record.atoms[2].partial_charge, Some(-0.394));
        assert_eq!(record.atoms[0].subst_name.as_deref(), Some("LIG1"));
        assert_eq!(record.opaque_sections[0].name, "SUBSTRUCTURE");

        let rewritten = write_mol2_record(&record);
        let reparsed = parse_mol2_record(&rewritten).unwrap();
        assert_eq!(reparsed.name, record.name);
        assert_eq!(reparsed.molecule_type, record.molecule_type);
        assert_eq!(reparsed.charge_type, record.charge_type);
        assert_eq!(reparsed.atoms, record.atoms);
        assert_eq!(reparsed.bonds, record.bonds);
        assert_eq!(reparsed.opaque_sections, record.opaque_sections);
    }

    #[test]
    fn unity_formal_charge_is_distinct_from_partial_charge() {
        let input = "@<TRIPOS>MOLECULE\nammonium\n 1 0 0 0 0\nSMALL\nGASTEIGER\n\n@<TRIPOS>ATOM\n      1 N 0.0 0.0 0.0 N.4 1 UNL1 0.2500\n@<TRIPOS>UNITY_ATOM_ATTR\n1 2\ncharge 1\ncolor red\n@<TRIPOS>BOND\n";
        let record = parse_mol2_record(input).unwrap();
        assert_eq!(record.molecule.atom(AtomIdx(0)).charge, 1);
        assert_eq!(record.atoms[0].partial_charge, Some(0.25));
        assert_eq!(
            record.unity_atom_attributes[0].attributes[1],
            ("color".into(), "red".into())
        );

        let reparsed = parse_mol2_record(&write_mol2_record(&record)).unwrap();
        assert_eq!(reparsed.molecule.atom(AtomIdx(0)).charge, 1);
        assert_eq!(reparsed.atoms[0].partial_charge, Some(0.25));
        assert_eq!(reparsed.unity_atom_attributes, record.unity_atom_attributes);
    }

    #[test]
    fn duplicate_bond_rows_are_retained_for_same_format_rewrite() {
        let input = "@<TRIPOS>MOLECULE\nduplicate\n 2 2 0 0 0\nSMALL\nNO_CHARGES\n\n@<TRIPOS>ATOM\n1 C1 0 0 0 C.3 1 LIG 0\n2 C2 1 0 0 C.3 1 LIG 0\n@<TRIPOS>BOND\n1 1 2 1\n2 1 2 1 DUP\n";
        let record = parse_mol2_record(input).unwrap();
        assert_eq!(record.molecule.bond_count(), 1);
        assert_eq!(record.duplicate_bonds.len(), 1);
        let reparsed = parse_mol2_record(&write_mol2_record(&record)).unwrap();
        assert_eq!(reparsed.molecule.bond_count(), 1);
        assert_eq!(reparsed.duplicate_bonds, record.duplicate_bonds);
    }

    #[test]
    fn aromatic_atom_type_sets_aromatic_atom_state() {
        let record = parse_mol2_record(
            "@<TRIPOS>MOLECULE\nbenzene-fragment\n 2 1 0 0 0\nSMALL\nNO_CHARGES\n\n@<TRIPOS>ATOM\n1 C1 0 0 0 C.ar 1 BNZ 0\n2 C2 1 0 0 C.ar 1 BNZ 0\n@<TRIPOS>BOND\n1 1 2 ar\n",
        )
        .unwrap();
        assert!(record.molecule.atom(AtomIdx(0)).aromatic);
        assert!(record.molecule.atom(AtomIdx(1)).aromatic);
    }

    #[test]
    fn shared_mol2_roundtrip_contract_matches() {
        let document: serde_json::Value = serde_json::from_str(include_str!(concat!(
            env!("CARGO_MANIFEST_DIR"),
            "/../../validation/cross_binding_contract.json"
        )))
        .expect("contract JSON");
        let contract = &document["mol2_contract"];
        let (mol, coords) = parse_mol2(contract["input"].as_str().unwrap()).unwrap();
        let serialized = write_mol2(&mol, &coords);
        let (roundtripped, _) = parse_mol2(&serialized).unwrap();
        assert_eq!(
            roundtripped.atom_count(),
            contract["expected"]["atom_count"]
        );
        assert_eq!(
            roundtripped.bond_count(),
            contract["expected"]["bond_count"]
        );
    }

    #[test]
    fn test_aromatic_bond_type() {
        let benzene_mol2 = "\
@<TRIPOS>MOLECULE
benzene
 6 6 0 0 0
SMALL
GASTEIGER

@<TRIPOS>ATOM
      1 C1  0.0000  1.4000  0.0000 C.ar  1  BNZ  0.0000
      2 C2  1.2124  0.7000  0.0000 C.ar  1  BNZ  0.0000
      3 C3  1.2124 -0.7000  0.0000 C.ar  1  BNZ  0.0000
      4 C4  0.0000 -1.4000  0.0000 C.ar  1  BNZ  0.0000
      5 C5 -1.2124 -0.7000  0.0000 C.ar  1  BNZ  0.0000
      6 C6 -1.2124  0.7000  0.0000 C.ar  1  BNZ  0.0000
@<TRIPOS>BOND
     1     1     2   ar
     2     2     3   ar
     3     3     4   ar
     4     4     5   ar
     5     5     6   ar
     6     6     1   ar
";
        let (mol, _) = parse_mol2(benzene_mol2).unwrap();
        assert_eq!(mol.atom_count(), 6);
        assert_eq!(mol.bond_count(), 6);
        // All bonds should be aromatic.
        for (_, bond) in mol.bonds() {
            assert_eq!(bond.order, BondOrder::Aromatic);
        }
    }

    #[test]
    fn amide_bond_type_is_single_and_keeps_its_source_token() {
        let input = ETHANOL_MOL2.replace("2     2     3    1", "2     2     3    am");
        let (mol, _) = parse_mol2(&input).unwrap();
        assert_eq!(mol.bonds().nth(1).unwrap().1.order, BondOrder::Single);
        let record = parse_mol2_record(&input).unwrap();
        assert_eq!(record.bonds[1].bond_type, "am");
    }

    #[test]
    fn test_missing_atom_section() {
        let bad = "@<TRIPOS>MOLECULE\nbad\n";
        assert!(parse_mol2(bad).is_err());
    }

    #[test]
    fn multi_molecule_stream_is_a_typed_refusal() {
        let input = format!("{ETHANOL_MOL2}{ETHANOL_MOL2}");
        assert!(matches!(
            parse_mol2_record(&input),
            Err(Mol2Error::MultipleMolecules { count: 2 })
        ));
    }

    #[test]
    fn bounded_parser_rejects_input_and_line_limits() {
        assert!(matches!(
            parse_mol2_with_limits(
                ETHANOL_MOL2,
                &Mol2ParseLimits {
                    max_input_bytes: 8,
                    ..Default::default()
                }
            ),
            Err(Mol2Error::ResourceLimit {
                resource: "input bytes",
                ..
            })
        ));
        let long_line = format!("{}\n", "x".repeat(32));
        assert!(matches!(
            parse_mol2_with_limits(
                &long_line,
                &Mol2ParseLimits {
                    max_line_bytes: 16,
                    ..Default::default()
                }
            ),
            Err(Mol2Error::ResourceLimit {
                resource: "line bytes",
                ..
            })
        ));
    }

    #[test]
    fn bounded_parser_rejects_atom_and_bond_limits() {
        assert!(matches!(
            parse_mol2_with_limits(
                ETHANOL_MOL2,
                &Mol2ParseLimits {
                    max_atoms: 2,
                    ..Default::default()
                }
            ),
            Err(Mol2Error::ResourceLimit {
                resource: "atom records",
                ..
            })
        ));
        assert!(matches!(
            parse_mol2_with_limits(
                ETHANOL_MOL2,
                &Mol2ParseLimits {
                    max_bonds: 1,
                    ..Default::default()
                }
            ),
            Err(Mol2Error::ResourceLimit {
                resource: "bond records",
                ..
            })
        ));
    }
}
