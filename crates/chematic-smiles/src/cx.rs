//! Minimal CXSMILES/CXSMARTS metadata support.
//!
//! This module preserves the CX fields that are commonly lost during ordinary
//! SMILES round-trips: atom labels, atom properties, atom radicals, and
//! zero-order bonds (`Z:`) and coordinate bonds (`C:`). The molecular graph remains a normal [`Molecule`];
//! CX-only atom metadata is carried by [`CxSmiles`].

use chematic_core::{AtomIdx, BondIdx, BondOrder, Molecule, Point3, StereoGroup, StereoGroupKind};
use chematic_perception::atropisomer::{AtropFrame, Wedge, detect_atropisomers};
use std::collections::{HashMap, HashSet};

mod atom_validation;
mod atom_values;
mod block_fields;
mod bond_validation;
mod constraints;
pub use atom_validation::cx_validate_atom_metadata;
pub use bond_validation::cx_validate_bond_fields;
mod dative;
mod geometry;
mod known_fields;
pub use atom_values::cx_atom_values;
pub use geometry::{write_cxsmiles_with_atom_values, write_cxsmiles_with_geometry};
pub use known_fields::cx_validate_known_fields;

use crate::{SmilesError, parse, write_with_atom_order};

/// One CX atom property entry.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct CxAtomProp {
    /// Atom index in molecule atom order.
    pub atom: AtomIdx,
    /// Property key.
    pub key: String,
    /// Property value.
    pub value: String,
}

/// A directional CX wedge, with source atom and bond indices.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct CxWedge {
    pub atom: AtomIdx,
    pub bond: BondIdx,
    pub up: bool,
}

/// A parsed CXSMILES molecule plus selected CX metadata.
/// Molfile atom values (`$_AV`) are not stored here; use `cx_atom_values` and
/// `write_cxsmiles_with_atom_values` to retain them in checked output.
pub struct CxSmiles {
    /// Parsed molecular graph.
    pub mol: Molecule,
    /// Optional atom labels indexed by atom order.
    pub atom_labels: Vec<Option<String>>,
    /// Atom property triples.
    pub atom_props: Vec<CxAtomProp>,
    /// Optional radical class indexed by atom order.
    pub atom_radicals: Vec<Option<u8>>,
    /// Bond indices (0-based) marked as "wavy" in the input.
    ///
    /// Accepts RDKit `|w:atom.bond,...|` and legacy `|w:bond,...|` syntax.
    /// The start atom is not retained. Adjacent double bonds are marked as
    /// explicitly unspecified in the molecular graph.
    /// The existing writer emits legacy bond-only syntax and does not promise
    /// a lossless round trip of wavy bond origins or reordered bond indices.
    pub wavy_bonds: Vec<BondIdx>,
}

impl CxSmiles {
    fn new(mol: Molecule) -> Self {
        let n = mol.atom_count();
        Self {
            mol,
            atom_labels: vec![None; n],
            atom_props: Vec::new(),
            atom_radicals: vec![None; n],
            wavy_bonds: Vec::new(),
        }
    }

    /// Return the `_AP<n>` identifier for a degree-one wildcard atom.
    ///
    /// This identifies a marked attachment point; it deliberately does not
    /// claim that the point can be collapsed into an MDL attachment position.
    /// In particular, the numeric suffix is an application identifier, not an
    /// `ATTCHPT` position.
    pub fn marked_attachment_point(&self, atom: AtomIdx) -> Option<u32> {
        let atom_index = atom.0 as usize;
        let label = self.atom_labels.get(atom_index)?.as_deref()?;
        if !self.mol.atom(atom).wildcard || self.mol.neighbors(atom).count() != 1 {
            return None;
        }
        attachment_point_label_number(label)
    }
}

/// Parse a complete positive `_AP<n>` attachment-point label.
///
/// A label with a missing suffix, zero, sign, whitespace, non-digit content, or
/// a value outside `u32` is not an attachment-point identifier. This is only a
/// syntactic identity helper; it does not decide whether an atom is eligible
/// for a lossy collapse operation.
pub fn attachment_point_label_number(label: &str) -> Option<u32> {
    let suffix = label.strip_prefix("_AP")?;
    if suffix.is_empty() || !suffix.bytes().all(|byte| byte.is_ascii_digit()) {
        return None;
    }
    let number = suffix.parse::<u32>().ok()?;
    (number > 0).then_some(number)
}

/// Parse a CXSMILES string.
///
/// Unknown CX fields are ignored so that newer RDKit CX blocks remain readable.
pub fn parse_cxsmiles(input: &str) -> Result<CxSmiles, SmilesError> {
    parse_cxsmiles_with_wavy_origins(input).map(|(cx, _)| cx)
}

/// Parse CXSMILES and return the start atom of each wavy bond in input order.
/// Legacy bond-only declarations have no recorded start atom and yield `None`.
pub fn parse_cxsmiles_with_wavy_origins(
    input: &str,
) -> Result<(CxSmiles, Vec<Option<AtomIdx>>), SmilesError> {
    let (base, cx) = split_cx(input);
    let mut cxmol = CxSmiles::new(parse(base.trim())?);
    let mut origins = Vec::new();
    if let Some(cx) = cx {
        parse_cx_block(cx, &mut cxmol, &mut origins);
    }
    Ok((cxmol, origins))
}

/// Write a CXSMILES string, including supported CX fields when present.
/// If bond-index mapping fails, this legacy infallible writer retains the
/// source indices. Use `write_cxsmiles_bond_indices_checked` to detect that.
pub fn write_cxsmiles(cx: &CxSmiles) -> String {
    write_cxsmiles_inner(cx, false).expect("unchecked CX writer is infallible")
}

/// Write CXSMILES while rejecting an unresolvable bond-index mapping.
/// This checks only bond-index mapping, not loss of unsupported CX metadata.
/// Wavy entries use the legacy bond-only form, not RDKit atom.bond pairs.
pub fn write_cxsmiles_bond_indices_checked(cx: &CxSmiles) -> Result<String, &'static str> {
    write_cxsmiles_inner(cx, true)
}

fn write_cxsmiles_inner(cx: &CxSmiles, checked: bool) -> Result<String, &'static str> {
    let (mut base, order) = write_with_atom_order(&cx.mol);
    let mut inverse = vec![0usize; order.len()];
    for (position, atom) in order.iter().enumerate() {
        inverse[atom.0 as usize] = position;
    }
    let mut fields = Vec::new();

    if cx.atom_labels.iter().any(|label| label.is_some()) {
        let labels = order
            .iter()
            .map(|atom| {
                cx.atom_labels
                    .get(atom.0 as usize)
                    .and_then(|v| v.as_deref())
                    .unwrap_or("")
            })
            .map(escape_cx_value)
            .collect::<Vec<_>>()
            .join(";");
        fields.push(format!("${labels}$"));
    }

    if !cx.atom_props.is_empty() {
        let props = cx
            .atom_props
            .iter()
            .map(|p| {
                format!(
                    "{}.{}.{}",
                    inverse
                        .get(p.atom.0 as usize)
                        .copied()
                        .unwrap_or(p.atom.0 as usize),
                    escape_cx_value(&p.key),
                    escape_cx_value(&p.value)
                )
            })
            .collect::<Vec<_>>()
            .join(":");
        fields.push(format!("atomProp:{props}"));
    }

    for class in 1..=7u8 {
        let atoms = order
            .iter()
            .enumerate()
            .filter_map(|(i, atom)| {
                (cx.atom_radicals.get(atom.0 as usize) == Some(&Some(class)))
                    .then_some(i.to_string())
            })
            .collect::<Vec<_>>();
        if !atoms.is_empty() {
            fields.push(format!("^{class}:{}", atoms.join(",")));
        }
    }

    // Bond indices in CX refer to the parsed output order, which can differ
    // from the source graph's insertion order after DFS or ring closures.
    // The legacy API is infallible; retain its previous indices if the
    // generated SMILES cannot be reparsed or mapped unambiguously.
    if checked
        && cx
            .wavy_bonds
            .iter()
            .any(|b| b.0 as usize >= cx.mol.bond_count())
    {
        return Err("invalid CX wavy bond index");
    }
    let source_zero_bonds: Vec<_> = cx
        .mol
        .bonds()
        .filter_map(|(index, bond)| (bond.order == BondOrder::Zero).then_some(index))
        .collect();
    let needs_bond_mapping = !cx.wavy_bonds.is_empty() || !source_zero_bonds.is_empty();
    let bond_order = if needs_bond_mapping {
        let mapping = cx_emitted_bond_indices(&cx.mol, &base, &order);
        if checked && mapping.is_none() {
            return Err("cannot map emitted CX bond indices");
        }
        mapping
    } else {
        None
    };
    let emitted_index = |bond: BondIdx| {
        bond_order
            .as_ref()
            .and_then(|map| map.get(bond.0 as usize))
            .copied()
            .unwrap_or(bond.0)
    };
    let zero_bonds = source_zero_bonds
        .into_iter()
        .map(|bidx| emitted_index(bidx).to_string())
        .collect::<Vec<_>>();
    if !zero_bonds.is_empty() {
        fields.push(format!("Z:{}", zero_bonds.join(",")));
    }

    if !cx.wavy_bonds.is_empty() {
        let indices = cx
            .wavy_bonds
            .iter()
            .map(|&bidx| emitted_index(bidx).to_string())
            .collect::<Vec<_>>()
            .join(",");
        fields.push(format!("w:{indices}"));
    }

    if !fields.is_empty() {
        base.push_str(" |");
        base.push_str(&fields.join(","));
        base.push('|');
    }
    Ok(base)
}

/// Map source bond indices to the bond indices assigned by parsing output.
fn cx_emitted_bond_indices(mol: &Molecule, base: &str, atoms: &[AtomIdx]) -> Option<Vec<u32>> {
    let parsed = parse(base).ok()?;
    if atoms.len() != mol.atom_count()
        || parsed.atom_count() != mol.atom_count()
        || parsed.bond_count() != mol.bond_count()
    {
        return None;
    }
    let key = |a: AtomIdx, b: AtomIdx| (a.0.min(b.0), a.0.max(b.0));
    let mut originals = HashMap::new();
    for (index, bond) in mol.bonds() {
        if originals
            .insert(key(bond.atom1, bond.atom2), index)
            .is_some()
        {
            return None;
        }
    }
    let mut mapping = vec![None; mol.bond_count()];
    for (output, bond) in parsed.bonds() {
        let a = *atoms.get(bond.atom1.0 as usize)?;
        let b = *atoms.get(bond.atom2.0 as usize)?;
        let source = originals.get(&key(a, b))?;
        let entry = mapping.get_mut(source.0 as usize)?;
        if entry.replace(output.0).is_some() {
            return None;
        }
    }
    mapping.into_iter().collect()
}

/// Write retained wavy start atoms as RDKit `w:atom.bond` pairs.
///
/// The origins must correspond to `wavy_bonds` and still be endpoints of
/// those bonds. This checked writer rejects direct double-bond waves,
/// enhanced stereo groups and atropisomers because it cannot preserve
/// them losslessly. Coordinates and unrecognized input fields are not stored
/// by `CxSmiles`. The caller must keep indices aligned after graph edits.
pub fn write_cxsmiles_with_wavy_origins(
    cx: &CxSmiles,
    origins: &[Option<AtomIdx>],
) -> Result<String, &'static str> {
    if !cx.mol.stereo_groups().is_empty() {
        return Err("legacy wavy writer does not preserve stereo groups");
    }
    write_cxsmiles_with_coordinates(cx, origins, None)
}

/// Write retained coordinates and wavy origins in emitted atom order.
/// Coordinates must match the current graph and contain only finite values.
pub fn write_cxsmiles_with_coordinates(
    cx: &CxSmiles,
    origins: &[Option<AtomIdx>],
    coordinates: Option<&[Point3]>,
) -> Result<String, &'static str> {
    write_cxsmiles_with_geometry(cx, origins, coordinates, &[])
}

fn split_cx(input: &str) -> (&str, Option<&str>) {
    let trimmed = input.trim();
    if let Some(start) = trimmed.find('|')
        && let Some(end_rel) = trimmed[start + 1..].find('|')
    {
        let end = start + 1 + end_rel;
        return (&trimmed[..start], Some(&trimmed[start + 1..end]));
    }
    (trimmed, None)
}

fn parse_cx_block(cx: &str, out: &mut CxSmiles, origins: &mut Vec<Option<AtomIdx>>) {
    // Track the "active" multi-value prefix so that bare numeric tokens produced
    // when split_cx_fields splits `w:0,2` → `["w:0", "2"]` are attributed to the
    // correct handler (wavy bonds, radicals or zero bonds).
    let mut last_mv: Option<char> = None;
    let mut current_radical: Option<u8> = None;
    // Enhanced stereo groups in order of first appearance; fields with the
    // same type and number are one group (RDKit merges them too).
    let mut groups: Vec<(StereoGroupKind, Vec<AtomIdx>)> = Vec::new();
    let mut current_group: Option<usize> = None;
    // `wU:atom.bond` / `wD:atom.bond`: wedges RDKit reads atropisomers from.
    let mut wedges: Vec<(AtomIdx, BondIdx, Wedge)> = Vec::new();
    let mut unknown_centers = HashSet::new();
    let mut configurations = Vec::new();
    let mut current_configuration = None;

    for field in split_cx_fields(cx) {
        if constraints::parse_field(&field, &mut current_configuration, &mut configurations) {
            last_mv = None;
            continue;
        }
        if dative::parse_field(&field, &mut last_mv, &mut out.mol) {
            continue;
        }
        if let Some((wedge, rest)) = wedge_field(&field) {
            push_wedge(rest, wedge, &mut wedges, &out.mol);
            last_mv = Some(if wedge == Wedge::Up { 'U' } else { 'D' });
            continue;
        }
        if let Some(wedge @ (Wedge::Up | Wedge::Down)) = match last_mv {
            Some('U') => Some(Wedge::Up),
            Some('D') => Some(Wedge::Down),
            _ => None,
        } && is_atom_bond_pair(&field)
        {
            push_wedge(&field, wedge, &mut wedges, &out.mol);
            continue;
        }
        if last_mv == Some('w') && is_atom_bond_pair(&field) {
            parse_wavy_bonds(&field, out, &mut unknown_centers, origins);
            continue;
        }
        if let Some((kind, rest)) = stereo_group_field(&field) {
            let pos = groups
                .iter()
                .position(|(k, _)| *k == kind)
                .unwrap_or_else(|| {
                    groups.push((kind, Vec::new()));
                    groups.len() - 1
                });
            push_group_atom(rest, &mut groups[pos].1, out.mol.atom_count());
            current_group = Some(pos);
            last_mv = Some('g');
            continue;
        }
        if last_mv == Some('g') && block_fields::is_digit_token(&field) {
            if let Some(pos) = current_group {
                push_group_atom(field.trim(), &mut groups[pos].1, out.mol.atom_count());
            }
            continue;
        }
        if field.starts_with('$') && field.ends_with('$') {
            parse_cx_dollar_field(&field, out);
            last_mv = None;
        } else if let Some(rest) = field.strip_prefix("atomProp:") {
            parse_atom_props(rest, out);
            last_mv = None;
        } else if let Some(rest) = field.strip_prefix('Z').and_then(|s| s.strip_prefix(':')) {
            parse_zero_bonds(rest, out);
            last_mv = Some('Z');
        } else if let Some(rest) = field.strip_prefix('w').and_then(|s| s.strip_prefix(':')) {
            parse_wavy_bonds(rest, out, &mut unknown_centers, origins);
            last_mv = Some('w');
        } else if let Some(rest) = field.strip_prefix('^') {
            current_radical = parse_radicals(rest, out);
            last_mv = current_radical.map(|_| 'r');
        } else if block_fields::is_digit_token(&field) {
            // Bare digit token — continuation of a split multi-value field.
            // split_cx_fields splits `w:0,2` at the comma, yielding `["w:0","2"]`.
            match last_mv {
                Some('w') => parse_wavy_bonds(field.trim(), out, &mut unknown_centers, origins),
                Some('Z') => parse_zero_bonds(field.trim(), out),
                Some('r') => {
                    if let Some(class) = current_radical {
                        parse_radical_atom(class, field.trim(), out);
                    }
                }
                _ => last_mv = None,
            }
        } else {
            last_mv = None;
        }
    }
    constraints::apply_radicals(&mut out.mol, &out.atom_radicals);
    constraints::apply_configurations(&mut out.mol, &configurations);
    block_fields::apply_cx_stereo_groups(out, groups, &unknown_centers);
    mark_cx_wavy_double_bonds(out);
    let coords = parse_coordinates(cx, out.mol.atom_count());
    perceive_cx_atropisomers(&mut out.mol, &wedges, coords.as_deref());
}

fn mark_cx_wavy_double_bonds(out: &mut CxSmiles) {
    let mut unknown_doubles = Vec::new();
    for &wavy in &out.wavy_bonds {
        let bond = out.mol.bond(wavy);
        if bond.order == BondOrder::Double {
            unknown_doubles.push(wavy);
        } else if matches!(
            bond.order,
            BondOrder::Single | BondOrder::Up | BondOrder::Down | BondOrder::Aromatic
        ) {
            for end in [bond.atom1, bond.atom2] {
                unknown_doubles.extend(out.mol.neighbors(end).filter_map(|(_, idx)| {
                    (out.mol.bond(idx).order == BondOrder::Double).then_some(idx)
                }));
            }
        }
    }
    for bond in unknown_doubles {
        out.mol.set_bond_stereo_unspecified(bond);
    }
}

/// A `wU:` or `wD:` field: its wedge kind and the first `atom.bond` text.
fn wedge_field(field: &str) -> Option<(Wedge, &str)> {
    if let Some(rest) = field.strip_prefix("wU:") {
        Some((Wedge::Up, rest))
    } else {
        field.strip_prefix("wD:").map(|rest| (Wedge::Down, rest))
    }
}

fn is_atom_bond_pair(field: &str) -> bool {
    field.split_once('.').is_some_and(|(a, b)| {
        [a, b]
            .iter()
            .all(|t| !t.is_empty() && t.bytes().all(|c| c.is_ascii_digit()))
    })
}

/// Record one `atom.bond` wedge. As RDKit, the atom must be an end of the
/// bond (it becomes the wedge's start), and a bond is wedged once.
fn push_wedge(
    text: &str,
    wedge: Wedge,
    wedges: &mut Vec<(AtomIdx, BondIdx, Wedge)>,
    mol: &Molecule,
) {
    let Some((atom, bond)) = text.trim().split_once('.') else {
        return;
    };
    let (Ok(atom), Ok(bond)) = (atom.parse::<u32>(), bond.parse::<u32>()) else {
        return;
    };
    if bond as usize >= mol.bond_count() || wedges.iter().any(|w| w.1 == BondIdx(bond)) {
        return;
    }
    let b = mol.bond(BondIdx(bond));
    if b.atom1 == AtomIdx(atom) || b.atom2 == AtomIdx(atom) {
        wedges.push((AtomIdx(atom), BondIdx(bond), wedge));
    }
}

/// Verify that group membership in the input survived CX parsing.
/// Invalid atoms and members removed because of wavy markers are rejected.
pub fn cx_validate_stereo_groups(input: &str, mol: &Molecule) -> Result<(), &'static str> {
    let (_, Some(cx)) = split_cx(input) else {
        return Ok(());
    };
    let mut groups: Vec<(StereoGroupKind, Vec<AtomIdx>)> = Vec::new();
    let mut active: Option<usize> = None;
    for field in split_cx_fields(cx) {
        let atom = if let Some((kind, rest)) = stereo_group_field(&field) {
            let index = groups
                .iter()
                .position(|(k, _)| *k == kind)
                .unwrap_or_else(|| {
                    groups.push((kind, Vec::new()));
                    groups.len() - 1
                });
            active = Some(index);
            Some(rest)
        } else if active.is_some() && !field.is_empty() && field.bytes().all(|b| b.is_ascii_digit())
        {
            Some(field.as_str())
        } else {
            active = None;
            None
        };
        if let Some(atom) = atom {
            let index: u32 = atom.parse().map_err(|_| "invalid CX stereo group atom")?;
            if index as usize >= mol.atom_count() {
                return Err("invalid CX stereo group atom");
            }
            groups[active.expect("set above")].1.push(AtomIdx(index));
        }
    }
    let expected: Vec<_> = groups
        .into_iter()
        .map(|(kind, atoms)| StereoGroup::new(kind, atoms))
        .collect();
    if expected != mol.stereo_groups() {
        return Err("CX stereo group membership was not preserved");
    }
    Ok(())
}

/// Parse CX wedge start atoms and bonds strictly, rejecting malformed or duplicate entries.
pub fn cx_wedges(input: &str, mol: &Molecule) -> Result<Vec<CxWedge>, &'static str> {
    let (_, Some(cx)) = split_cx(input) else {
        return Ok(Vec::new());
    };
    let mut output = Vec::new();
    let mut seen = HashSet::new();
    let mut active: Option<bool> = None;
    for field in split_cx_fields(cx) {
        let pair = if let Some(value) = field.strip_prefix("wU:") {
            active = Some(true);
            Some(value)
        } else if let Some(value) = field.strip_prefix("wD:") {
            active = Some(false);
            Some(value)
        } else if active.is_some() && is_atom_bond_pair(&field) {
            Some(field.as_str())
        } else {
            active = None;
            None
        };
        if let Some(value) = pair {
            let (a, b) = value.split_once('.').ok_or("invalid CX wedge pair")?;
            let atom = AtomIdx(a.parse().map_err(|_| "invalid CX wedge atom")?);
            let bond = BondIdx(b.parse().map_err(|_| "invalid CX wedge bond")?);
            if bond.0 as usize >= mol.bond_count() || !seen.insert(bond) {
                return Err("duplicate or invalid CX wedge bond");
            }
            let entry = mol.bond(bond);
            if entry.atom1 != atom && entry.atom2 != atom {
                return Err("CX wedge atom is not a bond endpoint");
            }
            output.push(CxWedge {
                atom,
                bond,
                up: active.expect("set above"),
            });
        }
    }
    Ok(output)
}

/// Extract a leading CX coordinate block without silently accepting malformed data.
/// Empty components represent zero; the number of triples must equal atom_count.
pub fn cx_coordinates(input: &str, atom_count: usize) -> Result<Option<Vec<Point3>>, &'static str> {
    let (_, Some(cx)) = split_cx(input) else {
        return Ok(None);
    };
    let cx = cx.trim_start();
    let Some(body) = cx.strip_prefix('(') else {
        return Ok(None);
    };
    let end = body.find(')').ok_or("unterminated CX coordinates")?;
    let rest = &body[end + 1..];
    if !rest.is_empty() && !rest.starts_with(',') {
        return Err("invalid CX coordinate separator");
    }
    let mut points = Vec::new();
    for item in body[..end].split(';') {
        let parts: Vec<_> = item.split(',').collect();
        if parts.len() != 3 {
            return Err("invalid CX coordinate triple");
        }
        let mut xyz = [0.0; 3];
        for (i, part) in parts.iter().enumerate() {
            let value = part.trim();
            xyz[i] = if value.is_empty() {
                0.0
            } else {
                value.parse().map_err(|_| "invalid CX coordinate")?
            };
            if !f64::is_finite(xyz[i]) {
                return Err("non-finite CX coordinate");
            }
        }
        points.push(Point3::new(xyz[0], xyz[1], xyz[2]));
    }
    if points.len() != atom_count {
        return Err("CX coordinate count differs from atom count");
    }
    Ok(Some(points))
}

/// The CX coordinate block `(x,y,z;...)`, which RDKit writes first.
fn parse_coordinates(cx: &str, atom_count: usize) -> Option<Vec<Point3>> {
    let body = cx.trim_start().strip_prefix('(')?;
    let body = &body[..body.find(')')?];
    let points: Vec<Point3> = body
        .split(';')
        .map(|entry| {
            let mut xyz = entry
                .split(',')
                .map(|v| v.trim().parse::<f64>().unwrap_or(0.0));
            let mut next = || xyz.next().unwrap_or(0.0);
            Point3::new(next(), next(), next())
        })
        .collect();
    (points.len() == atom_count).then_some(points)
}

/// RDKit's `detectAtropisomerChirality` after a CXSMILES parse: from the
/// wedges alone, or with the coordinate block as the conformer (3D when any
/// z is non-zero).
fn perceive_cx_atropisomers(
    mol: &mut Molecule,
    wedges: &[(AtomIdx, BondIdx, Wedge)],
    coords: Option<&[Point3]>,
) {
    if wedges.is_empty() {
        return;
    }
    // RDKit stores a wedge in the bond's direction, so it replaces the `/`
    // or `\` the bond carried and that side of its double bond loses it.
    for &(_, bond, _) in wedges {
        if matches!(mol.bond(bond).order, BondOrder::Up | BondOrder::Down) {
            mol.set_bond_order(bond, BondOrder::Single);
        }
    }
    // RDKit assigns from the original wedges once while parsing, then
    // sanitizes the graph. Kekulization can consume a wedged bond when it is
    // forced to become double; a later clean stereo assignment retries using
    // only the surviving directions. Restrict this replay to the modeled
    // no-coordinate input and leave other cases on their existing path.
    let survivors = if coords.is_none()
        && (wedges.len() > 1
            || wedges
                .iter()
                .any(|&(_, bond, _)| mol.bond(bond).order == BondOrder::Double))
    {
        let pairs: Vec<_> = wedges.iter().map(|&(a, b, _)| (a, b)).collect();
        crate::rdkit::cx_wedges_after_kekulization(mol, &pairs)
    } else {
        None
    };
    let wedges: HashMap<BondIdx, (AtomIdx, Wedge)> =
        wedges.iter().map(|&(a, b, w)| (b, (a, w))).collect();
    let frame = match coords {
        None => AtropFrame::NoCoordinates,
        Some(p) if p.iter().any(|q| q.z != 0.0) => AtropFrame::ThreeD(p),
        Some(p) => AtropFrame::TwoD(p),
    };
    let sp2: Vec<bool> = crate::rdkit::rdkit_hybridizations_keeping_hs(mol)
        .map(|h| h.into_iter().map(|x| x == 2).collect())
        .unwrap_or_default();
    for (bond, atropisomer) in detect_atropisomers(mol, &wedges, &sp2, frame) {
        mol.set_atropisomer(bond, atropisomer);
    }
    if let Some(survivors) = survivors
        && !survivors.is_empty()
        && let Ok(sanitized) = chematic_perception::apply_aromaticity_rdkit_parity_experimental(mol)
    {
        let surviving: HashMap<_, _> = survivors
            .into_iter()
            .filter_map(|bond| wedges.get(&bond).map(|&wedge| (bond, wedge)))
            .collect();
        let aromatized_wedge = surviving.keys().any(|&bond| {
            mol.bond(bond).order == BondOrder::Double
                && sanitized.bond(bond).order == BondOrder::Aromatic
        });
        if surviving.len() == wedges.len() && !aromatized_wedge {
            return;
        }
        // Only axes nominated by a remaining wedge are replaced on the
        // clean pass. A tag fixed solely by a removed wedge is left intact.
        let mut candidates = HashSet::new();
        for (&wedged, &(start, _)) in &surviving {
            if !matches!(
                sanitized.bond(wedged).order,
                BondOrder::Single | BondOrder::Up | BondOrder::Down | BondOrder::Aromatic
            ) {
                continue;
            }
            for (_, bond) in sanitized.neighbors(start) {
                if bond != wedged {
                    candidates.insert(bond);
                }
            }
        }
        for bond in candidates {
            mol.clear_atropisomer(bond);
        }
        for (bond, atropisomer) in detect_atropisomers(&sanitized, &surviving, &sp2, frame) {
            mol.set_atropisomer(bond, atropisomer);
        }
    }
}

/// An enhanced-stereo field (`a:1`, `o1:2`, `&2:3`): its group kind and
/// the first atom index text.
fn stereo_group_field(field: &str) -> Option<(StereoGroupKind, &str)> {
    let (head, rest) = field.split_once(':')?;
    let kind = if head == "a" {
        StereoGroupKind::Absolute
    } else if let Some(n) = head.strip_prefix('o') {
        StereoGroupKind::Or(n.parse().ok()?)
    } else {
        StereoGroupKind::And(head.strip_prefix('&')?.parse().ok()?)
    };
    Some((kind, rest))
}

fn push_group_atom(text: &str, atoms: &mut Vec<AtomIdx>, atom_count: usize) {
    if let Ok(i) = text.trim().parse::<usize>()
        && i < atom_count
    {
        atoms.push(AtomIdx(i as u32));
    }
}

fn split_cx_fields(cx: &str) -> Vec<String> {
    let mut fields = Vec::new();
    let mut current = String::new();
    let mut in_labels = false;
    let mut escaped = false;
    for ch in cx.chars() {
        if escaped {
            // Inside an escape sequence: emit the character verbatim and never
            // treat it as a field separator, even if it is a comma.
            current.push(ch);
            escaped = false;
            continue;
        }
        match ch {
            '\\' => {
                escaped = true;
                current.push(ch);
            }
            '$' => {
                in_labels = !in_labels;
                current.push(ch);
            }
            ',' if !in_labels => {
                if !current.is_empty() {
                    fields.push(current.trim().to_string());
                    current.clear();
                }
            }
            _ => current.push(ch),
        }
    }
    if !current.is_empty() {
        fields.push(current.trim().to_string());
    }
    fields
}

fn parse_cx_dollar_field(field: &str, out: &mut CxSmiles) {
    // Values are separate from labels; the legacy CxSmiles struct cannot store them.
    if !field.starts_with("$_AV:") {
        // A field of a lone `$` has no labels.
        let labels = field.get(1..field.len().saturating_sub(1));
        parse_labels(labels.unwrap_or(""), out);
    }
}

fn parse_labels(labels: &str, out: &mut CxSmiles) {
    // Keep legacy backslash escapes while recognizing RDKit numeric entities.
    let values = atom_values::decode_cx_fragments(labels, true, true)
        .unwrap_or_else(|_| labels.split(';').map(unescape_cx_value).collect());
    for (i, label) in values.into_iter().enumerate().take(out.atom_labels.len()) {
        if !label.is_empty() {
            out.atom_labels[i] = Some(label);
        }
    }
}

fn parse_atom_props(props: &str, out: &mut CxSmiles) {
    // Split on unescaped ':' (entry separator) and unescaped '.' (field separator).
    // A naive split(':') or split('.') would break on escaped '\:' or '\.' in keys/values.
    for prop in split_unescaped(props, ':') {
        let parts = splitn_unescaped(prop, '.', 3);
        if parts.len() < 3 {
            continue;
        }
        let atom_raw = parts[0];
        let key = parts[1];
        let value = parts[2];
        let Ok(atom) = atom_raw.parse::<u32>() else {
            continue;
        };
        if atom as usize >= out.mol.atom_count() {
            continue;
        }
        out.atom_props.push(CxAtomProp {
            atom: AtomIdx(atom),
            key: unescape_cx_value(key),
            value: unescape_cx_value(value),
        });
    }
}

fn parse_zero_bonds(rest: &str, out: &mut CxSmiles) {
    let mut mol = chematic_core::MoleculeBuilder::from_molecule(&out.mol).build();
    for item in rest.split(',') {
        let Ok(idx) = item.trim().parse::<u32>() else {
            continue;
        };
        if (idx as usize) < mol.bond_count() {
            mol = mol.with_bond_order(BondIdx(idx), BondOrder::Zero);
        }
    }
    out.mol = mol;
}

/// Parse RDKit atom.bond pairs or legacy bond-only indices.
fn parse_wavy_bonds(
    rest: &str,
    out: &mut CxSmiles,
    unknown_centers: &mut HashSet<AtomIdx>,
    origins: &mut Vec<Option<AtomIdx>>,
) {
    for item in rest.split(',') {
        let item = item.trim();
        let (origin, raw_bond) = match item.split_once('.') {
            Some((atom, bond)) => match atom.parse::<u32>() {
                Ok(atom) => (Some(AtomIdx(atom)), bond),
                Err(_) => continue,
            },
            None => (None, item),
        };
        let Ok(idx) = raw_bond.parse::<u32>() else {
            continue;
        };
        if (idx as usize) >= out.mol.bond_count() {
            continue;
        }
        let bond = out.mol.bond(BondIdx(idx));
        if let Some(atom) = origin {
            if atom != bond.atom1 && atom != bond.atom2 {
                continue;
            }
            if matches!(
                bond.order,
                BondOrder::Single | BondOrder::Up | BondOrder::Down | BondOrder::Aromatic
            ) && out.mol.atom(atom).chirality != chematic_core::Chirality::None
            {
                out.mol.set_chirality(atom, chematic_core::Chirality::None);
                out.mol.clear_stereo_neighbor_order(atom);
                unknown_centers.insert(atom);
            }
        }
        out.wavy_bonds.push(BondIdx(idx));
        origins.push(origin);
    }
}

fn parse_radicals(rest: &str, out: &mut CxSmiles) -> Option<u8> {
    let (class_raw, atoms_raw) = rest.split_once(':')?;
    let class = class_raw.parse::<u8>().ok()?;
    for atom_raw in atoms_raw.split(',') {
        parse_radical_atom(class, atom_raw, out);
    }
    Some(class)
}

fn parse_radical_atom(class: u8, raw: &str, out: &mut CxSmiles) {
    if let Ok(atom) = raw.trim().parse::<usize>()
        && let Some(radical) = out.atom_radicals.get_mut(atom)
    {
        *radical = Some(class);
    }
}

/// Split `s` at each unescaped occurrence of `delim`.
/// A `\X` sequence is treated as an escaped character; the backslash prevents
/// splitting at `X` regardless of whether `X` matches `delim`.
fn split_unescaped(s: &str, delim: char) -> Vec<&str> {
    let mut parts = Vec::new();
    let mut start = 0;
    let bytes = s.as_bytes();
    let mut i = 0;
    while i < bytes.len() {
        if bytes[i] == b'\\' {
            i += 2; // skip escaped character
        } else if bytes[i] as char == delim {
            parts.push(&s[start..i]);
            i += delim.len_utf8();
            start = i;
        } else {
            i += 1;
        }
    }
    parts.push(&s[start..]);
    parts
}

/// Split `s` at unescaped `delim` into at most `n` parts.
/// The last part contains the remainder unsplit (same semantics as `str::splitn`).
fn splitn_unescaped(s: &str, delim: char, n: usize) -> Vec<&str> {
    let mut parts = Vec::new();
    let mut start = 0;
    let bytes = s.as_bytes();
    let mut i = 0;
    while i < bytes.len() && parts.len() + 1 < n {
        if bytes[i] == b'\\' {
            i += 2;
        } else if bytes[i] as char == delim {
            parts.push(&s[start..i]);
            i += delim.len_utf8();
            start = i;
        } else {
            i += 1;
        }
    }
    parts.push(&s[start..]);
    parts
}

fn escape_cx_value(value: &str) -> String {
    atom_values::encode_cx_atom_value(value)
}

fn unescape_cx_value(value: &str) -> String {
    atom_values::decode_cx_fragments(value, false, true)
        .ok()
        .and_then(|mut values| values.pop())
        .unwrap_or_else(|| unescape_cx_value_legacy(value))
}

fn unescape_cx_value_legacy(value: &str) -> String {
    let mut out = String::new();
    let mut escape = false;
    for ch in value.chars() {
        if escape {
            out.push(ch);
            escape = false;
        } else if ch == '\\' {
            escape = true;
        } else {
            out.push(ch);
        }
    }
    if escape {
        out.push('\\');
    }
    out
}

#[cfg(test)]
mod tests;
