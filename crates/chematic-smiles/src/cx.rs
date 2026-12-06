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
mod bond_validation;
pub use atom_validation::cx_validate_atom_metadata;
pub use bond_validation::cx_validate_bond_fields;
mod dative;
mod geometry;
mod known_fields;
pub use atom_values::cx_atom_values;
pub use geometry::{write_cxsmiles_with_atom_values, write_cxsmiles_with_geometry};
pub use known_fields::cx_validate_known_fields;

use crate::{SmilesError, parse, write, write_with_atom_order};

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
pub fn write_cxsmiles(cx: &CxSmiles) -> String {
    let mut base = write(&cx.mol);
    let mut fields = Vec::new();

    if cx.atom_labels.iter().any(|label| label.is_some()) {
        let labels = (0..cx.mol.atom_count())
            .map(|i| {
                cx.atom_labels
                    .get(i)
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
                    p.atom.0,
                    escape_cx_value(&p.key),
                    escape_cx_value(&p.value)
                )
            })
            .collect::<Vec<_>>()
            .join(":");
        fields.push(format!("atomProp:{props}"));
    }

    for class in 1..=7u8 {
        let atoms = cx
            .atom_radicals
            .iter()
            .enumerate()
            .filter_map(|(i, radical)| (*radical == Some(class)).then_some(i.to_string()))
            .collect::<Vec<_>>();
        if !atoms.is_empty() {
            fields.push(format!("^{class}:{}", atoms.join(",")));
        }
    }

    let zero_bonds = cx
        .mol
        .bonds()
        .filter_map(|(bidx, bond)| (bond.order == BondOrder::Zero).then_some(bidx.0.to_string()))
        .collect::<Vec<_>>();
    if !zero_bonds.is_empty() {
        fields.push(format!("Z:{}", zero_bonds.join(",")));
    }

    if !cx.wavy_bonds.is_empty() {
        let indices = cx
            .wavy_bonds
            .iter()
            .map(|bidx| bidx.0.to_string())
            .collect::<Vec<_>>()
            .join(",");
        fields.push(format!("w:{indices}"));
    }

    if !fields.is_empty() {
        base.push_str(" |");
        base.push_str(&fields.join(","));
        base.push('|');
    }
    base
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

    for field in split_cx_fields(cx) {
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
        if last_mv == Some('g')
            && !field.is_empty()
            && field.trim().chars().all(|c| c.is_ascii_digit())
        {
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
        } else if !field.is_empty() && field.trim().chars().all(|c| c.is_ascii_digit()) {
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
    let groups: Vec<StereoGroup> = groups
        .into_iter()
        .map(|(kind, mut atoms)| {
            atoms.retain(|atom| !unknown_centers.contains(atom));
            (kind, atoms)
        })
        .filter(|(_, atoms)| !atoms.is_empty())
        .map(|(kind, atoms)| StereoGroup::new(kind, atoms))
        .collect();
    if !groups.is_empty() {
        out.mol.set_stereo_groups(groups);
    }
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
        parse_labels(&field[1..field.len() - 1], out);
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
mod tests {
    use super::*;

    #[test]
    fn parse_cxsmiles_atom_labels_and_props() {
        let cx = parse_cxsmiles("CO |$C1;O2$,atomProp:0.p1.5:1.note.acceptor|").unwrap();
        assert_eq!(cx.mol.atom_count(), 2);
        assert_eq!(cx.atom_labels[0].as_deref(), Some("C1"));
        assert_eq!(cx.atom_labels[1].as_deref(), Some("O2"));
        assert_eq!(cx.atom_props.len(), 2);
        assert_eq!(cx.atom_props[0].key, "p1");
        assert_eq!(cx.atom_props[0].value, "5");
    }

    #[test]
    fn attachment_point_labels_are_complete_and_marked_points_are_wildcards() {
        assert_eq!(attachment_point_label_number("_AP1"), Some(1));
        assert_eq!(
            attachment_point_label_number("_AP4294967295"),
            Some(u32::MAX)
        );
        for invalid in [
            "",
            "_AP",
            "_AP0",
            "_AP-1",
            "_AP1x",
            "_AP 1",
            "_AP4294967296",
        ] {
            assert_eq!(attachment_point_label_number(invalid), None, "{invalid}");
        }

        let cx = parse_cxsmiles("[*]C |$_AP100;$|").unwrap();
        assert_eq!(cx.marked_attachment_point(AtomIdx(0)), Some(100));
        assert_eq!(cx.marked_attachment_point(AtomIdx(1)), None);

        let non_dummy = parse_cxsmiles("CC |$_AP1;$|").unwrap();
        assert_eq!(non_dummy.marked_attachment_point(AtomIdx(0)), None);
        let multi_degree = parse_cxsmiles("C([*])[*] |$;_AP1;_AP2$|").unwrap();
        assert_eq!(multi_degree.marked_attachment_point(AtomIdx(0)), None);
        assert_eq!(multi_degree.marked_attachment_point(AtomIdx(1)), Some(1));
        assert_eq!(multi_degree.marked_attachment_point(AtomIdx(2)), Some(2));
    }

    #[test]
    fn rdkit_attachment_point_label_fixtures_preserve_atom_map_identity() {
        // These CXSMILES label placements were emitted by RDKit 2025.09.3
        // `Chem.MolToCXSmiles`.  `_AP<n>` remains ordinary atom-label
        // metadata: only a degree-one wildcard has attachment-point identity.
        // Keep atom maps in the fixture so a future writer traversal cannot
        // silently move a label to a different atom.
        let fixtures = [
            ("[*:11][C:12] |$_AP1;$|", Some(1)),
            ("[*:11][C:12] |$_AP4294967295;$|", Some(u32::MAX)),
            ("[*:11][C:12] |$_AP0;$|", None),
            ("[*:11][C:12] |$_AP-1;$|", None),
            ("[*:11][C:12] |$_AP1x;$|", None),
            ("[*:11][C:12] |$_AP4294967296;$|", None),
        ];

        for (input, expected_attachment_id) in fixtures {
            let parsed = parse_cxsmiles(input).unwrap();
            assert_eq!(parsed.mol.atom(AtomIdx(0)).atom_map, Some(11), "{input}");
            assert_eq!(parsed.mol.atom(AtomIdx(1)).atom_map, Some(12), "{input}");
            assert_eq!(
                parsed.marked_attachment_point(AtomIdx(0)),
                expected_attachment_id,
                "{input}"
            );

            let serialized = write_cxsmiles(&parsed);
            let reparsed = parse_cxsmiles(&serialized).unwrap();
            assert_eq!(reparsed.mol.atom(AtomIdx(0)).atom_map, Some(11), "{input}");
            assert_eq!(reparsed.mol.atom(AtomIdx(1)).atom_map, Some(12), "{input}");
            assert_eq!(
                reparsed.marked_attachment_point(AtomIdx(0)),
                expected_attachment_id,
                "{input}; serialized as {serialized}"
            );
        }

        // RDKit also permits `_AP<n>` on non-dummy atoms. It must remain a
        // preserved label, not become an attachment point merely by spelling.
        let non_dummy = parse_cxsmiles("[C:1]([*:11])[*:12] |$_AP1;_AP2;$|").unwrap();
        assert_eq!(non_dummy.mol.atom(AtomIdx(0)).atom_map, Some(1));
        assert_eq!(non_dummy.marked_attachment_point(AtomIdx(0)), None);
        assert_eq!(non_dummy.mol.atom(AtomIdx(1)).atom_map, Some(11));
        assert_eq!(non_dummy.marked_attachment_point(AtomIdx(1)), Some(2));
        assert_eq!(non_dummy.mol.atom(AtomIdx(2)).atom_map, Some(12));
        assert_eq!(non_dummy.marked_attachment_point(AtomIdx(2)), None);

        let reparsed = parse_cxsmiles(&write_cxsmiles(&non_dummy)).unwrap();
        assert_eq!(reparsed.mol.atom(AtomIdx(0)).atom_map, Some(1));
        assert_eq!(reparsed.marked_attachment_point(AtomIdx(0)), None);
        assert_eq!(reparsed.mol.atom(AtomIdx(1)).atom_map, Some(11));
        assert_eq!(reparsed.marked_attachment_point(AtomIdx(1)), Some(2));
        assert_eq!(reparsed.mol.atom(AtomIdx(2)).atom_map, Some(12));
        assert_eq!(reparsed.marked_attachment_point(AtomIdx(2)), None);
    }

    #[test]
    fn parse_cxsmiles_zero_bond() {
        let cx = parse_cxsmiles("C~O |Z:0|").unwrap();
        assert_eq!(cx.mol.bond(BondIdx(0)).order, BondOrder::Zero);
        let out = write_cxsmiles(&cx);
        assert!(out.contains("Z:0"), "{out}");
    }

    #[test]
    fn parse_cxsmiles_enhanced_stereo_groups() {
        use chematic_core::StereoGroupKind;
        let cx = parse_cxsmiles("C[C@@H](O)[C@H](C)CC[C@H](O)C |o1:1,3,&2:7,a:12,o1:42|").unwrap();
        let groups = cx.mol.stereo_groups();
        assert_eq!(groups.len(), 2);
        assert_eq!(groups[0].kind, StereoGroupKind::Or(1));
        assert_eq!(groups[0].atom_indices, [AtomIdx(1), AtomIdx(3)]);
        assert_eq!(groups[1].kind, StereoGroupKind::And(2));
        assert_eq!(groups[1].atom_indices, [AtomIdx(7)]);
        // Other fields still parse next to the groups.
        let cx = parse_cxsmiles("C[C@H](O)CC |$R1;;;;$,&1:1|").unwrap();
        assert_eq!(cx.atom_labels[0].as_deref(), Some("R1"));
        assert_eq!(cx.mol.stereo_groups()[0].kind, StereoGroupKind::And(1));
    }

    #[test]
    fn parse_cxsmiles_radicals() {
        let cx = parse_cxsmiles("[CH3] |^2:0|").unwrap();
        assert_eq!(cx.atom_radicals[0], Some(2));
        assert!(write_cxsmiles(&cx).contains("^2:0"));
    }

    #[test]
    fn bug1_cxsmiles_trailing_backslash_preservation() {
        // BUG #1 Fix Verification: trailing backslashes in labels should be preserved
        // Input: "label\\" (escaped form) -> should parse to "label\" (single backslash)
        let cx = parse_cxsmiles(r#"CO |$label\\;O$|"#).unwrap();
        assert_eq!(
            cx.atom_labels[0].as_deref(),
            Some("label\\"),
            "Trailing backslash should be preserved after unescape"
        );

        // Round-trip test: parsed label should serialize back correctly
        let serialized = write_cxsmiles(&cx);
        let cx2 = parse_cxsmiles(&serialized).unwrap();
        assert_eq!(
            cx2.atom_labels[0], cx.atom_labels[0],
            "Trailing backslash should round-trip correctly"
        );
    }

    #[test]
    fn bug1_cxsmiles_double_trailing_backslash() {
        // More complex case: label with backslash in middle and at end
        // "C\\label\\" in escaped form -> "C\label\" after unescape
        let cx = parse_cxsmiles(r#"CO |$C\\label\\;O$|"#).unwrap();
        assert_eq!(
            cx.atom_labels[0].as_deref(),
            Some("C\\label\\"),
            "Both backslashes should be preserved"
        );

        // Verify round-trip
        let serialized = write_cxsmiles(&cx);
        let cx2 = parse_cxsmiles(&serialized).unwrap();
        assert_eq!(
            cx2.atom_labels[0], cx.atom_labels[0],
            "Double backslash pattern should round-trip"
        );
    }

    #[test]
    fn bug1_cxsmiles_escaped_comma_with_trailing_backslash() {
        // Test that escaped comma doesn't interfere with trailing backslash handling
        // Label with escaped comma and trailing backslash
        let cx = parse_cxsmiles(r#"CO |$label\,end\\;O$|"#).unwrap();
        assert_eq!(
            cx.atom_labels[0].as_deref(),
            Some("label,end\\"),
            "Escaped comma and trailing backslash should both be preserved"
        );
    }

    // ── RDKit PR #9316: CXSMILES STEREOANY / wavy bonds ─────────────────────

    #[test]
    fn parse_cxsmiles_wavy_bond_single() {
        // |w:1| marks bond index 1 as a wavy (STEREOANY) double bond.
        let cx = parse_cxsmiles("CC=CC |w:1|").unwrap();
        assert_eq!(cx.wavy_bonds.len(), 1, "should find one wavy bond");
        assert_eq!(cx.wavy_bonds[0], BondIdx(1), "wavy bond index must be 1");
    }

    #[test]
    fn parse_cxsmiles_wavy_bond_multiple() {
        // |w:0,2| marks two bonds as wavy.
        let cx = parse_cxsmiles("C/C=C/C=CC |w:0,2|").unwrap();
        assert_eq!(cx.wavy_bonds.len(), 2);
        assert!(cx.wavy_bonds.contains(&BondIdx(0)));
        assert!(cx.wavy_bonds.contains(&BondIdx(2)));
    }

    #[test]
    fn cxsmiles_wavy_bond_round_trip() {
        // Parsing |w:1| and writing back must preserve the marker.
        let input = "CC=CC |w:1|";
        let cx = parse_cxsmiles(input).unwrap();
        let out = write_cxsmiles(&cx);
        assert!(
            out.contains("w:1"),
            "wavy bond marker must round-trip: {out}"
        );
    }

    #[test]
    fn cxsmiles_no_wavy_bond_no_w_field() {
        // If no wavy bonds are present, |w:| must not appear in output.
        let cx = parse_cxsmiles("CC=CC").unwrap();
        let out = write_cxsmiles(&cx);
        assert!(
            !out.contains("w:"),
            "no wavy bonds → no |w:| in output: {out}"
        );
    }

    #[test]
    fn parse_cxsmiles_wavy_bond_out_of_range_ignored() {
        // Bond index beyond bond count must be silently ignored.
        let cx = parse_cxsmiles("CO |w:99|").unwrap();
        assert!(
            cx.wavy_bonds.is_empty(),
            "out-of-range bond index must be ignored"
        );
    }

    #[test]
    fn cxsmiles_wavy_bond_combined_with_other_fields() {
        // Wavy bonds should coexist with atom labels and other CX fields.
        let input = "CC=CC |$a;b;c;d$,w:1|";
        let cx = parse_cxsmiles(input).unwrap();
        assert_eq!(cx.atom_labels[0].as_deref(), Some("a"));
        assert_eq!(cx.wavy_bonds, vec![BondIdx(1)]);
        let out = write_cxsmiles(&cx);
        assert!(
            out.contains("w:1"),
            "wavy bond preserved with other fields: {out}"
        );
    }

    // ── RDKit PR #9273: CXSMILES atom prop escaping for '.' and ':' ──────────

    #[test]
    fn atomprops_with_colon_in_value_round_trip() {
        // A property value containing ':' was split as a new entry, corrupting data.
        let mut cx = parse_cxsmiles("CO").unwrap();
        cx.atom_props.push(CxAtomProp {
            atom: AtomIdx(0),
            key: "Prop1".to_string(),
            value: "a:b".to_string(), // colon must be escaped in output
        });
        let out = write_cxsmiles(&cx);
        let cx2 = parse_cxsmiles(&out).unwrap();
        assert_eq!(
            cx2.atom_props.len(),
            1,
            "should have exactly one prop, got: {out}"
        );
        assert_eq!(cx2.atom_props[0].key, "Prop1");
        assert_eq!(
            cx2.atom_props[0].value, "a:b",
            "colon in value must round-trip: {out}"
        );
    }

    #[test]
    fn atomprops_with_dot_in_key_round_trip() {
        // A property key containing '.' was split as an additional field separator.
        let mut cx = parse_cxsmiles("CO").unwrap();
        cx.atom_props.push(CxAtomProp {
            atom: AtomIdx(0),
            key: "k.ey".to_string(), // dot in key must be escaped
            value: "val".to_string(),
        });
        let out = write_cxsmiles(&cx);
        let cx2 = parse_cxsmiles(&out).unwrap();
        assert_eq!(
            cx2.atom_props.len(),
            1,
            "should have exactly one prop, got: {out}"
        );
        assert_eq!(
            cx2.atom_props[0].key, "k.ey",
            "dot in key must round-trip: {out}"
        );
        assert_eq!(cx2.atom_props[0].value, "val");
    }

    #[test]
    fn atomprops_with_colon_and_dot_combined_round_trip() {
        // Both '.' and ':' in key and value simultaneously.
        let mut cx = parse_cxsmiles("CO").unwrap();
        cx.atom_props.push(CxAtomProp {
            atom: AtomIdx(0),
            key: "k.ey".to_string(),
            value: "v:al".to_string(),
        });
        let out = write_cxsmiles(&cx);
        let cx2 = parse_cxsmiles(&out).unwrap();
        assert_eq!(
            cx2.atom_props.len(),
            1,
            "should have exactly one prop, got: {out}"
        );
        assert_eq!(cx2.atom_props[0].key, "k.ey");
        assert_eq!(cx2.atom_props[0].value, "v:al");
    }

    #[test]
    fn atomprops_with_multiple_colon_values_round_trip() {
        // Multiple properties, including one with colon — each must survive.
        let mut cx = parse_cxsmiles("CO").unwrap();
        cx.atom_props.push(CxAtomProp {
            atom: AtomIdx(0),
            key: "Prop1".to_string(),
            value: "1,2".to_string(), // comma (was already escaped before PR #9273)
        });
        cx.atom_props.push(CxAtomProp {
            atom: AtomIdx(1),
            key: "Prop2".to_string(),
            value: "0".to_string(),
        });
        let out = write_cxsmiles(&cx);
        let cx2 = parse_cxsmiles(&out).unwrap();
        assert_eq!(cx2.atom_props.len(), 2, "both props must survive: {out}");
        let prop0 = cx2
            .atom_props
            .iter()
            .find(|p| p.atom == AtomIdx(0))
            .unwrap();
        let prop1 = cx2
            .atom_props
            .iter()
            .find(|p| p.atom == AtomIdx(1))
            .unwrap();
        assert_eq!(prop0.value, "1,2");
        assert_eq!(prop1.value, "0");
    }

    /// RDKit 2026.09.3 `MolFromSmiles` on wedged CXSMILES of
    /// `Cc1cccc(Cl)c1-c1c(C)cccc1Br`, whose axis (atoms 7-8) is bond 8 in
    /// parse order (the ring closure 7-1 comes first; RDKit lists it last).
    fn atropisomer_tags(cx: &str) -> Vec<(BondIdx, Option<bool>)> {
        let mol = parse_cxsmiles(cx).unwrap().mol;
        mol.atropisomers()
            .into_iter()
            .map(|(bond, _)| (bond, mol.atropisomer_rdkit_clockwise(bond)))
            .collect()
    }

    #[test]
    fn cx_wedges_fix_atropisomers_as_rdkit_does() {
        const BIARYL: &str = "Cc1cccc(Cl)c1-c1c(C)cccc1Br";
        let cw = vec![(BondIdx(8), Some(true))];
        let ccw = vec![(BondIdx(8), Some(false))];
        assert_eq!(atropisomer_tags(&format!("{BIARYL} |wU:7.6|")), cw);
        assert_eq!(atropisomer_tags(&format!("{BIARYL} |wD:7.6|")), ccw);
        assert_eq!(atropisomer_tags(&format!("{BIARYL} |wD:8.9|")), ccw);
        // A continuation pair after `wU:` is read too (here not on its bond).
        assert_eq!(atropisomer_tags(&format!("{BIARYL} |wU:7.6,8.9|")), cw);
        // Wedges on both ends that agree are inconsistent.
        assert!(atropisomer_tags(&format!("{BIARYL} |wU:7.6,wD:8.9|")).is_empty());
        // The atom must be on the bond, the bond must exist, and a bond is
        // wedged once.
        assert!(atropisomer_tags(&format!("{BIARYL} |wU:7.8|")).is_empty());
        assert!(atropisomer_tags(&format!("{BIARYL} |wU:7.99|")).is_empty());
        assert!(atropisomer_tags(&format!("{BIARYL} |wU:7.x|")).is_empty());
        assert!(atropisomer_tags(&format!("{BIARYL} |wU:7|")).is_empty());
        assert_eq!(atropisomer_tags(&format!("{BIARYL} |wU:7.6,wD:7.6|")), cw);
        // RDKit's 2D coordinate block, written before the wedges.
        let coords = "(0.75,-2.5981,;1.5,-1.299,;3,-1.299,;3.75,0,;3,1.299,;1.5,1.299,;\
0.75,2.5981,;0.75,0,;-0.75,0,;-1.5,1.299,;-0.75,2.5981,;-3,1.299,;-3.75,0,;-3,-1.299,;\
-1.5,-1.299,;-0.75,-2.5981,)";
        assert_eq!(atropisomer_tags(&format!("{BIARYL} |{coords},wU:7.7|")), cw);
        // Lifting one ortho atom out of the plane makes the block 3D, where
        // the geometry alone decides.
        let lifted = coords.replacen(
            "0.75,0,;-0.75,0,;-1.5,1.299,",
            "0.75,0,;-0.75,0,;-1.5,1.299,1.0",
            1,
        );
        assert_eq!(
            atropisomer_tags(&format!("{BIARYL} |{lifted},wU:7.7|")).len(),
            1
        );
        // A coordinate block of the wrong length is ignored.
        assert_eq!(
            atropisomer_tags(&format!("{BIARYL} |(0,0,;1,0,),wU:7.6|")),
            cw
        );
    }

    #[test]
    fn cx_radical_lists_survive_continuations_and_field_changes() {
        let source = "[CH2]C[CH2] |^1:0,2|";
        let parsed = parse_cxsmiles(source).unwrap();
        assert_eq!(parsed.atom_radicals, vec![Some(1), None, Some(1)]);
        let reparsed = parse_cxsmiles(&write_cxsmiles(&parsed)).unwrap();
        assert_eq!(reparsed.atom_radicals, parsed.atom_radicals);

        let mixed = parse_cxsmiles("[CH3].[CH3].[CH2].[CH2] |^1:0,1,^2:2,3|").unwrap();
        assert_eq!(
            mixed.atom_radicals,
            vec![Some(1), Some(1), Some(2), Some(2)]
        );
        let reparsed = parse_cxsmiles(&write_cxsmiles(&mixed)).unwrap();
        assert_eq!(reparsed.atom_radicals, mixed.atom_radicals);
        let invalid = parse_cxsmiles("CC |^bad:0,1|").unwrap();
        assert_eq!(invalid.atom_radicals, vec![None, None]);
        let labels = parse_cxsmiles("CC |^1:0,$a;b$,1|").unwrap();
        assert_eq!(labels.atom_radicals, vec![Some(1), None]);
    }

    #[test]
    fn cx_conflicting_wedges_are_rechecked_after_kekulization() {
        let inputs = [
            (
                "O=C(O)c1ccc(-c2nc(-c3ccc4c(c3)OCO4)c(-c3ccccn3)[nH]2)cc1 |wU:9.20,19.28,6.30|",
                [(6, 7), (9, 10), (19, 20)],
            ),
            (
                "O=C(O)c1ccc(-c2nc(-c3ccc(F)cc3)c(-c3ccccn3)[nH]2)cc1 |wU:9.17,17.25,6.27|",
                [(6, 7), (9, 10), (17, 18)],
            ),
            (
                "N#Cc1ccc(-c2nc(-c3ccc4c(c3)OCO4)c(-c3ccccn3)[nH]2)cc1 |wU:8.19,18.27,5.29|",
                [(5, 6), (8, 9), (18, 19)],
            ),
            (
                "NC(=O)c1ccc(-c2nc(-c3ccccn3)c(-c3ccc4c(c3)OCO4)[nH]2)cc1 |wU:9.16,16.28,6.30|",
                [(6, 7), (9, 10), (16, 17)],
            ),
            (
                "OCc1ccc(-c2nc(-c3ccccn3)c(-c3ccc4c(c3)OCO4)[nH]2)cc1 |wU:8.15,15.27,5.29|",
                [(5, 6), (8, 9), (15, 16)],
            ),
        ];
        for (input, expected) in inputs {
            let mol = parse_cxsmiles(input).unwrap().mol;
            let mut actual: Vec<_> = mol
                .atropisomers()
                .into_iter()
                .map(|(idx, _)| {
                    let b = mol.bond(idx);
                    assert_eq!(mol.atropisomer_rdkit_clockwise(idx), Some(true));
                    (b.atom1.0.min(b.atom2.0), b.atom1.0.max(b.atom2.0))
                })
                .collect();
            actual.sort_unstable();
            assert_eq!(actual, expected, "{input}");
        }
    }

    #[test]
    fn cx_wedge_on_kekule_double_is_rechecked_after_aromatization() {
        // The direction at bond 9.10 is on a Kekule double in the input but
        // is aromatic after RDKit sanitization. It can then nominate axis 4-9.
        let input =
            "OC(=O)C1=C(C=CC=C1)C2=C3C=CC(=O)C(=C3OC4=C2C=CC(=C4Br)O)Br |wD:9.10,10.17,1.0|";
        let mol = parse_cxsmiles(input).unwrap().mol;
        let mut actual: Vec<_> = mol
            .atropisomers()
            .into_iter()
            .map(|(idx, _)| {
                let b = mol.bond(idx);
                (
                    (b.atom1.0.min(b.atom2.0), b.atom1.0.max(b.atom2.0)),
                    mol.atropisomer_rdkit_clockwise(idx),
                )
            })
            .collect();
        actual.sort_unstable_by_key(|x| x.0);
        assert_eq!(actual, [((1, 3), Some(true)), ((4, 9), Some(false))]);
    }
    #[test]
    fn cx_coordinates_follow_emitted_atom_order_and_waves() {
        let input = "CC(O)F |(1,2,3;4,5,6;7,8,9;10,11,12),w:1.0|";
        let (cx, origins) = parse_cxsmiles_with_wavy_origins(input).unwrap();
        let points = cx_coordinates(input, cx.mol.atom_count()).unwrap().unwrap();
        let (_, order) = write_with_atom_order(&cx.mol);
        let output = write_cxsmiles_with_coordinates(&cx, &origins, Some(&points)).unwrap();
        let (reparsed, waves) = parse_cxsmiles_with_wavy_origins(&output).unwrap();
        let after = cx_coordinates(&output, reparsed.mol.atom_count())
            .unwrap()
            .unwrap();
        for (i, atom) in order.iter().enumerate() {
            assert_eq!(after[i], points[atom.0 as usize]);
        }
        assert_eq!(waves.len(), 1);
        assert!(waves[0].is_some());
        assert!(write_cxsmiles_with_coordinates(&cx, &origins, Some(&points[..3])).is_err());
    }

    #[test]
    fn cx_coordinate_validation_and_wedge_detection() {
        assert!(cx_coordinates("CC |(1,2,3)|", 2).is_err());
        assert!(cx_coordinates("C |(nan,0,0)|", 1).is_err());
        assert!(cx_coordinates("C |(oops,0,0)|", 1).is_err());
        assert!(cx_coordinates("C |(1,2)|", 1).is_err());
        let v = cx_coordinates("C |(1,2,)|", 1).unwrap().unwrap();
        assert_eq!(v[0], Point3::new(1.0, 2.0, 0.0));
        let mol = parse("CC").unwrap();
        assert_eq!(
            cx_wedges("CC |(0,0,0;1,0,0),wU:0.0|", &mol).unwrap().len(),
            1
        );
        assert!(cx_wedges("CC |$wU:0.0;$|", &mol).unwrap().is_empty());
        assert!(cx_wedges("CC |wU:2.0|", &mol).is_err());
        assert!(cx_wedges("CC |wU:0.0,wD:1.0|", &mol).is_err());
    }
    #[test]
    fn cx_coordinates_are_reordered_for_a_reordered_graph() {
        use chematic_core::{Atom, Element, MoleculeBuilder};
        let mut builder = MoleculeBuilder::new();
        let c = builder.add_atom(Atom::new(Element::C));
        let o = builder.add_atom(Atom::new(Element::O));
        let f = builder.add_atom(Atom::new(Element::F));
        let n = builder.add_atom(Atom::new(Element::N));
        let wedge_bond = builder.add_bond(c, n, BondOrder::Single).unwrap();
        builder.add_bond(c, f, BondOrder::Single).unwrap();
        builder.add_bond(c, o, BondOrder::Single).unwrap();
        let cx = CxSmiles::new(builder.build());
        let points: Vec<_> = (0..4).map(|i| Point3::new(i as f64, 0.0, 0.0)).collect();
        let (_, order) = write_with_atom_order(&cx.mol);
        assert_ne!(order, vec![c, o, f, n]);
        let wedges = [CxWedge {
            atom: n,
            bond: wedge_bond,
            up: false,
        }];
        let output = write_cxsmiles_with_geometry(&cx, &[], Some(&points), &wedges).unwrap();
        let parsed = parse_cxsmiles(&output).unwrap();
        let after_wedges = cx_wedges(&output, &parsed.mol).unwrap();
        assert_eq!(after_wedges.len(), 1);
        let mapped_wedge = after_wedges[0];
        assert_eq!(order[mapped_wedge.atom.0 as usize], n);
        let mapped_bond = parsed.mol.bond(mapped_wedge.bond);
        let ends = [
            order[mapped_bond.atom1.0 as usize],
            order[mapped_bond.atom2.0 as usize],
        ];
        assert!(ends.contains(&c) && ends.contains(&n));
        assert!(!mapped_wedge.up);
        let after = cx_coordinates(&output, 4).unwrap().unwrap();
        for (i, atom) in order.iter().enumerate() {
            assert_eq!(after[i], points[atom.0 as usize]);
        }
    }
    #[test]
    fn cx_enhanced_groups_preserve_members_and_reject_parser_loss() {
        let input = "C[C@H](F)C(O)Cl |&1:1,w:3.3|";
        let (cx, origins) = parse_cxsmiles_with_wavy_origins(input).unwrap();
        cx_validate_stereo_groups(input, &cx.mol).unwrap();
        let output = write_cxsmiles_with_geometry(&cx, &origins, None, &[]).unwrap();
        let (again, _) = parse_cxsmiles_with_wavy_origins(&output).unwrap();
        assert_eq!(again.mol.stereo_groups(), cx.mol.stereo_groups());
        let conflict = "C[C@H](F)[C@H](O)Cl |&1:1,3,w:3.3|";
        let (cx, _) = parse_cxsmiles_with_wavy_origins(conflict).unwrap();
        assert!(cx_validate_stereo_groups(conflict, &cx.mol).is_err());
        let unconfigured = "C[C@H](F)C(O)Cl |&1:1,3|";
        let (cx, origins) = parse_cxsmiles_with_wavy_origins(unconfigured).unwrap();
        assert!(write_cxsmiles_with_geometry(&cx, &origins, None, &[]).is_err());
        let invalid = "C[C@H](F)C(O)Cl |&1:99|";
        let (cx, _) = parse_cxsmiles_with_wavy_origins(invalid).unwrap();
        assert!(cx_validate_stereo_groups(invalid, &cx.mol).is_err());
    }
    #[test]
    fn cx_enhanced_group_atom_follows_reordered_graph() {
        use chematic_core::{Atom, Chirality, Element, MoleculeBuilder};
        let mut builder = MoleculeBuilder::new();
        let first = builder.add_atom(Atom::new(Element::C));
        let oxygen = builder.add_atom(Atom::new(Element::O));
        let fluorine = builder.add_atom(Atom::new(Element::F));
        let mut center = Atom::new(Element::C);
        center.chirality = Chirality::Clockwise;
        let center = builder.add_atom(center);
        builder.add_bond(first, center, BondOrder::Single).unwrap();
        builder
            .add_bond(center, fluorine, BondOrder::Single)
            .unwrap();
        builder.add_bond(center, oxygen, BondOrder::Single).unwrap();
        let mut mol = builder.build();
        mol.set_stereo_groups(vec![StereoGroup::new(
            StereoGroupKind::And(1),
            vec![center],
        )]);
        let cx = CxSmiles::new(mol);
        let (_, order) = write_with_atom_order(&cx.mol);
        assert_ne!(order, vec![first, oxygen, fluorine, center]);
        let output = write_cxsmiles_with_geometry(&cx, &[], None, &[]).unwrap();
        let parsed = parse_cxsmiles(&output).unwrap();
        let group = &parsed.mol.stereo_groups()[0];
        assert_eq!(group.kind, StereoGroupKind::And(1));
        assert_eq!(order[group.atom_indices[0].0 as usize], center);
    }
}
