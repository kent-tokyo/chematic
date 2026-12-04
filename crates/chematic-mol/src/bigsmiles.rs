//! BigSMILES (Lin et al., ACS Cent. Sci. 2019) for linear polymers.
//!
//! A BigSMILES string writes a polymer as SMILES plus a *stochastic object*
//! in braces: `CC{[>][<]CC(C)[>][<]}CC(C)=C` is polypropylene with two end
//! groups. Inside the braces, repeat units are separated by `,`, optional
//! end groups follow `;`, and bonding descriptors (`[$]`, `[<]`, `[>]`,
//! optionally indexed as `[$1]`, or the empty `[]`) mark where units bond to
//! each other. A descriptor directly after `{` or before `}` that is
//! followed / preceded by another descriptor is a *terminal* descriptor.
//!
//! [`parse_bigsmiles`] reads the general single-object syntax into a
//! [`BigSmiles`] value (any number of repeat units and end groups).
//! [`BigSmiles::to_annotated`] and [`read_bigsmiles`] turn the common case,
//! a homopolymer (one repeat unit with two descriptors) with optional end
//! groups outside the braces, into an [`AnnotatedMolecule`] carrying one
//! CTfile `SRU` S-group — the representation MOL/SDF, CDXML and RDKit's
//! CXSMILES `Sg:n` use. Missing end groups become `*` atoms.
//! [`write_bigsmiles`] does the reverse for a molecule with one `SRU`.
//!
//! Refused with [`BigSmilesError::Unsupported`] rather than approximated:
//! several stochastic objects, nested objects, ladder descriptors,
//! copolymers and end groups inside the braces when converting, descriptor
//! bonds other than single, and stereo (`@`, `/`, `\`) on the atoms or
//! bonds where the repeat unit joins its neighbours.

use std::fmt;

use chematic_core::annotated::{AnnotatedMolecule, SGroup};
use chematic_core::{Atom, AtomIdx, BondIdx, BondOrder, Chirality, Element, Molecule};

/// Kind of a bonding descriptor.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum DescriptorKind {
    /// `$`: bonds to any other `$` descriptor of the same index.
    Any,
    /// `<`: bonds to a `>` descriptor of the same index.
    Head,
    /// `>`: bonds to a `<` descriptor of the same index.
    Tail,
}

/// A bonding descriptor such as `[$]`, `[<1]` or `[>]`.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub struct BondDescriptor {
    pub kind: DescriptorKind,
    /// The optional numeric index (`[$1]`); `None` when absent.
    pub index: Option<u8>,
}

impl BondDescriptor {
    fn symbol(self) -> char {
        match self.kind {
            DescriptorKind::Any => '$',
            DescriptorKind::Head => '<',
            DescriptorKind::Tail => '>',
        }
    }

    /// Whether `self` and `other` can bond to each other.
    pub fn pairs_with(self, other: Self) -> bool {
        self.index == other.index
            && matches!(
                (self.kind, other.kind),
                (DescriptorKind::Any, DescriptorKind::Any)
                    | (DescriptorKind::Head, DescriptorKind::Tail)
                    | (DescriptorKind::Tail, DescriptorKind::Head)
            )
    }
}

impl fmt::Display for BondDescriptor {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self.index {
            Some(i) => write!(f, "[{}{i}]", self.symbol()),
            None => write!(f, "[{}]", self.symbol()),
        }
    }
}

/// A parsed BigSMILES string with one stochastic object.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct BigSmiles {
    /// SMILES written before `{` (empty when the object comes first).
    pub prefix: String,
    /// Left terminal descriptor: `None` when absent, `Some(None)` for `[]`.
    pub left_terminal: Option<Option<BondDescriptor>>,
    /// Repeat units, as written (descriptors included).
    pub repeat_units: Vec<String>,
    /// End groups inside the braces (after `;`), as written.
    pub end_groups: Vec<String>,
    /// Right terminal descriptor: `None` when absent, `Some(None)` for `[]`.
    pub right_terminal: Option<Option<BondDescriptor>>,
    /// SMILES written after `}` (empty when the object comes last).
    pub suffix: String,
}

/// Why a BigSMILES string could not be read or written.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum BigSmilesError {
    /// The text is not BigSMILES.
    Syntax(String),
    /// A SMILES fragment does not parse.
    Smiles { fragment: String, message: String },
    /// Valid BigSMILES (or a valid molecule) outside the supported subset.
    Unsupported(String),
}

impl fmt::Display for BigSmilesError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Syntax(m) => write!(f, "BigSMILES syntax error: {m}"),
            Self::Smiles { fragment, message } => {
                write!(
                    f,
                    "BigSMILES fragment {fragment:?} is not SMILES: {message}"
                )
            }
            Self::Unsupported(m) => write!(f, "unsupported BigSMILES: {m}"),
        }
    }
}

impl std::error::Error for BigSmilesError {}

fn syntax(m: impl Into<String>) -> BigSmilesError {
    BigSmilesError::Syntax(m.into())
}

fn unsupported(m: impl Into<String>) -> BigSmilesError {
    BigSmilesError::Unsupported(m.into())
}

/// Atom classes reserved for the dummy atoms that stand in for descriptors.
const LEFT_OUTER: u16 = 950;
const RIGHT_OUTER: u16 = 951;
const UNIT_MAP_BASE: u16 = 960;
const RESERVED_MAPS: u16 = 900;

/// Parse a descriptor token at the start of `s`: `Some(Some(d))` for
/// `[$]`/`[<1]`/…, `Some(None)` for `[]`, with the token length.
fn descriptor_at(s: &str) -> Option<(Option<BondDescriptor>, usize)> {
    let rest = s.strip_prefix('[')?;
    let close = rest.find(']')?;
    let body = &rest[..close];
    if body.is_empty() {
        return Some((None, 2));
    }
    let kind = match body.as_bytes()[0] {
        b'$' => DescriptorKind::Any,
        b'<' => DescriptorKind::Head,
        b'>' => DescriptorKind::Tail,
        _ => return None,
    };
    let digits = &body[1..];
    if digits.len() > 2 || !digits.bytes().all(|b| b.is_ascii_digit()) {
        return None;
    }
    let index = if digits.is_empty() {
        None
    } else {
        Some(digits.parse().ok()?)
    };
    Some((Some(BondDescriptor { kind, index }), close + 2))
}

/// Split `s` at top-level occurrences of `sep` (outside `[...]` and `(...)`).
fn split_top(s: &str, sep: char) -> Vec<&str> {
    let (mut depth_b, mut depth_p, mut start) = (0i32, 0i32, 0);
    let mut out = Vec::new();
    for (i, c) in s.char_indices() {
        match c {
            '[' => depth_b += 1,
            ']' => depth_b -= 1,
            '(' if depth_b == 0 => depth_p += 1,
            ')' if depth_b == 0 => depth_p -= 1,
            c if c == sep && depth_b == 0 && depth_p == 0 => {
                out.push(&s[start..i]);
                start = i + c.len_utf8();
            }
            _ => {}
        }
    }
    out.push(&s[start..]);
    out
}

/// Parse a BigSMILES string with exactly one stochastic object.
pub fn parse_bigsmiles(text: &str) -> Result<BigSmiles, BigSmilesError> {
    let text = text.trim();
    let mut open = None;
    let mut close = None;
    let mut depth_b = 0i32;
    for (i, c) in text.char_indices() {
        match c {
            '[' => depth_b += 1,
            ']' => depth_b -= 1,
            '{' if depth_b == 0 => {
                if open.is_some() {
                    return Err(if close.is_some() {
                        unsupported("more than one stochastic object")
                    } else {
                        unsupported("nested stochastic objects")
                    });
                }
                open = Some(i);
            }
            '}' if depth_b == 0 => {
                if open.is_none() || close.is_some() {
                    return Err(syntax("unbalanced '}'"));
                }
                close = Some(i);
            }
            _ => {}
        }
    }
    let (Some(open), Some(close)) = (open, close) else {
        return Err(syntax("no stochastic object '{...}'"));
    };
    if text.contains("[[") {
        return Err(unsupported("ladder bonding descriptors"));
    }
    let prefix = text[..open].to_string();
    let suffix = text[close + 1..].to_string();
    let mut inner = &text[open + 1..close];

    let mut left_terminal = None;
    if let Some((d, n)) = descriptor_at(inner)
        && descriptor_at(&inner[n..]).is_some()
    {
        left_terminal = Some(d);
        inner = &inner[n..];
    }
    let mut right_terminal = None;
    if let Some(pos) = inner.rfind('[')
        && let Some((d, n)) = descriptor_at(&inner[pos..])
        && pos + n == inner.len()
        && pos > 0
    {
        let before = &inner[..pos];
        let preceded_by_descriptor = before
            .rfind('[')
            .and_then(|p| descriptor_at(&before[p..]).map(|(_, n)| p + n == before.len()))
            .unwrap_or(false);
        if preceded_by_descriptor {
            right_terminal = Some(d);
            inner = before;
        }
    }
    let mut parts = split_top(inner, ';');
    if parts.len() > 2 {
        return Err(syntax("more than one ';' in a stochastic object"));
    }
    let end_groups: Vec<String> = if parts.len() == 2 {
        split_top(parts.pop().unwrap(), ',')
            .into_iter()
            .map(str::to_string)
            .collect()
    } else {
        Vec::new()
    };
    let repeat_units: Vec<String> = split_top(parts[0], ',')
        .into_iter()
        .map(str::to_string)
        .collect();
    for unit in repeat_units.iter().chain(&end_groups) {
        if unit.is_empty() {
            return Err(syntax("empty repeat unit or end group"));
        }
        let (_, descriptors) = to_dummy_smiles(unit, UNIT_MAP_BASE)?;
        if descriptors.is_empty() && repeat_units.contains(unit) {
            return Err(syntax(format!(
                "repeat unit {unit:?} has no bonding descriptor"
            )));
        }
    }
    Ok(BigSmiles {
        prefix,
        left_terminal,
        repeat_units,
        end_groups,
        right_terminal,
        suffix,
    })
}

/// Replace each descriptor of `unit` by `[*:map]` (maps from `base`), and
/// return the SMILES plus the descriptors in written order.
fn to_dummy_smiles(unit: &str, base: u16) -> Result<(String, Vec<BondDescriptor>), BigSmilesError> {
    let mut out = String::with_capacity(unit.len() + 16);
    let mut descriptors = Vec::new();
    let mut i = 0;
    while i < unit.len() {
        let rest = &unit[i..];
        if rest.starts_with('[') {
            if let Some((d, n)) = descriptor_at(rest) {
                let Some(d) = d else {
                    return Err(unsupported("'[]' inside a repeat unit"));
                };
                out.push_str(&format!("[*:{}]", base + descriptors.len() as u16));
                descriptors.push(d);
                i += n;
                continue;
            }
            let close = rest.find(']').ok_or_else(|| syntax("unclosed '['"))?;
            check_atom_class(&rest[..=close])?;
            out.push_str(&rest[..=close]);
            i += close + 1;
            continue;
        }
        let c = rest.chars().next().unwrap();
        if matches!(c, '{' | '}' | ';') {
            return Err(syntax(format!("unexpected {c:?}")));
        }
        out.push(c);
        i += c.len_utf8();
    }
    Ok((out, descriptors))
}

fn check_atom_class(bracket: &str) -> Result<(), BigSmilesError> {
    if let Some(p) = bracket.rfind(':')
        && let Ok(map) = bracket[p + 1..bracket.len() - 1].parse::<u32>()
        && map >= u32::from(RESERVED_MAPS)
    {
        return Err(unsupported(format!(
            "atom classes >= {RESERVED_MAPS} are reserved ({bracket})"
        )));
    }
    Ok(())
}

fn parse_smiles(fragment: &str) -> Result<Molecule, BigSmilesError> {
    chematic_smiles::parse(fragment).map_err(|e| BigSmilesError::Smiles {
        fragment: fragment.to_string(),
        message: e.to_string(),
    })
}

fn find_map(mol: &Molecule, map: u16) -> AtomIdx {
    mol.atoms()
        .find(|(_, a)| a.wildcard && a.atom_map == Some(map))
        .map(|(i, _)| i)
        .expect("reserved dummy atom")
}

/// The single neighbour of a dummy atom and the bond order to it.
fn dummy_partner(mol: &Molecule, dummy: AtomIdx) -> Result<(AtomIdx, BondIdx), BigSmilesError> {
    let mut it = mol.neighbors(dummy);
    match (it.next(), it.next()) {
        (Some(n), None) => Ok(n),
        _ => Err(syntax(
            "a bonding descriptor must be bonded to exactly one atom",
        )),
    }
}

impl BigSmiles {
    /// Write back as BigSMILES text (the parsed spelling, normalized only
    /// by dropping surrounding whitespace).
    pub fn to_text(&self) -> String {
        let term = |t: &Option<Option<BondDescriptor>>| match t {
            None => String::new(),
            Some(None) => "[]".to_string(),
            Some(Some(d)) => d.to_string(),
        };
        let mut s = format!(
            "{}{{{}{}",
            self.prefix,
            term(&self.left_terminal),
            self.repeat_units.join(",")
        );
        if !self.end_groups.is_empty() {
            s.push(';');
            s.push_str(&self.end_groups.join(","));
        }
        s.push_str(&term(&self.right_terminal));
        s.push('}');
        s.push_str(&self.suffix);
        s
    }

    /// Build the molecule with one `SRU` S-group (`LABEL n`; `CONNECT HT`
    /// for `<`/`>` descriptors, `EU` for `$`). Requires one repeat unit with
    /// two descriptors and no end groups inside the braces.
    pub fn to_annotated(&self) -> Result<AnnotatedMolecule, BigSmilesError> {
        if self.repeat_units.len() != 1 {
            return Err(unsupported(format!(
                "{} repeat units (copolymers are parsed but not converted)",
                self.repeat_units.len()
            )));
        }
        if !self.end_groups.is_empty() {
            return Err(unsupported("end groups inside the stochastic object"));
        }
        let (unit, descriptors) = self.linear_unit()?;
        // Which unit descriptor faces the left end: the one the left
        // terminal pairs with, else the first written.
        let left_slot = match self.left_terminal.flatten() {
            Some(t) if t.kind != DescriptorKind::Any => descriptors
                .iter()
                .position(|d| t.pairs_with(*d))
                .unwrap_or(0),
            _ => 0,
        };
        let head_tail = descriptors[0].kind != DescriptorKind::Any;

        let left = if self.prefix.is_empty() {
            format!("*[*:{LEFT_OUTER}]")
        } else {
            format!("{}[*:{LEFT_OUTER}]", self.prefix)
        };
        let right = if self.suffix.is_empty() {
            format!("[*:{RIGHT_OUTER}]*")
        } else {
            format!("[*:{RIGHT_OUTER}]{}", self.suffix)
        };
        let full = format!("{left}.{unit}.{right}");
        let mut mol = parse_smiles(&full)?;
        let outer = [find_map(&mol, LEFT_OUTER), find_map(&mol, RIGHT_OUTER)];
        let inner = [
            find_map(&mol, UNIT_MAP_BASE + left_slot as u16),
            find_map(&mol, UNIT_MAP_BASE + 1 - left_slot as u16),
        ];
        let dummies = [outer[0], outer[1], inner[0], inner[1]];
        let new_bonds = join_through_dummies(&mut mol, outer, inner)?;
        // Unit atoms: the component of the unit dummies, before removal.
        let unit_atoms = component(&mol, inner[0], &dummies, &new_bonds);
        let (doc, outcome) = AnnotatedMolecule::new(mol, 0)
            .remove_atoms(&dummies)
            .map_err(|e| unsupported(e.to_string()))?;
        let mut doc = doc;
        let atoms: Vec<AtomIdx> = unit_atoms
            .into_iter()
            .filter_map(|a| outcome.map.atom(a))
            .collect();
        let bonds: Vec<BondIdx> = new_bonds
            .into_iter()
            .filter_map(|b| outcome.map.bond(b))
            .collect();
        doc.add_sgroup(SGroup {
            kind: "SRU".to_string(),
            atoms,
            bonds,
            parent: None,
            fields: vec![
                ("LABEL".to_string(), "n".to_string()),
                (
                    "CONNECT".to_string(),
                    if head_tail { "HT" } else { "EU" }.to_string(),
                ),
            ],
        })
        .map_err(|e| unsupported(e.to_string()))?;
        Ok(doc)
    }

    /// The single repeat unit as dummy SMILES with its two descriptors,
    /// after checking the conversion preconditions.
    fn linear_unit(&self) -> Result<(String, Vec<BondDescriptor>), BigSmilesError> {
        for side in [&self.prefix, &self.suffix] {
            for (i, _) in side.match_indices('[') {
                if let Some(close) = side[i..].find(']') {
                    check_atom_class(&side[i..=i + close])?;
                }
            }
        }
        let (unit, descriptors) = to_dummy_smiles(&self.repeat_units[0], UNIT_MAP_BASE)?;
        if descriptors.len() != 2 {
            return Err(unsupported(format!(
                "a repeat unit with {} bonding descriptors (linear units have 2)",
                descriptors.len()
            )));
        }
        if !descriptors[0].pairs_with(descriptors[1]) {
            return Err(unsupported(format!(
                "descriptors {} and {} of one repeat unit do not bond to each other",
                descriptors[0], descriptors[1]
            )));
        }
        Ok((unit, descriptors))
    }
}

/// Bond the partner of each `outer[k]` dummy to the partner of `inner[k]`
/// (dummies stay in place) and return the new bonds.
fn join_through_dummies(
    mol: &mut Molecule,
    outer: [AtomIdx; 2],
    inner: [AtomIdx; 2],
) -> Result<Vec<BondIdx>, BigSmilesError> {
    let mut joins = Vec::new();
    for (o, i) in outer.into_iter().zip(inner) {
        let (a, ab) = dummy_partner(mol, o)?;
        let (b, bb) = dummy_partner(mol, i)?;
        if [ab, bb]
            .iter()
            .any(|&bond| !matches!(mol.bond(bond).order, BondOrder::Single))
        {
            return Err(unsupported(
                "bonds to a stochastic object other than plain single bonds",
            ));
        }
        if [a, b]
            .iter()
            .any(|&atom| mol.atom(atom).chirality != Chirality::None)
        {
            return Err(unsupported(
                "stereo on an atom bonded to a stochastic object",
            ));
        }
        if a == b {
            return Err(unsupported("a repeat unit bonded to itself"));
        }
        joins.push((a, b));
    }
    let mut new_bonds = Vec::new();
    for (a, b) in joins {
        let (next, bond) = mol
            .with_bond_added(a, b, BondOrder::Single)
            .map_err(|e| unsupported(e.to_string()))?;
        *mol = next;
        new_bonds.push(bond);
    }
    Ok(new_bonds)
}

/// The repeat-unit atoms: everything connected to the neighbour of the unit
/// dummy `start` without crossing the `cut` bonds or entering `skip` atoms.
fn component(mol: &Molecule, start: AtomIdx, skip: &[AtomIdx], cut: &[BondIdx]) -> Vec<AtomIdx> {
    let (first, _) = mol.neighbors(start).next().expect("descriptor neighbour");
    let mut seen = vec![false; mol.atom_count()];
    let mut stack = vec![first];
    seen[first.0 as usize] = true;
    let mut out = Vec::new();
    while let Some(a) = stack.pop() {
        out.push(a);
        for (n, b) in mol.neighbors(a) {
            if cut.contains(&b) || skip.contains(&n) || seen[n.0 as usize] {
                continue;
            }
            seen[n.0 as usize] = true;
            stack.push(n);
        }
    }
    out.sort_unstable();
    out
}

/// Parse a homopolymer BigSMILES string into a molecule with one `SRU`
/// S-group: [`parse_bigsmiles`] followed by [`BigSmiles::to_annotated`].
pub fn read_bigsmiles(text: &str) -> Result<AnnotatedMolecule, BigSmilesError> {
    parse_bigsmiles(text)?.to_annotated()
}

/// Write a molecule with exactly one `SRU` S-group (two crossing bonds,
/// single) as BigSMILES. `CONNECT EU` writes `[$]` descriptors, otherwise
/// `[<]`/`[>]`; `*` atoms on the crossing bonds mean no end group. The head
/// side is the crossing bond named by an `XBHEAD` field, else the lower
/// bond index.
pub fn write_bigsmiles(doc: &AnnotatedMolecule) -> Result<String, BigSmilesError> {
    let mol = doc.molecule();
    let sgroups = doc.sgroups();
    let sru: Vec<usize> = (0..sgroups.len())
        .filter(|&i| sgroups[i].kind == "SRU")
        .collect();
    if sru.len() != 1 || sgroups.len() != 1 {
        return Err(unsupported(format!(
            "BigSMILES output needs exactly one S-group, of type SRU ({} S-groups, {} SRU)",
            sgroups.len(),
            sru.len()
        )));
    }
    let g = &sgroups[sru[0]];
    let mut inside = vec![false; mol.atom_count()];
    for a in &g.atoms {
        inside[a.0 as usize] = true;
    }
    let mut crossing: Vec<BondIdx> = mol
        .bonds()
        .filter(|(_, b)| inside[b.atom1.0 as usize] != inside[b.atom2.0 as usize])
        .map(|(i, _)| i)
        .collect();
    if crossing.len() != 2 {
        return Err(unsupported(format!(
            "an SRU with {} crossing bonds (linear SRUs have 2)",
            crossing.len()
        )));
    }
    if let Some(head) = doc
        .sgroup_index_fields(sru[0])
        .iter()
        .find(|f| f.key == "XBHEAD")
        .and_then(|f| f.bonds.first().copied().flatten())
        && crossing[1] == head
    {
        crossing.swap(0, 1);
    }
    let field = |k: &str| {
        g.fields
            .iter()
            .find(|(key, _)| key == k)
            .map(|(_, v)| v.as_str())
    };
    let any = field("CONNECT").is_some_and(|c| c.eq_ignore_ascii_case("EU"));
    let (d_in, d_out) = if any { ("[$]", "[$]") } else { ("[<]", "[>]") };

    let ends = crossing_ends(mol, &inside, &crossing)?;
    let side = outside_sides(mol, &inside, &ends)?;
    // Repeat unit: SRU atoms plus the two outer atoms as dummies.
    let unit_atoms: Vec<AtomIdx> = (0..mol.atom_count() as u32)
        .map(AtomIdx)
        .filter(|a| inside[a.0 as usize] || ends.iter().any(|&(_, o)| o == *a))
        .collect();
    let unit = fragment_with_dummies(
        doc,
        &unit_atoms,
        &[(ends[0].1, LEFT_OUTER), (ends[1].1, RIGHT_OUTER)],
    )?;
    let unit_text = rooted_text(&unit, LEFT_OUTER)?
        .replacen(&format!("[*:{LEFT_OUTER}]"), d_in, 1)
        .replacen(&format!("[*:{RIGHT_OUTER}]"), d_out, 1);

    let sides = [
        end_group_text(doc, &side, ends[0], 0)?,
        end_group_text(doc, &side, ends[1], 1)?,
    ];
    // Terminal descriptors are only recognizable next to a unit descriptor;
    // when the tail descriptor sits in a branch, leave them implied (the
    // first-written descriptor then faces the left end).
    let (open, close) = if any || !unit_text.ends_with(d_out) {
        ("", "")
    } else {
        ("[>]", "[<]")
    };
    Ok(format!(
        "{}{{{open}{unit_text}{close}}}{}",
        sides[0], sides[1]
    ))
}

/// `(inside atom, outside atom)` of each crossing bond.
fn crossing_ends(
    mol: &Molecule,
    inside: &[bool],
    crossing: &[BondIdx],
) -> Result<Vec<(AtomIdx, AtomIdx)>, BigSmilesError> {
    let mut ends = Vec::new();
    for &b in crossing {
        let bond = mol.bond(b);
        if !matches!(bond.order, BondOrder::Single) {
            return Err(unsupported("SRU crossing bonds other than single"));
        }
        let (i, o) = if inside[bond.atom1.0 as usize] {
            (bond.atom1, bond.atom2)
        } else {
            (bond.atom2, bond.atom1)
        };
        if [i, o]
            .iter()
            .any(|&a| mol.atom(a).chirality != Chirality::None)
        {
            return Err(unsupported("stereo on an atom of an SRU crossing bond"));
        }
        ends.push((i, o));
    }
    Ok(ends)
}

/// For each atom outside the SRU, which crossing bond's side it is on.
fn outside_sides(
    mol: &Molecule,
    inside: &[bool],
    ends: &[(AtomIdx, AtomIdx)],
) -> Result<Vec<Option<usize>>, BigSmilesError> {
    let mut side = vec![None; mol.atom_count()];
    for (k, &(_, o)) in ends.iter().enumerate() {
        let mut stack = vec![o];
        while let Some(a) = stack.pop() {
            if inside[a.0 as usize] {
                continue;
            }
            match side[a.0 as usize] {
                Some(s) if s == k => continue,
                Some(_) => return Err(unsupported("the two ends of the SRU are connected")),
                None => {}
            }
            side[a.0 as usize] = Some(k);
            stack.extend(mol.neighbors(a).map(|(n, _)| n));
        }
    }
    if (0..mol.atom_count()).any(|a| !inside[a] && side[a].is_none()) {
        return Err(unsupported("atoms outside the polymer chain"));
    }
    Ok(side)
}

/// SMILES of the end group on side `k` (empty for a `*` end), written so
/// that it bonds to the stochastic object: ending at the attachment atom on
/// the left, starting at it on the right.
fn end_group_text(
    doc: &AnnotatedMolecule,
    side: &[Option<usize>],
    (i, o): (AtomIdx, AtomIdx),
    k: usize,
) -> Result<String, BigSmilesError> {
    let mol = doc.molecule();
    if mol.atom(o).wildcard && mol.neighbors(o).count() == 1 {
        return Ok(String::new());
    }
    let atoms: Vec<AtomIdx> = (0..mol.atom_count() as u32)
        .map(AtomIdx)
        .filter(|a| side[a.0 as usize] == Some(k) || *a == i)
        .collect();
    let frag = fragment_with_dummies(doc, &atoms, &[(i, LEFT_OUTER)])?;
    let text = rooted_text(&frag, LEFT_OUTER)?;
    let rest = text
        .strip_prefix(&format!("[*:{LEFT_OUTER}]"))
        .ok_or_else(|| unsupported("end group writer"))?;
    if k == 0 {
        ends_last(rest)
    } else {
        Ok(rest.to_string())
    }
}

/// `atoms` of `doc` as a molecule, with each `(atom, map)` replaced by a
/// `[*:map]` dummy in place (same neighbour position).
fn fragment_with_dummies(
    doc: &AnnotatedMolecule,
    atoms: &[AtomIdx],
    dummies: &[(AtomIdx, u16)],
) -> Result<Molecule, BigSmilesError> {
    if let Some(m) = doc
        .molecule()
        .atoms()
        .filter_map(|(_, a)| a.atom_map)
        .find(|&m| m >= RESERVED_MAPS)
    {
        return Err(unsupported(format!(
            "atom classes >= {RESERVED_MAPS} are reserved (found {m})"
        )));
    }
    let mut doc = doc.clone();
    for &(a, map) in dummies {
        let mut dummy = Atom::new(Element::C);
        dummy.wildcard = true;
        dummy.atom_map = Some(map);
        doc = doc
            .replace_atom(a, dummy)
            .map_err(|e| unsupported(e.to_string()))?;
    }
    let (frag, _) = doc
        .extract_atoms(atoms)
        .map_err(|e| unsupported(e.to_string()))?;
    Ok(frag.into_molecule())
}

/// SMILES of `mol` starting at the dummy with class `map`.
fn rooted_text(mol: &Molecule, map: u16) -> Result<String, BigSmilesError> {
    let root = find_map(mol, map);
    let n = mol.atom_count() as u32;
    let order: Vec<AtomIdx> = std::iter::once(root)
        .chain((0..n).map(AtomIdx).filter(|&a| a != root))
        .collect();
    let reordered = mol
        .renumber_atoms(&order)
        .map_err(|e| unsupported(e.to_string()))?;
    let (text, _) = chematic_smiles::write_with_atom_order(&reordered);
    if text.contains('.') {
        return Err(unsupported("a disconnected repeat unit or end group"));
    }
    Ok(text)
}

/// Rewrite SMILES that starts with the attachment atom so that the atom is
/// the last main-chain atom: `CC(O)C` becomes `C(C(O)C)`, so a following
/// `{` bonds to it.
fn ends_last(smiles: &str) -> Result<String, BigSmilesError> {
    let bytes = smiles.as_bytes();
    let mut i = 0;
    // First atom.
    if bytes.first() == Some(&b'[') {
        i = smiles.find(']').ok_or_else(|| syntax("unclosed '['"))? + 1;
    } else if smiles.starts_with("Cl") || smiles.starts_with("Br") {
        i = 2;
    } else if !smiles.is_empty() {
        i = 1;
    }
    // Ring-bond digits (with optional bond symbols).
    loop {
        let mut j = i;
        while j < bytes.len() && matches!(bytes[j], b'-' | b'=' | b'#' | b'$' | b':' | b'/' | b'\\')
        {
            j += 1;
        }
        if j < bytes.len() && bytes[j].is_ascii_digit() {
            i = j + 1;
        } else if j + 2 < bytes.len() && bytes[j] == b'%' {
            i = j + 3;
        } else {
            break;
        }
    }
    // Branches.
    while i < bytes.len() && bytes[i] == b'(' {
        let mut depth = 0;
        let mut j = i;
        let mut in_bracket = false;
        while j < bytes.len() {
            match bytes[j] {
                b'[' => in_bracket = true,
                b']' => in_bracket = false,
                b'(' if !in_bracket => depth += 1,
                b')' if !in_bracket => {
                    depth -= 1;
                    if depth == 0 {
                        break;
                    }
                }
                _ => {}
            }
            j += 1;
        }
        i = j + 1;
    }
    let (head, chain) = smiles.split_at(i.min(smiles.len()));
    if chain.is_empty() {
        Ok(head.to_string())
    } else {
        Ok(format!("{head}({chain})"))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn ends_last_moves_the_attachment_atom_to_the_end() {
        for (input, expected) in [
            ("", ""),
            ("C", "C"),
            ("CC(O)C", "C(C(O)C)"),
            ("Cl", "Cl"),
            ("BrC", "Br(C)"),
            ("[Si](C)(C)C", "[Si](C)(C)(C)"),
            ("C([2H])([2H])[2H]", "C([2H])([2H])([2H])"),
            ("C=1CCCC=1", "C=1(CCCC=1)"),
            ("C%10CCCC%10", "C%10(CCCC%10)"),
        ] {
            assert_eq!(ends_last(input).unwrap(), expected, "{input}");
        }
        assert!(ends_last("[Si").is_err());
    }

    #[test]
    fn descriptor_tokens() {
        assert_eq!(descriptor_at("[]"), Some((None, 2)));
        assert!(descriptor_at("[$123]").is_none());
        assert!(descriptor_at("[<x]").is_none());
        assert!(descriptor_at("[C]").is_none());
        let (d, n) = descriptor_at("[>12]").unwrap();
        assert_eq!(n, 5);
        assert_eq!(d.unwrap().to_string(), "[>12]");
    }
}
