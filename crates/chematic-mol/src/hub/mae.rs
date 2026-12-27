//! Hub reader and writer for Schrödinger Maestro files (`mae`).
//!
//! Each `f_m_ct` block is one structure: elements, formal and partial
//! charges, coordinates, bonds with Kekulé orders, tetrahedral labels
//! (`s_st_Chirality_*`), double-bond labels (`s_st_EZ_*`), the title and
//! the other structure-level properties. Without labels, stereo comes from
//! the coordinates.

use std::collections::HashMap;
use std::fmt::Write as _;

use chematic_core::{Atom, AtomIdx, BondOrder, Element, Molecule, MoleculeBuilder};

use super::cml_stereo::{set_cis_trans, set_parity};
use super::graph::{graph, positions, stereo_double_bonds, stereo_from_3d};
use super::write_more::first_line;
use super::{HubOptions, HubStructure};

/// `None` when `id` is not this format.
pub(super) fn read(id: &str, text: &str) -> Option<Result<Vec<HubStructure>, String>> {
    (id == "mae").then(|| read_mae(text))
}

// ---------------------------------------------------------------- tokens

/// Words, quoted strings (unescaped) and `#` comments removed.
fn tokens(text: &str) -> Result<Vec<(String, bool)>, String> {
    let mut out = Vec::new();
    let mut chars = text.chars().peekable();
    while let Some(&c) = chars.peek() {
        if c.is_whitespace() {
            chars.next();
        } else if c == '#' {
            chars.next();
            for d in chars.by_ref() {
                if d == '#' {
                    break;
                }
            }
        } else if c == '"' {
            chars.next();
            let mut word = String::new();
            loop {
                match chars.next() {
                    Some('\\') => word.extend(chars.next()),
                    Some('"') => break,
                    Some(d) => word.push(d),
                    None => return Err("mae: unterminated string".into()),
                }
            }
            out.push((word, true));
        } else {
            let mut word = String::new();
            while let Some(&d) = chars.peek() {
                if d.is_whitespace() {
                    break;
                }
                word.push(d);
                chars.next();
            }
            out.push((word, false));
        }
    }
    Ok(out)
}

#[derive(Default)]
struct Block {
    name: String,
    /// Scalar properties, in file order.
    values: Vec<(String, String)>,
    /// Column names and rows of an indexed block.
    columns: Vec<String>,
    rows: Vec<Vec<Option<String>>>,
    children: Vec<Block>,
}

struct Parser {
    tokens: std::vec::IntoIter<(String, bool)>,
}

impl Parser {
    fn next(&mut self) -> Result<(String, bool), String> {
        self.tokens
            .next()
            .ok_or_else(|| "mae: file ends inside a block".into())
    }

    fn is(token: &(String, bool), text: &str) -> bool {
        !token.1 && token.0 == text
    }

    /// Names up to `:::`.
    fn names(&mut self, first: Option<(String, bool)>) -> Result<Vec<String>, String> {
        let mut out = Vec::new();
        let mut token = match first {
            Some(t) => t,
            None => self.next()?,
        };
        while !Self::is(&token, ":::") {
            out.push(token.0);
            token = self.next()?;
        }
        Ok(out)
    }

    fn indexed(&mut self, name: String, count: usize) -> Result<Block, String> {
        let columns = self.names(None)?;
        let mut rows = Vec::new();
        loop {
            let token = self.next()?;
            if Self::is(&token, ":::") {
                break;
            }
            // The row index, then one value per column.
            let mut row = Vec::with_capacity(columns.len());
            for _ in &columns {
                let v = self.next()?;
                row.push((!Self::is(&v, "<>")).then_some(v.0));
            }
            rows.push(row);
        }
        if rows.len() != count {
            return Err(format!("mae: {name} declares {count} rows"));
        }
        if !Self::is(&self.next()?, "}") {
            return Err(format!("mae: {name} is not closed"));
        }
        Ok(Block {
            name,
            columns,
            rows,
            ..Block::default()
        })
    }

    /// The body of a block whose `{` was consumed.
    fn block(&mut self, name: String, depth: usize) -> Result<Block, String> {
        if depth > 8 {
            return Err("mae: blocks nested too deeply".into());
        }
        let mut token = self.next()?;
        let mut names = Vec::new();
        while !Self::is(&token, ":::") {
            // A block with sub-blocks only, such as `p_m_ct`.
            if Self::is(&token, "}") {
                return Ok(Block {
                    name,
                    ..Block::default()
                });
            }
            names.push(token.0);
            token = self.next()?;
        }
        let mut values = Vec::with_capacity(names.len());
        for n in names {
            let v = self.next()?;
            if !Self::is(&v, "<>") {
                values.push((n, v.0));
            }
        }
        let mut children = Vec::new();
        loop {
            let head = self.next()?;
            if Self::is(&head, "}") {
                break;
            }
            if !Self::is(&self.next()?, "{") {
                return Err(format!("mae: expected '{{' after {:?}", head.0));
            }
            let child = match head.0.split_once('[') {
                Some((n, count)) => {
                    let count = count
                        .trim_end_matches(']')
                        .parse()
                        .map_err(|_| format!("mae: bad block size in {:?}", head.0))?;
                    self.indexed(n.to_string(), count)?
                }
                None => self.block(head.0, depth + 1)?,
            };
            children.push(child);
        }
        Ok(Block {
            name,
            values,
            children,
            ..Block::default()
        })
    }

    fn file(&mut self) -> Result<Vec<Block>, String> {
        let mut out = Vec::new();
        while let Some(token) = self.tokens.next() {
            let name = if Self::is(&token, "{") {
                String::new()
            } else {
                if !Self::is(&self.next()?, "{") {
                    return Err(format!("mae: expected '{{' after {:?}", token.0));
                }
                token.0
            };
            out.push(self.block(name, 0)?);
        }
        Ok(out)
    }
}

// ---------------------------------------------------------------- reader

impl Block {
    fn value(&self, key: &str) -> Option<&str> {
        self.values
            .iter()
            .find(|(k, _)| k == key)
            .map(|(_, v)| v.as_str())
    }

    fn column(&self, key: &str) -> Option<usize> {
        self.columns.iter().position(|c| c == key)
    }

    fn cell(&self, row: usize, column: Option<usize>) -> Option<&str> {
        self.rows.get(row)?.get(column?)?.as_deref()
    }

    fn child(&self, name: &str) -> Option<&Block> {
        self.children.iter().find(|c| c.name == name)
    }
}

fn number<T: std::str::FromStr>(v: Option<&str>, what: &str) -> Result<T, String> {
    v.and_then(|v| v.parse().ok())
        .ok_or_else(|| format!("mae: missing or bad {what}"))
}

struct Atoms {
    builder: MoleculeBuilder,
    positions: Vec<[f64; 3]>,
    partial: Vec<f64>,
}

fn atoms(block: &Block) -> Result<Atoms, String> {
    let z = block.column("i_m_atomic_number");
    let xyz = ["r_m_x_coord", "r_m_y_coord", "r_m_z_coord"].map(|c| block.column(c));
    let charge = block.column("i_m_formal_charge");
    let partial = block.column("r_m_charge1");
    let isotope = block.column("i_m_isotope");
    let mut out = Atoms {
        builder: MoleculeBuilder::new(),
        positions: Vec::new(),
        partial: Vec::new(),
    };
    for row in 0..block.rows.len() {
        let z: i32 = number(block.cell(row, z), "atomic number")?;
        let mut atom = match u8::try_from(z).ok().and_then(Element::from_atomic_number) {
            Some(e) => Atom::new(e),
            // Zero and negative numbers are lone pairs and dummies.
            None if z <= 0 => {
                let mut a = Atom::new(Element::C);
                a.wildcard = true;
                a
            }
            None => return Err(format!("mae: no element {z}")),
        };
        if let Some(q) = block.cell(row, charge) {
            atom.charge = number(Some(q), "formal charge")?;
        }
        if let Some(n) = block.cell(row, isotope) {
            let n: u16 = number(Some(n), "isotope")?;
            atom.isotope = (n != 0).then_some(n);
        }
        out.builder.add_atom(atom);
        let mut p = [0.0; 3];
        for (v, column) in p.iter_mut().zip(xyz) {
            *v = number::<f64>(block.cell(row, column), "coordinate")?;
            if !v.is_finite() {
                return Err("mae: non-finite coordinate".into());
            }
        }
        out.positions.push(p);
        if let Some(q) = block.cell(row, partial) {
            out.partial.push(number(Some(q), "partial charge")?);
        }
    }
    Ok(out)
}

fn bonds(block: &Block, a: &mut Atoms) -> Result<(), String> {
    let from = block.column("i_m_from");
    let to = block.column("i_m_to");
    let order = block.column("i_m_order");
    let count = a.positions.len();
    let mut seen = HashMap::new();
    for row in 0..block.rows.len() {
        let end = |column| -> Result<usize, String> {
            number::<usize>(block.cell(row, column), "bond atom")?
                .checked_sub(1)
                .filter(|&i| i < count)
                .ok_or_else(|| "mae: bond atom out of range".to_string())
        };
        let (x, y) = (end(from)?, end(to)?);
        let code: i32 = number(block.cell(row, order), "bond order")?;
        // Older files list every bond from both ends.
        if seen.insert((x.min(y), x.max(y)), ()).is_some() {
            continue;
        }
        let order = match code {
            0 => BondOrder::Zero,
            1 => BondOrder::Single,
            2 => BondOrder::Double,
            3 => BondOrder::Triple,
            other => return Err(format!("mae: unsupported bond order {other}")),
        };
        a.builder
            .add_bond(AtomIdx(x as u32), AtomIdx(y as u32), order)
            .map_err(|e| format!("mae: {e}"))?;
    }
    Ok(())
}

/// The atom indices of a `_`-separated label, and its letters.
fn label(value: &str, count: usize) -> (Vec<AtomIdx>, Option<&str>) {
    let mut ids = Vec::new();
    let mut letters = None;
    for part in value.split('_') {
        match part.parse::<usize>() {
            Ok(i) if i >= 1 && i <= count => ids.push(AtomIdx(i as u32 - 1)),
            _ => letters = Some(part),
        }
    }
    (ids, letters)
}

/// `centre_R|S|ANR|ANS_n1_n2_n3[_n4]`: R is `@@` and S is `@` for the
/// listed neighbours, an implicit hydrogen last (RDKit's reading).
fn chirality(m: &mut Molecule, value: &str) {
    let (mut ids, letters) = label(value, m.atom_count());
    let sign = match letters.and_then(|l| l.chars().last()) {
        Some('R') => 1.0,
        Some('S') => -1.0,
        _ => return,
    };
    if ids.len() < 4 {
        return;
    }
    let centre = ids.remove(0);
    if ids.len() == 3 {
        ids.push(centre);
    }
    if let Ok(refs) = <[AtomIdx; 4]>::try_from(ids) {
        set_parity(m, centre, refs, sign);
    }
}

fn double_bond(m: &mut Molecule, value: &str) {
    let (ids, letters) = label(value, m.atom_count());
    let cis = match letters {
        Some("Z") => true,
        Some("E") => false,
        _ => return,
    };
    if let Ok(refs) = <[AtomIdx; 4]>::try_from(ids) {
        let _ = set_cis_trans(m, refs, cis);
    }
}

fn structure(ct: &Block) -> Result<HubStructure, String> {
    let mut a = atoms(
        ct.child("m_atom")
            .ok_or("mae: a structure without m_atom")?,
    )?;
    if a.positions.is_empty() {
        return Err("mae: a structure without atoms".into());
    }
    if let Some(b) = ct.child("m_bond") {
        bonds(b, &mut a)?;
    }
    let mut m = a.builder.build();
    let two_dimensional = a.positions.iter().all(|p| p[2] == 0.0);
    if two_dimensional {
        super::misc::ez_from_drawing(&mut m, &a.positions);
    } else {
        stereo_from_3d(&mut m, &a.positions);
    }
    for (key, value) in &ct.values {
        if key.starts_with("s_st_Chirality_") {
            chirality(&mut m, value);
        } else if key.starts_with("s_st_EZ_") {
            double_bond(&mut m, value);
        }
    }
    let partial = (a.partial.len() == a.positions.len()).then_some(a.partial);
    let title = ct.value("s_m_title").unwrap_or("").to_string();
    let mut s = HubStructure::from_molecule(m, Some(a.positions), title);
    s.two_dimensional = two_dimensional;
    s.partial_charges = partial;
    s.properties = ct
        .values
        .iter()
        .filter(|(k, _)| k != "s_m_title" && k != "i_m_ct_stereo_status" && !k.starts_with("s_st_"))
        .cloned()
        .collect();
    Ok(s)
}

fn read_mae(text: &str) -> Result<Vec<HubStructure>, String> {
    let mut parser = Parser {
        tokens: tokens(text)?.into_iter(),
    };
    parser
        .file()?
        .iter()
        .filter(|b| b.name == "f_m_ct")
        .map(structure)
        .collect()
}

// ---------------------------------------------------------------- writer

fn quote(value: &str) -> String {
    let plain = !value.is_empty()
        && value != "<>"
        && value != ":::"
        && !value.contains(|c: char| c.is_whitespace() || "\"\\#{}".contains(c));
    if plain {
        return value.to_string();
    }
    let body = value.replace('\\', "\\\\").replace('"', "\\\"");
    format!("\"{body}\"")
}

/// A property name Maestro accepts: `type_owner_name`.
fn property_name(key: &str) -> String {
    let clean: String = key
        .chars()
        .map(|c| if c.is_whitespace() { '_' } else { c })
        .collect();
    let typed = ["s_", "i_", "r_", "b_"]
        .iter()
        .any(|p| clean.starts_with(p));
    if typed {
        clean
    } else {
        format!("s_user_{clean}")
    }
}

fn labels(m: &Molecule) -> Vec<(String, String)> {
    let mut out = Vec::new();
    let mut n = 0;
    for (i, _) in m.atoms() {
        let Some((refs, parity)) = crate::cml::atom_parity(m, i) else {
            continue;
        };
        // Listed neighbours in index order; the hydrogen or lone pair last.
        let mut order: Vec<u32> = refs.iter().copied().filter(|&r| r != i.0).collect();
        order.sort_unstable();
        let mut target = order.clone();
        if target.len() == 3 {
            target.push(i.0);
        }
        let mut current = refs;
        let mut sign = parity;
        for (k, &t) in target.iter().enumerate().take(4) {
            if let Some(at) = current.iter().position(|&r| r == t)
                && at != k
            {
                current.swap(at, k);
                sign = -sign;
            }
        }
        n += 1;
        let mut value = format!("{}_{}", i.0 + 1, if sign > 0 { "ANR" } else { "ANS" });
        for r in order {
            let _ = write!(value, "_{}", r + 1);
        }
        out.push((format!("s_st_Chirality_{n}"), value));
    }
    n = 0;
    for (a, b) in stereo_double_bonds(m) {
        let side = crate::stereo_depiction::marked_substituent;
        if let (Some((x, above_x)), Some((y, above_y))) = (side(m, a, b), side(m, b, a)) {
            n += 1;
            let letter = if above_x == above_y { "Z" } else { "E" };
            let value = format!("{}_{}_{}_{}_{letter}", x.0 + 1, a.0 + 1, b.0 + 1, y.0 + 1);
            out.push((format!("s_st_EZ_{n}"), value));
        }
    }
    out
}

fn block(s: &HubStructure, o: &HubOptions) -> Result<String, String> {
    let mut m = graph(s, o)?.into_owned();
    chematic_perception::kekulize_inplace(&mut m).map_err(|e| format!("mae: {e}"))?;
    let p: Vec<[f64; 3]> = match &s.positions {
        Some(_) => positions(s)?.to_vec(),
        None => {
            let (_, xy) = super::write::drawing(s, &m)?;
            xy.iter().map(|q| [q.0, q.1, 0.0]).collect()
        }
    };
    if p.len() != m.atom_count() {
        return Err("mae: coordinates do not match the atoms".into());
    }
    let mut properties = vec![("i_m_ct_stereo_status".to_string(), "1".to_string())];
    properties.push(("s_m_title".into(), first_line(&s.title)));
    properties.extend(labels(&m));
    for (k, v) in &s.properties {
        let name = property_name(k);
        if !properties.iter().any(|(n, _)| *n == name) {
            properties.push((name, v.clone()));
        }
    }
    let mut out = String::from("\nf_m_ct {\n");
    for (name, _) in &properties {
        let _ = writeln!(out, "  {name}");
    }
    out.push_str("  :::\n");
    for (_, value) in &properties {
        let _ = writeln!(out, "  {}", quote(value));
    }
    let partial = s
        .partial_charges
        .as_ref()
        .filter(|q| q.len() == m.atom_count());
    let _ = write!(
        out,
        "  m_atom[{}] {{\n    r_m_x_coord\n    r_m_y_coord\n    r_m_z_coord\n    \
         i_m_atomic_number\n    i_m_formal_charge\n",
        m.atom_count()
    );
    let isotopes = m.atoms().any(|(_, a)| a.isotope.is_some());
    if partial.is_some() {
        out.push_str("    r_m_charge1\n");
    }
    if isotopes {
        out.push_str("    i_m_isotope\n");
    }
    out.push_str("    :::\n");
    for ((i, a), q) in m.atoms().zip(&p) {
        let z = if a.wildcard {
            -2
        } else {
            i32::from(a.element.atomic_number())
        };
        let n = i.0 as usize;
        let _ = write!(
            out,
            "    {} {:.6} {:.6} {:.6} {z} {}",
            n + 1,
            q[0],
            q[1],
            q[2],
            a.charge
        );
        if let Some(c) = partial {
            let _ = write!(out, " {:.6}", c[n]);
        }
        if isotopes {
            let _ = write!(out, " {}", a.isotope.unwrap_or(0));
        }
        out.push('\n');
    }
    out.push_str("    :::\n  }\n");
    if m.bond_count() > 0 {
        let _ = write!(
            out,
            "  m_bond[{}] {{\n    i_m_from\n    i_m_to\n    i_m_order\n    :::\n",
            m.bond_count()
        );
        for (i, b) in m.bonds() {
            let order = match b.order {
                BondOrder::Zero | BondOrder::Dative => 0,
                BondOrder::Single | BondOrder::Up | BondOrder::Down => 1,
                BondOrder::Double => 2,
                BondOrder::Triple => 3,
                other => return Err(format!("mae cannot write a {other:?} bond")),
            };
            let _ = writeln!(
                out,
                "    {} {} {} {order}",
                i.0 + 1,
                b.atom1.0 + 1,
                b.atom2.0 + 1
            );
        }
        out.push_str("    :::\n  }\n");
    }
    out.push_str("}\n");
    Ok(out)
}

/// The version header and one `f_m_ct` block per structure.
pub(super) fn write(all: &[HubStructure], o: &HubOptions) -> Result<String, String> {
    let mut out = String::from("{\n  s_m_m2io_version\n  :::\n  2.0.0\n}\n");
    for s in all {
        out.push_str(&block(s, o)?);
    }
    Ok(out)
}
