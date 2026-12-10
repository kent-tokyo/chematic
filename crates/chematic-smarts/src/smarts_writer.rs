//! General SMARTS serialization for a [`QueryMolecule`].
//!
//! [`query_to_smarts`] writes every atom and bond primitive the parser
//! produces. Precedence is kept without parentheses (SMARTS has none inside
//! brackets): `!` binds tightest, then `&`, then `,`, then `;`. An expression
//! that cannot be written under those rules (for example an OR nested under
//! an AND that is itself under an OR) returns [`SmartsWriteError`].
//!
//! The writer is used to print diagnostics; callers that need a guarantee
//! re-parse the output and check it against a target (see
//! [`crate::explain`]).

use std::fmt;

use crate::match_chirality::query_has_positive_h_count;
use crate::mcs_smarts::{
    McsSmartsError, chirality_swapped, forest_layout_with, render_layout, validate_graph,
};
use crate::query::{AtomPrimitive, AtomQuery, BondPrimitive, BondQuery, QueryMolecule};

/// A query cannot be written as SMARTS.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum SmartsWriteError {
    /// Adjacency and bond lists disagree.
    InvalidGraph,
    /// An atom expression has no SMARTS spelling (operator nesting or an
    /// unsupported primitive value).
    UnwritableAtom,
    /// A bond expression has no SMARTS spelling.
    UnwritableBond,
    /// Tetrahedral chirality on an atom whose neighbours cannot be written in
    /// an order that keeps its parity.
    UnwritableChirality,
    /// More than 99 ring closures are open.
    TooManyRingClosures,
}

impl fmt::Display for SmartsWriteError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            Self::InvalidGraph => "query graph is inconsistent",
            Self::UnwritableAtom => "atom expression has no SMARTS spelling",
            Self::UnwritableBond => "bond expression has no SMARTS spelling",
            Self::UnwritableChirality => "chirality cannot be written with its parity",
            Self::TooManyRingClosures => "more than 99 ring closures",
        })
    }
}

impl std::error::Error for SmartsWriteError {}

fn from_mcs(e: McsSmartsError) -> SmartsWriteError {
    match e {
        McsSmartsError::InvalidGraph => SmartsWriteError::InvalidGraph,
        McsSmartsError::UnsupportedChirality => SmartsWriteError::UnwritableChirality,
        McsSmartsError::UnsupportedBondQuery => SmartsWriteError::UnwritableBond,
        McsSmartsError::TooManyRingClosures => SmartsWriteError::TooManyRingClosures,
        McsSmartsError::UnsupportedAtomQuery => SmartsWriteError::UnwritableAtom,
    }
}

/// Serialize `query` as SMARTS. An empty query serializes to `""`.
pub fn query_to_smarts(query: &QueryMolecule) -> Result<String, SmartsWriteError> {
    validate_graph(query).map_err(from_mcs)?;
    // Keep the query's own atom order where possible: only a chiral atom with
    // a bracket H must not start a component (its parity convention differs).
    let layout = forest_layout_with(query, &|i| {
        let q = &query.atoms[i].query;
        query_has_positive_h_count(q) && has_chirality(q)
    })
    .map_err(from_mcs)?;
    let mut atom_err = None;
    let mut bond_err = None;
    let atom_err_cell = std::cell::Cell::new(None);
    let bond_err_cell = std::cell::Cell::new(None);
    let result = render_layout(
        &layout,
        &|atom_idx, out| {
            let atom = &query.atoms[atom_idx];
            let swapped = || chirality_swapped(query, &layout, atom_idx);
            let mut body = String::new();
            if let Err(e) = write_atom_body(&atom.query, &swapped, &mut body) {
                atom_err_cell.set(Some(e));
                return Err(McsSmartsError::UnsupportedAtomQuery);
            }
            out.push('[');
            out.push_str(&body);
            if let Some(map) = atom.atom_map {
                out.push(':');
                out.push_str(&map.to_string());
            }
            out.push(']');
            Ok(())
        },
        &|bond_idx, from, out| {
            let bond = &query.bonds[bond_idx];
            let reversed = bond.atom1 != from;
            match bond_expression(&bond.query, reversed, Level::Low) {
                Ok(text) => {
                    out.push_str(&text);
                    Ok(())
                }
                Err(e) => {
                    bond_err_cell.set(Some(e));
                    Err(McsSmartsError::UnsupportedBondQuery)
                }
            }
        },
    );
    if let Some(e) = atom_err_cell.get() {
        atom_err = Some(e);
    }
    if let Some(e) = bond_err_cell.get() {
        bond_err = Some(e);
    }
    match result {
        Ok(text) => Ok(text),
        Err(e) => Err(atom_err.or(bond_err).unwrap_or_else(|| from_mcs(e))),
    }
}

/// Serialize one atom expression (without brackets). Tetrahedral chirality
/// is written as stored (no neighbour-order correction).
pub fn atom_query_to_smarts(query: &AtomQuery) -> Result<String, SmartsWriteError> {
    let mut out = String::new();
    write_atom_body(query, &|| Ok(false), &mut out)?;
    Ok(out)
}

/// Serialize one bond expression; an implicit bond is `""`.
pub fn bond_query_to_smarts(query: &BondQuery) -> Result<String, SmartsWriteError> {
    bond_expression(query, false, Level::Low)
}

/// Operator context an expression is written in.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
enum Level {
    /// Top level: `;` available.
    Low,
    /// Operand of `,`.
    Or,
    /// Operand of `&`.
    High,
    /// Operand of `!`.
    Not,
}

type Swapped<'a> = dyn Fn() -> Result<bool, McsSmartsError> + 'a;

fn write_atom_body(
    query: &AtomQuery,
    swapped: &Swapped<'_>,
    out: &mut String,
) -> Result<(), SmartsWriteError> {
    // Drop bare wildcard terms from a conjunction: `*&X` is `X`.
    let mut terms = Vec::new();
    flatten_and(query, &mut terms);
    let meaningful: Vec<&AtomQuery> = terms
        .iter()
        .copied()
        .filter(|t| !matches!(t, AtomQuery::Primitive(AtomPrimitive::Wildcard)))
        .collect();
    if meaningful.is_empty() {
        out.push('*');
        return Ok(());
    }
    // Fold an element symbol with an aromaticity term into the organic
    // spelling `C` / `c`, which is how the parser reads them back.
    let aromatic = meaningful
        .iter()
        .position(|t| matches!(t, AtomQuery::Primitive(AtomPrimitive::Aromatic(_))));
    let aromatic_flag = aromatic.map(|i| {
        matches!(
            meaningful[i],
            AtomQuery::Primitive(AtomPrimitive::Aromatic(true))
        )
    });
    let symbol = aromatic_flag.and_then(|flag| {
        meaningful.iter().position(|t| {
            matches!(t, AtomQuery::Primitive(AtomPrimitive::Symbol(s)) if symbol_spelling(s, flag).is_some())
        })
    });
    let mut parts: Vec<String> = Vec::new();
    let mut skip = [usize::MAX, usize::MAX];
    if let (Some(si), Some(ai)) = (symbol, aromatic) {
        let (
            AtomQuery::Primitive(AtomPrimitive::Symbol(s)),
            AtomQuery::Primitive(AtomPrimitive::Aromatic(a)),
        ) = (meaningful[si], meaningful[ai])
        else {
            unreachable!()
        };
        if let Some(text) = symbol_spelling(s, *a) {
            parts.push(text);
            skip = [si, ai];
        }
    }
    let needs_low = meaningful
        .iter()
        .enumerate()
        .any(|(i, t)| !skip.contains(&i) && matches!(t, AtomQuery::Or(..)));
    let level = if needs_low { Level::Low } else { Level::High };
    for (i, term) in meaningful.iter().enumerate() {
        if skip.contains(&i) {
            continue;
        }
        parts.push(atom_expression(
            term,
            swapped,
            if level == Level::Low {
                Level::Low
            } else {
                Level::High
            },
        )?);
    }
    let joiner = if needs_low { ";" } else { "&" };
    out.push_str(&parts.join(joiner));
    Ok(())
}

fn has_chirality(q: &AtomQuery) -> bool {
    match q {
        AtomQuery::Primitive(AtomPrimitive::Chirality(_)) => true,
        AtomQuery::Primitive(_) => false,
        AtomQuery::Not(a) => has_chirality(a),
        AtomQuery::And(a, b) | AtomQuery::Or(a, b) => has_chirality(a) || has_chirality(b),
    }
}

pub(crate) fn flatten_and<'q>(query: &'q AtomQuery, out: &mut Vec<&'q AtomQuery>) {
    match query {
        AtomQuery::And(a, b) => {
            flatten_and(a, out);
            flatten_and(b, out);
        }
        other => out.push(other),
    }
}

pub(crate) fn flatten_bond_and<'q>(query: &'q BondQuery, out: &mut Vec<&'q BondQuery>) {
    match query {
        BondQuery::And(a, b) => {
            flatten_bond_and(a, out);
            flatten_bond_and(b, out);
        }
        other => out.push(other),
    }
}

/// Organic / aromatic spelling the SMARTS parser accepts inside brackets.
fn symbol_spelling(symbol: &str, aromatic: bool) -> Option<String> {
    if !aromatic {
        // Any element symbol is valid uppercase inside brackets, except H,
        // which reads back as a hydrogen count.
        return (symbol != "H" && !symbol.is_empty()).then(|| symbol.to_string());
    }
    const AROMATIC: &[&str] = &[
        "B", "C", "N", "O", "P", "S", "Se", "As", "Te", "Si", "Ge", "Sb",
    ];
    AROMATIC
        .contains(&symbol)
        .then(|| symbol.to_ascii_lowercase())
}

fn atom_expression(
    query: &AtomQuery,
    swapped: &Swapped<'_>,
    level: Level,
) -> Result<String, SmartsWriteError> {
    match query {
        AtomQuery::Primitive(p) => atom_primitive(p, swapped),
        AtomQuery::Not(inner) => Ok(format!("!{}", atom_expression(inner, swapped, Level::Not)?)),
        AtomQuery::And(a, b) => {
            if let (
                AtomQuery::Primitive(AtomPrimitive::Symbol(sym)),
                AtomQuery::Primitive(AtomPrimitive::Aromatic(flag)),
            ) = (a.as_ref(), b.as_ref())
                && let Some(text) = symbol_spelling(sym, *flag)
            {
                return Ok(text);
            }
            if level == Level::Not {
                return Err(SmartsWriteError::UnwritableAtom);
            }
            let op = if level == Level::Low { ";" } else { "&" };
            let sub = if level == Level::Low {
                Level::Low
            } else {
                Level::High
            };
            // `;` operands may contain `,`; `&` operands may not.
            if sub == Level::High && (contains_or(a) || contains_or(b)) {
                return Err(SmartsWriteError::UnwritableAtom);
            }
            Ok(format!(
                "{}{op}{}",
                atom_expression(a, swapped, sub)?,
                atom_expression(b, swapped, sub)?
            ))
        }
        AtomQuery::Or(a, b) => {
            if level > Level::Or {
                return Err(SmartsWriteError::UnwritableAtom);
            }
            Ok(format!(
                "{},{}",
                atom_expression(a, swapped, Level::Or)?,
                atom_expression(b, swapped, Level::Or)?
            ))
        }
    }
}

fn contains_or(q: &AtomQuery) -> bool {
    match q {
        AtomQuery::Or(..) => true,
        AtomQuery::And(a, b) => contains_or(a) || contains_or(b),
        AtomQuery::Not(a) => contains_or(a),
        AtomQuery::Primitive(_) => false,
    }
}

fn atom_primitive(p: &AtomPrimitive, swapped: &Swapped<'_>) -> Result<String, SmartsWriteError> {
    Ok(match p {
        AtomPrimitive::AtomicNum(n) => format!("#{n}"),
        AtomPrimitive::Symbol(s) => match chematic_core::Element::from_symbol(s) {
            Some(e) => format!("#{}", e.atomic_number()),
            None => return Err(SmartsWriteError::UnwritableAtom),
        },
        AtomPrimitive::Aromatic(true) => "a".into(),
        AtomPrimitive::Aromatic(false) => "A".into(),
        AtomPrimitive::Charge(c) => format!("{c:+}"),
        AtomPrimitive::HCount(h) => format!("H{h}"),
        AtomPrimitive::ImplicitHCount(h) => format!("h{h}"),
        AtomPrimitive::Degree(d) => format!("D{d}"),
        AtomPrimitive::RingMembership(true) => "R".into(),
        AtomPrimitive::RingMembership(false) => "!R".into(),
        AtomPrimitive::RingSize(n) => format!("k{n}"),
        AtomPrimitive::MinRingSize(n) => format!("r{n}"),
        AtomPrimitive::Wildcard => "*".into(),
        AtomPrimitive::Recursive(sub) => format!("$({})", query_to_smarts(sub)?),
        AtomPrimitive::Valence(v) => format!("v{v}"),
        AtomPrimitive::RingBondCount(x) => format!("x{x}"),
        AtomPrimitive::Hybridization(h) => format!("^{h}"),
        AtomPrimitive::TotalConnectivity(x) => format!("X{x}"),
        AtomPrimitive::RingCount(n) => format!("R{n}"),
        AtomPrimitive::Isotope(m) => format!("{m}*"),
        AtomPrimitive::Chirality(kind @ (1 | 2)) => {
            let clockwise =
                (*kind == 2) ^ swapped().map_err(|_| SmartsWriteError::UnwritableChirality)?;
            if clockwise { "@@".into() } else { "@".into() }
        }
        AtomPrimitive::Chirality(_) => return Err(SmartsWriteError::UnwritableChirality),
        AtomPrimitive::HeteroNeighborCount(n) => format!("z{n}"),
        AtomPrimitive::AliphaticHeteroNeighborCount(n) => format!("Z{n}"),
        AtomPrimitive::HeavyDegree(n) => format!("d{n}"),
    })
}

fn bond_expression(
    query: &BondQuery,
    reversed: bool,
    level: Level,
) -> Result<String, SmartsWriteError> {
    Ok(match query {
        BondQuery::Any if level == Level::Low => String::new(),
        // An implicit bond inside an operator is "single or aromatic".
        BondQuery::Any => {
            if level > Level::Or {
                return Err(SmartsWriteError::UnwritableBond);
            }
            "-,:".into()
        }
        BondQuery::Primitive(p) => bond_primitive(p, reversed).into(),
        BondQuery::Not(inner) => format!("!{}", bond_expression(inner, reversed, Level::Not)?),
        BondQuery::And(a, b) => {
            if level == Level::Not {
                return Err(SmartsWriteError::UnwritableBond);
            }
            let (op, sub) = if level == Level::Low {
                (";", Level::Low)
            } else {
                ("&", Level::High)
            };
            let left = bond_expression(a, reversed, sub)?;
            let right = bond_expression(b, reversed, sub)?;
            if left.is_empty() || right.is_empty() {
                return Err(SmartsWriteError::UnwritableBond);
            }
            format!("{left}{op}{right}")
        }
        BondQuery::Or(a, b) => {
            if level > Level::Or {
                return Err(SmartsWriteError::UnwritableBond);
            }
            format!(
                "{},{}",
                bond_expression(a, reversed, Level::Or)?,
                bond_expression(b, reversed, Level::Or)?
            )
        }
    })
}

fn bond_primitive(p: &BondPrimitive, reversed: bool) -> &'static str {
    match (p, reversed) {
        (BondPrimitive::Single, _) => "-",
        (BondPrimitive::Double, _) => "=",
        (BondPrimitive::Triple, _) => "#",
        (BondPrimitive::Quadruple, _) => "$",
        (BondPrimitive::Aromatic, _) => ":",
        (BondPrimitive::Any, _) => "~",
        (BondPrimitive::Ring, _) => "@",
        (BondPrimitive::Up, false) | (BondPrimitive::Down, true) => "/",
        (BondPrimitive::Down, false) | (BondPrimitive::Up, true) => "\\",
        (BondPrimitive::DativeForward, false) | (BondPrimitive::DativeBackward, true) => "->",
        (BondPrimitive::DativeBackward, false) | (BondPrimitive::DativeForward, true) => "<-",
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{MatchConfig, find_matches_with_config, parse_smarts};

    fn round_trip(smarts: &str) -> String {
        let q = parse_smarts(smarts).unwrap();
        let text = query_to_smarts(&q).unwrap_or_else(|e| panic!("{smarts}: {e}"));
        let back = parse_smarts(&text).unwrap_or_else(|e| panic!("{smarts} -> {text}: {e}"));
        assert_eq!(back.atoms.len(), q.atoms.len(), "{smarts} -> {text}");
        assert_eq!(back.bonds.len(), q.bonds.len(), "{smarts} -> {text}");
        text
    }

    #[test]
    fn writes_common_queries() {
        assert_eq!(round_trip("C"), "[C]");
        assert_eq!(round_trip("c1ccccc1"), "[c]1[c][c][c][c][c]1");
        assert_eq!(round_trip("[CH3+]"), "[C&H3&+1]");
        assert_eq!(round_trip("[C;H1,H2]"), "[C;H1,H2]");
        assert_eq!(round_trip("C=,#C"), "[C]=,#[C]");
        assert_eq!(round_trip("[$(CC)]"), "[$([C][C])]");
        assert_eq!(round_trip("[13C]"), "[C&13*]");
        assert_eq!(round_trip("[!R]"), "[!R]");
        assert_eq!(round_trip("[se]"), "[se]");
        assert_eq!(round_trip("[C:3]"), "[C:3]");
        assert_eq!(round_trip("C->N"), "[C]->[N]");
        assert_eq!(round_trip("*"), "[*]");
        assert_eq!(round_trip("C-;@C"), "[C]-;@[C]");
        assert_eq!(round_trip("[#6]~[!#1]"), "[#6]~[!#1]");
    }

    #[test]
    fn round_trips_match_the_same_atoms() {
        let cases = [
            ("C[C@H](F)Cl", "[C@H](F)(Cl)C"),
            ("C[C@@H](F)Cl", "[C@H](F)(Cl)C"),
            ("F/C=C/F", "F/C=C/F"),
            ("F/C=C\\F", "F/C=C/F"),
            ("OC(=O)c1ccccc1", "[CX3](=O)[OX2H1]"),
            ("c1ccncc1", "[n;H0;+0]"),
        ];
        for (smiles, smarts) in cases {
            let mol = chematic_smiles::parse(smiles).unwrap();
            let q = parse_smarts(smarts).unwrap();
            let text = query_to_smarts(&q).unwrap();
            let back = parse_smarts(&text).unwrap();
            for chirality in [false, true] {
                let config = MatchConfig {
                    use_chirality: chirality,
                    ..Default::default()
                };
                let mut a: Vec<Vec<usize>> = find_matches_with_config(&q, &mol, &config)
                    .into_iter()
                    .map(|m| {
                        let mut v: Vec<usize> = m.values().map(|a| a.0 as usize).collect();
                        v.sort_unstable();
                        v
                    })
                    .collect();
                let mut b: Vec<Vec<usize>> = find_matches_with_config(&back, &mol, &config)
                    .into_iter()
                    .map(|m| {
                        let mut v: Vec<usize> = m.values().map(|a| a.0 as usize).collect();
                        v.sort_unstable();
                        v
                    })
                    .collect();
                a.sort();
                b.sort();
                assert_eq!(a, b, "{smiles} {smarts} -> {text} chirality={chirality}");
            }
        }
    }
}
