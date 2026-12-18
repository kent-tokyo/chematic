//! Hub reader and writer for reactions: MDL RXN (`rxn`) and reaction
//! SMILES (`rsmi`).
//!
//! A reaction travels through the hub as its component structures, each
//! tagged with the properties `reaction` (1-based reaction number) and
//! `reaction_role` (`reactant`, `agent` or `product`), and the reaction's
//! name as `reaction_title`. Any reader's output carrying these tags (an
//! SDF written from a reaction, say) can be written as a reaction again;
//! structures without them cannot.

use std::fmt::Write as _;

use chematic_core::Molecule;

use super::graph::oversized_v2000_atom_map;
use super::write::smiles_graph;
use super::{HubOptions, HubStructure};

const ROLES: [&str; 3] = ["reactant", "agent", "product"];

/// `None` when `id` is not one of these formats.
pub(super) fn read(id: &str, text: &str) -> Option<Result<Vec<HubStructure>, String>> {
    Some(match id {
        "rxn" => read_rxn(text),
        "rsmi" => read_rsmi(text),
        _ => return super::decks::read(id, text),
    })
}

pub(super) fn tag(mut s: HubStructure, reaction: usize, role: &str, title: &str) -> HubStructure {
    s.properties.retain(|(k, _)| !k.starts_with("reaction"));
    s.properties.push(("reaction".into(), reaction.to_string()));
    s.properties.push(("reaction_role".into(), role.into()));
    if !title.is_empty() {
        s.properties.push(("reaction_title".into(), title.into()));
    }
    s
}

// ---------------------------------------------------------------- RXN

/// One MOL block (from `$MOL` to `M  END`) as a hub structure.
fn mol_block(block: &str) -> Result<HubStructure, String> {
    let mut v = super::read::read("sdf", &format!("{block}\n$$$$\n"), &HubOptions::default())?;
    v.pop().ok_or_else(|| "empty MOL block".to_string())
}

fn read_rxn(text: &str) -> Result<Vec<HubStructure>, String> {
    let lines: Vec<&str> = text.lines().collect();
    let start = lines
        .iter()
        .position(|l| l.starts_with("$RXN"))
        .ok_or("RXN: no $RXN header")?;
    if lines[start].contains("V3000") {
        return read_rxn_v3000(text);
    }
    let title = lines.get(start + 1).map_or("", |t| t.trim());
    let counts = lines.get(start + 4).ok_or("RXN: no count line")?;
    let field = |k: usize| -> Result<usize, String> {
        let f = counts
            .get(3 * k..(3 * k + 3).min(counts.len()))
            .unwrap_or("")
            .trim();
        if f.is_empty() {
            return Ok(0);
        }
        f.parse()
            .map_err(|_| format!("RXN: bad count line {counts:?}"))
    };
    let (nr, np, na) = (field(0)?, field(1)?, field(2)?);
    let text_from = lines[start + 5..].join("\n");
    let blocks: Vec<&str> = text_from
        .split("$MOL")
        .skip(1)
        .map(|b| {
            b.strip_prefix("\r\n")
                .or_else(|| b.strip_prefix('\n'))
                .unwrap_or(b)
        })
        .collect();
    if blocks.len() != nr + np + na {
        return Err(format!(
            "RXN: count line names {} MOL blocks, file has {}",
            nr + np + na,
            blocks.len()
        ));
    }
    blocks
        .iter()
        .enumerate()
        .map(|(k, b)| {
            // Reactants, products, then agents (the optional third count).
            let role = if k < nr {
                "reactant"
            } else if k < nr + np {
                "product"
            } else {
                "agent"
            };
            Ok(tag(mol_block(b)?, 1, role, title))
        })
        .collect()
}

fn read_rxn_v3000(text: &str) -> Result<Vec<HubStructure>, String> {
    let r = crate::parse_rxn_v3000(text).map_err(|e| e.to_string())?;
    let title = text.lines().nth(1).unwrap_or("").trim();
    Ok(components(r, 1, title))
}

fn components(r: chematic_rxn::Reaction, n: usize, title: &str) -> Vec<HubStructure> {
    let part = |ms: Vec<Molecule>, role: &'static str| {
        ms.into_iter().map(move |m| {
            tag(
                HubStructure::from_molecule(m, None, String::new()),
                n,
                role,
                title,
            )
        })
    };
    part(r.reactants, "reactant")
        .chain(part(r.agents, "agent"))
        .chain(part(r.products, "product"))
        .collect()
}

// ---------------------------------------------------------------- reaction SMILES

/// One reaction per line; text after the reaction (and after a CXSMILES
/// `|...|` field) is its title.
fn read_rsmi(text: &str) -> Result<Vec<HubStructure>, String> {
    let mut out = Vec::new();
    let mut n = 0;
    for (k, line) in text.lines().enumerate() {
        let t = line.trim();
        if t.is_empty() || t.starts_with('#') {
            continue;
        }
        let (smiles, rest) = t.split_once(char::is_whitespace).unwrap_or((t, ""));
        let rest = rest.trim_start();
        let (r, title) = match rest.strip_prefix('|').and_then(|r| r.split_once('|')) {
            Some((cx, title)) => (
                chematic_rxn::parse_reaction_cxsmiles(&format!("{smiles} |{cx}|"))
                    .map_err(|e| format!("line {}: {e}", k + 1))?,
                title.trim(),
            ),
            None => (
                chematic_rxn::parse_reaction(smiles).map_err(|e| format!("line {}: {e}", k + 1))?,
                rest,
            ),
        };
        n += 1;
        out.extend(components(r, n, title));
    }
    if out.is_empty() {
        return Err("no reaction".into());
    }
    Ok(out)
}

// ---------------------------------------------------------------- writers

pub(super) struct Reaction<'a> {
    pub(super) title: &'a str,
    pub(super) parts: [Vec<&'a HubStructure>; 3],
}

/// Structures grouped into reactions by their `reaction` tag, in order.
pub(super) fn reactions(all: &[HubStructure]) -> Result<Vec<Reaction<'_>>, String> {
    let mut out: Vec<(String, Reaction)> = Vec::new();
    for (k, s) in all.iter().enumerate() {
        let (Some(n), Some(role)) = (s.property("reaction"), s.property("reaction_role")) else {
            return Err(format!(
                "structure {} is not part of a reaction (read a reaction format, or an SDF written from one)",
                k + 1
            ));
        };
        let slot = ROLES
            .iter()
            .position(|r| *r == role)
            .ok_or_else(|| format!("structure {}: unknown reaction role {role:?}", k + 1))?;
        if out.last().is_none_or(|(m, _)| m != n) {
            out.push((
                n.to_string(),
                Reaction {
                    title: s.property("reaction_title").unwrap_or(""),
                    parts: Default::default(),
                },
            ));
        }
        if let Some((_, r)) = out.last_mut() {
            r.parts[slot].push(s);
        }
    }
    Ok(out.into_iter().map(|(_, r)| r).collect())
}

pub(super) fn has_reaction_tags(all: &[HubStructure]) -> bool {
    all.iter()
        .any(|s| s.property("reaction").is_some() && s.property("reaction_role").is_some())
}

/// Write one reaction with its components placed around a horizontal arrow.
pub(super) fn write_cdxml(all: &[HubStructure], o: &HubOptions) -> Result<String, String> {
    let grouped = reactions(all)?;
    let [reaction] = grouped.as_slice() else {
        return Err(format!(
            "CDXML export holds one reaction, got {}",
            grouped.len()
        ));
    };
    if all.len() > crate::reaction_cdxml::MAX_REACTION_CDXML_COMPONENTS {
        return Err("CDXML export supports at most 32 reaction components".into());
    }
    let graphs = |structures: &[&HubStructure]| {
        structures
            .iter()
            .map(|s| super::graph::graph(s, o).map(|mol| mol.into_owned()))
            .collect::<Result<Vec<_>, _>>()
    };
    let graphs = chematic_rxn::Reaction {
        reactants: graphs(&reaction.parts[0])?,
        agents: graphs(&reaction.parts[1])?,
        products: graphs(&reaction.parts[2])?,
    };
    crate::reaction_cdxml::validate_graphs(&graphs).map_err(|e| e.to_string())?;

    let mut coordinates = Vec::with_capacity(all.len());
    let mut place =
        |structures: &[&HubStructure], molecules: &[Molecule], start: f64, above: bool| {
            // The hub coordinates use Å and y up. The reaction writer uses
            // a 30 point bond length and y down.
            const POINTS_PER_ANGSTROM: f64 = 30.0 / 1.5;
            const GAP: f64 = 30.0;
            let mut next = start;
            for (structure, molecule) in structures.iter().zip(molecules) {
                let (points, _) = super::graph::positions_or_layout(structure, molecule)?;
                let mut left = f64::INFINITY;
                let mut right = f64::NEG_INFINITY;
                let mut top = f64::INFINITY;
                let mut bottom = f64::NEG_INFINITY;
                for &[x, y, _] in &points {
                    left = left.min(x);
                    right = right.max(x);
                    top = top.min(y);
                    bottom = bottom.max(y);
                }
                let center_y = if above { top } else { (top + bottom) / 2.0 };
                let offset_y = if above { -GAP } else { 0.0 };
                coordinates.push(
                    points
                        .iter()
                        .map(|&[x, y, _]| {
                            [
                                next + (x - left) * POINTS_PER_ANGSTROM,
                                offset_y + (center_y - y) * POINTS_PER_ANGSTROM,
                            ]
                        })
                        .collect(),
                );
                next += (right - left) * POINTS_PER_ANGSTROM + GAP;
            }
            Ok::<_, String>(next)
        };
    let tail = place(&reaction.parts[0], &graphs.reactants, 0.0, false)?;
    let after_agents = place(&reaction.parts[1], &graphs.agents, tail, true)?;
    let head = after_agents.max(tail + 60.0);
    place(&reaction.parts[2], &graphs.products, head + 30.0, false)?;
    crate::write_reaction_cdxml_checked(&graphs, &coordinates, [[tail, 0.0], [head, 0.0]])
        .map_err(|e| e.to_string())
}

pub(super) fn write_rsmi(all: &[HubStructure], o: &HubOptions) -> Result<String, String> {
    let mut out = String::new();
    for r in reactions(all)? {
        let side = |part: &[&HubStructure]| -> Result<String, String> {
            let smiles = part
                .iter()
                .map(|s| Ok(chematic_smiles::write(&smiles_graph(s, o)?)))
                .collect::<Result<Vec<_>, String>>()?;
            Ok(smiles.join("."))
        };
        let _ = write!(
            out,
            "{}>{}>{}",
            side(&r.parts[0])?,
            side(&r.parts[1])?,
            side(&r.parts[2])?
        );
        if !r.title.is_empty() {
            let _ = write!(out, "\t{}", r.title);
        }
        out.push('\n');
    }
    Ok(out)
}

/// MDL RXN V2000; agents follow the products and are counted in the third
/// field of the count line.
pub(super) fn write_rxn(all: &[HubStructure], o: &HubOptions) -> Result<String, String> {
    let rs = reactions(all)?;
    if rs.len() != 1 {
        return Err(format!("RXN holds one reaction, got {}", rs.len()));
    }
    let r = &rs[0];
    if let Some(map) = all
        .iter()
        .filter_map(|s| s.molecule.as_ref())
        .find_map(oversized_v2000_atom_map)
    {
        return Err(format!(
            "RXN V2000 cannot represent atom map {map}; use RXN V3000 to preserve it"
        ));
    }
    let mut out = format!("$RXN\n{}\n      chematic\n\n", r.title);
    let _ = write!(out, "{:3}{:3}", r.parts[0].len(), r.parts[2].len());
    if !r.parts[1].is_empty() {
        let _ = write!(out, "{:3}", r.parts[1].len());
    }
    out.push('\n');
    for s in r.parts[0].iter().chain(&r.parts[2]).chain(&r.parts[1]) {
        let mut plain = (*s).clone();
        plain.properties.clear();
        let sdf = super::write::write("sdf", std::slice::from_ref(&plain), o)?;
        let block = sdf.split("M  END").next().unwrap_or("");
        let _ = write!(out, "$MOL\n{block}M  END\n");
    }
    Ok(out)
}
