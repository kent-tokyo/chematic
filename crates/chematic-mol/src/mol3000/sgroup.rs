//! V3000 SGroup and stereo-group parsing.

use super::*;

/// Validate references for the SGROUP kinds with a declared typed view.
///
/// Other SGROUP records deliberately remain opaque: accepting a new vendor
/// extension must not turn it into a guessed polymer or query interpretation.
/// Known records, however, must not retain dangling atom ids or duplicate
/// group ids, because either condition makes the typed projection ambiguous.
pub(super) fn validate_known_sgroup_references(
    payload: &str,
    atom_idx_map: &[(u32, AtomIdx)],
    seen_ids: &mut std::collections::HashSet<u32>,
) -> Result<(), String> {
    let Some(kind) = payload.split_whitespace().nth(1) else {
        return Ok(());
    };
    if !matches!(kind, "SUP" | "GEN" | "COP" | "DAT" | "EXT") {
        return Ok(());
    }

    let group = parse_v3000_sgroup_line(payload).map_err(|error| error.to_string())?;
    if !seen_ids.insert(group.id) {
        return Err(format!("duplicate typed SGROUP id {}", group.id));
    }
    for atom_id in group.atom_ids {
        if resolve_atom_idx(atom_id, atom_idx_map).is_none() {
            return Err(format!("SGROUP ATOMS references unknown atom id {atom_id}"));
        }
    }
    Ok(())
}

/// Look up the builder `AtomIdx` for a given V3000 1-based index.
pub(super) fn resolve_atom_idx(v3k_idx: u32, map: &[(u32, AtomIdx)]) -> Option<AtomIdx> {
    map.iter().find(|&&(k, _)| k == v3k_idx).map(|&(_, v)| v)
}

/// The semantic type token of a V3000 SGROUP record.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum V3000SGroupKind {
    Sup,
    Gen,
    Cop,
    Dat,
    Ext,
    Other(String),
}

/// A validated, typed view of one V3000 SGROUP logical line.
///
/// The original logical line remains in [`MolMetadata::v3000_sgroups`] for
/// lossless writing. Atom references stay as the file's 1-based V3000 IDs;
/// this view does not claim polymer expansion semantics.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct V3000SGroup {
    pub id: u32,
    pub kind: V3000SGroupKind,
    pub parent_id: Option<u32>,
    pub atom_ids: Vec<u32>,
    pub attributes: Vec<(String, String)>,
}

/// Parse and validate one V3000 SGROUP logical line.
pub fn parse_v3000_sgroup_line(line: &str) -> Result<V3000SGroup, MolParseError> {
    // V3000 list values contain spaces, e.g. `ATOMS=(2 1 2)` and
    // `BRKXYZ=(4 1 2 3 4)`, so whitespace is a separator only outside
    // balanced parentheses.
    let mut tokens = Vec::new();
    let mut start = None;
    let mut depth = 0usize;
    for (offset, ch) in line.char_indices() {
        if start.is_none() && !ch.is_whitespace() {
            start = Some(offset);
        }
        match ch {
            '(' => depth += 1,
            ')' => depth = depth.saturating_sub(1),
            _ => {}
        }
        if ch.is_whitespace()
            && depth == 0
            && let Some(begin) = start.take()
        {
            tokens.push(&line[begin..offset]);
        }
    }
    if let Some(begin) = start {
        tokens.push(&line[begin..]);
    }
    if tokens.len() < 3 {
        return Err(v3k_err(0, "SGROUP line needs id, type, and parent"));
    }
    let id = tokens[0]
        .parse::<u32>()
        .map_err(|_| v3k_err(0, "SGROUP id is not a non-negative integer"))?;
    if id == 0 {
        return Err(v3k_err(0, "SGROUP id must be non-zero"));
    }
    let kind = match tokens[1] {
        "SUP" => V3000SGroupKind::Sup,
        "GEN" => V3000SGroupKind::Gen,
        "COP" => V3000SGroupKind::Cop,
        "DAT" => V3000SGroupKind::Dat,
        "EXT" => V3000SGroupKind::Ext,
        other => V3000SGroupKind::Other(other.to_owned()),
    };
    let parent_raw = tokens[2]
        .parse::<u32>()
        .map_err(|_| v3k_err(0, "SGROUP parent is not a non-negative integer"))?;
    // A record without ATOMS (for example a DAT S-group that only annotates
    // its parent) has no atoms, as RDKit reads it.
    let atoms_inner = match line.find("ATOMS=(") {
        Some(atoms_start) => {
            let atoms_value_start = atoms_start + "ATOMS=(".len();
            let close = line[atoms_value_start..]
                .find(')')
                .map(|offset| atoms_value_start + offset)
                .ok_or_else(|| v3k_err(0, "SGROUP ATOMS value is not closed"))?;
            &line[atoms_value_start..close]
        }
        None => "0",
    };
    let mut atom_values = atoms_inner.split_whitespace();
    let declared = atom_values
        .next()
        .ok_or_else(|| v3k_err(0, "SGROUP ATOMS value is missing its count"))?
        .parse::<usize>()
        .map_err(|_| v3k_err(0, "SGROUP ATOMS count is not an integer"))?;
    let atom_ids: Result<Vec<u32>, MolParseError> = atom_values
        .map(|value| {
            let id = value
                .parse::<u32>()
                .map_err(|_| v3k_err(0, "SGROUP ATOMS contains a non-integer atom id"))?;
            if id == 0 {
                return Err(v3k_err(0, "SGROUP ATOMS contains atom id zero"));
            }
            Ok(id)
        })
        .collect();
    let atom_ids = atom_ids?;
    if atom_ids.len() != declared {
        return Err(v3k_err(
            0,
            format!(
                "SGROUP ATOMS declares {declared} ids but contains {}",
                atom_ids.len()
            ),
        ));
    }
    let attributes = tokens[3..]
        .iter()
        .filter_map(|token| token.split_once('='))
        .filter(|(key, _)| *key != "ATOMS")
        .map(|(key, value)| (key.to_owned(), value.to_owned()))
        .collect();
    Ok(V3000SGroup {
        id,
        kind,
        parent_id: (parent_raw != 0).then_some(parent_raw),
        atom_ids,
        attributes,
    })
}

/// Parse a V3000 COLLECTION line into a [`StereoGroup`].
///
/// Expected formats:
/// - `MDLV30/STEABS ATOMS=(3 1 2 3)` → `StereoGroupKind::Absolute`
/// - `MDLV30/STEREL1 ATOMS=(1 4)`    → `StereoGroupKind::Or(1)`
/// - `MDLV30/STERAC2 ATOMS=(1 6)`    → `StereoGroupKind::And(2)`
/// - `MDLV30/STEBABS BONDS=(1 2)`     → absolute bond stereo
/// - `MDLV30/STEBREL1 BONDS=(1 4)`    → `StereoGroupKind::Or(1)` bond stereo
/// - `MDLV30/STEBRAC2 BONDS=(1 6)`    → `StereoGroupKind::And(2)` bond stereo
///
/// `STEOR` and `STEAND` are also accepted as legacy input spellings, but the
/// writer uses the MDL tokens emitted by current RDKit.
pub(super) struct ParsedStereoGroup {
    pub(super) group: StereoGroup,
    pub(super) bond_indices: Vec<BondIdx>,
}

pub(super) fn parse_stereo_group_kind(
    token: &str,
) -> Result<Option<(StereoGroupKind, &'static str)>, String> {
    let parsed = if token == "MDLV30/STEABS" {
        (StereoGroupKind::Absolute, "ATOMS")
    } else if token == "MDLV30/STEBABS" {
        (StereoGroupKind::Absolute, "BONDS")
    } else if let Some(id) = token
        .strip_prefix("MDLV30/STEREL")
        .or_else(|| token.strip_prefix("MDLV30/STEOR"))
    {
        (
            StereoGroupKind::Or(
                id.parse()
                    .map_err(|_| "COLLECTION OR group id is not an integer".to_string())?,
            ),
            "ATOMS",
        )
    } else if let Some(id) = token.strip_prefix("MDLV30/STEBREL") {
        (
            StereoGroupKind::Or(
                id.parse()
                    .map_err(|_| "COLLECTION OR group id is not an integer".to_string())?,
            ),
            "BONDS",
        )
    } else if let Some(id) = token
        .strip_prefix("MDLV30/STERAC")
        .or_else(|| token.strip_prefix("MDLV30/STEAND"))
    {
        (
            StereoGroupKind::And(
                id.parse()
                    .map_err(|_| "COLLECTION AND group id is not an integer".to_string())?,
            ),
            "ATOMS",
        )
    } else if let Some(id) = token.strip_prefix("MDLV30/STEBRAC") {
        (
            StereoGroupKind::And(
                id.parse()
                    .map_err(|_| "COLLECTION AND group id is not an integer".to_string())?,
            ),
            "BONDS",
        )
    } else {
        return Ok(None);
    };
    Ok(Some(parsed))
}

pub(super) fn parse_collection_member_ids(
    payload: &str,
    member_label: &str,
) -> Result<Vec<u32>, String> {
    let marker = format!("{member_label}=(");
    let members_start = payload
        .find(&marker)
        .ok_or_else(|| format!("COLLECTION line is missing {member_label}=(...)"))?;
    let after_paren = &payload[members_start + marker.len()..];
    let close = after_paren
        .find(')')
        .ok_or_else(|| format!("COLLECTION {member_label} value is not closed"))?;
    let values = after_paren[..close].split_whitespace().collect::<Vec<_>>();
    let Some((count, member_ids)) = values.split_first() else {
        return Err(format!("COLLECTION {member_label} value is empty"));
    };
    let declared = count
        .parse::<usize>()
        .map_err(|_| format!("COLLECTION {member_label} count is not an integer"))?;
    if member_ids.len() != declared {
        return Err(format!(
            "COLLECTION {member_label} declares {declared} ids but contains {}",
            member_ids.len()
        ));
    }
    let ids = member_ids
        .iter()
        .map(|id| {
            id.parse::<u32>()
                .map_err(|_| format!("COLLECTION {member_label} contains a non-integer member id"))
        })
        .collect::<Result<Vec<_>, _>>()?;
    if ids.is_empty() {
        let member_kind = if member_label == "ATOMS" {
            "atom"
        } else {
            "bond"
        };
        return Err(format!(
            "COLLECTION {member_label} has no {member_kind} ids"
        ));
    }
    Ok(ids)
}

pub(super) fn parse_stereo_group_line(
    payload: &str,
    atom_idx_map: &[(u32, AtomIdx)],
    bond_idx_map: &[(u32, BondIdx)],
) -> Result<Option<ParsedStereoGroup>, String> {
    // First token is the group kind key.
    let Some(first_tok) = payload.split_whitespace().next() else {
        return Ok(None);
    };

    let Some((kind, member_label)) = parse_stereo_group_kind(first_tok)? else {
        return Ok(None);
    };
    let ids = parse_collection_member_ids(payload, member_label)?;

    let (atom_indices, bond_indices) = if member_label == "ATOMS" {
        let atoms = ids
            .into_iter()
            .map(|v3k| {
                resolve_atom_idx(v3k, atom_idx_map)
                    .ok_or_else(|| format!("COLLECTION ATOMS references unknown atom id {v3k}"))
            })
            .collect::<Result<Vec<_>, _>>()?;
        (atoms, Vec::new())
    } else {
        let bonds = ids
            .into_iter()
            .map(|v3k| {
                bond_idx_map
                    .iter()
                    .find(|&&(source, _)| source == v3k)
                    .map(|&(_, idx)| idx)
                    .ok_or_else(|| format!("COLLECTION BONDS references unknown bond id {v3k}"))
            })
            .collect::<Result<Vec<_>, _>>()?;
        (Vec::new(), bonds)
    };

    let mut seen = std::collections::HashSet::new();
    let bond_indices = bond_indices
        .into_iter()
        .filter(|idx| seen.insert(*idx))
        .collect();
    Ok(Some(ParsedStereoGroup {
        group: StereoGroup::new(kind, atom_indices),
        bond_indices,
    }))
}
