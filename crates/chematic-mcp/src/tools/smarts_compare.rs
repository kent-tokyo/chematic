//! `compare_smarts`: which molecules a SMARTS rewrite gains or loses.
//!
//! Both queries are parsed once and every molecule once; each molecule is
//! then matched against the old and the new query with `smarts_embeddings`,
//! the decision `smarts_match` makes, so each classification equals two
//! separate `smarts_match` calls. A molecule that does not parse, or whose
//! match hit a `smarts_match` limit, is reported as undetermined with the
//! reason and the rest are still classified. To see why one molecule changed
//! group, pass it and the query that misses it to `explain_smarts`.

#![forbid(unsafe_code)]

use std::collections::HashSet;

use chematic_chem::heavy_atom_count;
use chematic_core::Molecule;
use serde_json::{Value, json};

use super::{ToolCallError, get_str, parse_mol_arg, parse_smarts_arg, smarts_embeddings};

/// Most molecules accepted in one call.
pub(super) const MAX_COMPARE_MOLECULES: usize = 100;

/// One input row.
struct Row<'a> {
    id: &'a str,
    smiles: &'a str,
}

/// The rows, checked: 1-100 objects with string `id` and `smiles`, ids unique.
fn rows(args: &Value) -> Result<Vec<Row<'_>>, ToolCallError> {
    let list = args
        .get("molecules")
        .and_then(Value::as_array)
        .ok_or_else(|| ToolCallError::invalid_args("Missing or invalid molecules argument"))?;
    if list.is_empty() || list.len() > MAX_COMPARE_MOLECULES {
        return Err(ToolCallError::invalid_args(format!(
            "compare_smarts accepts 1 to {MAX_COMPARE_MOLECULES} molecules, got {}",
            list.len()
        )));
    }
    let mut seen = HashSet::new();
    let mut rows = Vec::with_capacity(list.len());
    for item in list {
        let field = |key: &str| {
            item.get(key).and_then(Value::as_str).ok_or_else(|| {
                ToolCallError::invalid_args(format!("each molecule needs a string {key}"))
            })
        };
        let row = Row {
            id: field("id")?,
            smiles: field("smiles")?,
        };
        if !seen.insert(row.id) {
            return Err(ToolCallError::Domain {
                code: "DUPLICATE_ID",
                message: format!("compare_smarts: duplicate molecule id '{}'", row.id),
                details: json!({ "id": row.id }),
            });
        }
        rows.push(row);
    }
    Ok(rows)
}

/// Parse one query argument, naming it in the error details.
fn query_arg(args: &Value, key: &str) -> Result<chematic_smarts::QueryMolecule, ToolCallError> {
    parse_smarts_arg(get_str(args, key)?).map_err(|err| match err {
        ToolCallError::Domain { code, message, .. } => ToolCallError::Domain {
            code,
            message: format!("{key}: {message}"),
            details: json!({ "argument": key }),
        },
        other => other,
    })
}

/// A molecule that moved between groups, with its size for the example.
struct Moved<'a> {
    row: &'a Row<'a>,
    heavy_atoms: usize,
}

/// `{count, ids, example}` for one direction. The example has the fewest
/// heavy atoms; ties keep input order.
fn direction_json(moved: &[Moved<'_>]) -> Value {
    let example = moved
        .iter()
        .enumerate()
        .min_by_key(|(i, m)| (m.heavy_atoms, *i))
        .map(|(_, m)| {
            json!({ "id": m.row.id, "smiles": m.row.smiles, "heavy_atoms": m.heavy_atoms })
        });
    json!({
        "count": moved.len(),
        "ids": moved.iter().map(|m| m.row.id).collect::<Vec<_>>(),
        "example": example
    })
}

pub(super) fn tool_compare_smarts(args: &Value) -> Result<Value, ToolCallError> {
    let old = query_arg(args, "old_smarts")?;
    let new = query_arg(args, "new_smarts")?;
    let rows = rows(args)?;

    let mut gained = Vec::new();
    let mut lost = Vec::new();
    let (mut both, mut neither) = (0usize, 0usize);
    let mut undetermined = Vec::new();
    for row in &rows {
        let mol: Molecule = match parse_mol_arg(row.smiles) {
            Ok(mol) => mol,
            Err(err) => {
                undetermined.push(json!({
                    "id": row.id,
                    "reason": "invalid_molecule",
                    "message": err.legacy_message()
                }));
                continue;
            }
        };
        let old_hit = smarts_embeddings(&old, &mol).map(|m| !m.is_empty());
        let new_hit = smarts_embeddings(&new, &mol).map(|m| !m.is_empty());
        let (old_hit, new_hit) = match (old_hit, new_hit) {
            (Ok(o), Ok(n)) => (o, n),
            (o, n) => {
                let reason = match (o.is_err(), n.is_err()) {
                    (true, true) => "both_match_limit",
                    (true, false) => "old_match_limit",
                    _ => "new_match_limit",
                };
                let message = o.err().or(n.err()).map(|e| e.legacy_message().to_string());
                undetermined.push(json!({ "id": row.id, "reason": reason, "message": message }));
                continue;
            }
        };
        let moved = || Moved {
            row,
            heavy_atoms: heavy_atom_count(&mol),
        };
        match (old_hit, new_hit) {
            (true, true) => both += 1,
            (false, false) => neither += 1,
            (false, true) => gained.push(moved()),
            (true, false) => lost.push(moved()),
        }
    }
    Ok(json!({
        "molecule_count": rows.len(),
        "gained": direction_json(&gained),
        "lost": direction_json(&lost),
        "both": { "count": both },
        "neither": { "count": neither },
        "undetermined": { "count": undetermined.len(), "molecules": undetermined }
    }))
}

#[cfg(test)]
#[path = "smarts_compare_tests.rs"]
mod tests;
