//! `explain_smarts`: why a SMARTS pattern does or does not match a molecule.
//!
//! The match decision is the one `smarts_match` makes (`smarts_embeddings`:
//! the molecule as parsed, no aromaticity re-perception). Only when that says
//! "no match" is the explainer run, with
//! [`chematic_smarts::explain_substructure`] -- the explainer form with the
//! same matching semantics, not `explain_smarts`, which re-perceives the
//! target's aromaticity first. Each alternative SMARTS the explainer proposes
//! is passed back through `smarts_embeddings` and kept only if it matches.

#![forbid(unsafe_code)]

use chematic_core::Molecule;
use chematic_smarts::{
    AtomDiagnostic, Cause, Condition, ConditionSite, ExplainConfig, ExplainStatus, LimitReason,
    QueryMolecule, SubstructureExplanation, explain_substructure, parse_smarts,
};
use serde_json::{Value, json};

use super::{ToolCallError, get_str, parse_mol_arg, parse_smarts_arg, smarts_embeddings};

pub(super) fn tool_explain_smarts(args: &Value) -> Result<Value, ToolCallError> {
    explain_with_config(args, &ExplainConfig::default())
}

/// `explain_smarts` with explicit explainer limits, so tests can reach the
/// limit outcomes with small budgets.
/// Explaining a mismatch searches every query prefix.
const MAX_EXPLAIN_ATOMS: usize = 500;

fn explain_with_config(args: &Value, config: &ExplainConfig) -> Result<Value, ToolCallError> {
    let smarts = get_str(args, "smarts")?;
    let smiles = get_str(args, "smiles")?;
    let query = parse_smarts_arg(smarts)?;
    let mol = parse_mol_arg(smiles)?;
    super::check_atom_limit(&mol, MAX_EXPLAIN_ATOMS)?;
    Ok(explain_parsed(smarts, &query, &mol, config))
}

/// The report for an already parsed query and molecule.
pub(super) fn explain_parsed(
    smarts: &str,
    query: &QueryMolecule,
    mol: &Molecule,
    config: &ExplainConfig,
) -> Value {
    let embeddings = match smarts_embeddings(query, mol) {
        Ok(embeddings) => embeddings,
        Err(err) => {
            return json!({
                "status": "limit_exceeded",
                "matches": null,
                "summary": format!("Stopped: {}; whether {smarts} matches is not known.", err.legacy_message()),
                "match_atoms": [],
                "atom_diagnostics": [],
                "causes": [],
                "search_limit": "match_budget",
                "cause_search": "not_run",
                "attempts": 0,
                "unsupported_reason": null
            });
        }
    };
    if let Some(first) = embeddings.first() {
        return json!({
            "status": "matched",
            "matches": true,
            "summary": format!(
                "Match: {smarts} matches ({} embedding{}).",
                embeddings.len(),
                if embeddings.len() == 1 { "" } else { "s" }
            ),
            "match_atoms": first,
            "atom_diagnostics": [],
            "causes": [],
            "search_limit": null,
            "cause_search": "not_run",
            "attempts": 0,
            "unsupported_reason": null
        });
    }

    let mut report = explain_substructure(query, mol, config);
    report.query_smarts = Some(smarts.to_string());
    if report.status == ExplainStatus::Matched {
        // The explainer and smarts_match use the same matcher; a match here
        // would mean they disagree, so no explanation is offered.
        report = SubstructureExplanation::unsupported(
            "the explainer matched where smarts_match did not",
            report.query_atoms,
            report.target_atoms,
        );
        report.query_smarts = Some(smarts.to_string());
    }
    let causes: Vec<Value> = report
        .causes
        .iter()
        .map(|cause| cause_json(cause, mol))
        .collect();
    json!({
        "status": report.status.as_str(),
        "matches": false,
        "summary": report.summary().trim_end(),
        "match_atoms": [],
        "atom_diagnostics": report.atom_diagnostics.iter().map(diagnostic_json).collect::<Vec<_>>(),
        "causes": causes,
        "search_limit": report.limit.map(LimitReason::as_str),
        "cause_search": cause_search(&report, config),
        "attempts": report.attempts,
        "unsupported_reason": report.unsupported
    })
}

/// How far the search for causes went.
fn cause_search(report: &SubstructureExplanation, config: &ExplainConfig) -> &'static str {
    match report.status {
        ExplainStatus::Unsupported | ExplainStatus::Matched => "not_run",
        _ if report.limit.is_some() => "stopped_at_limit",
        ExplainStatus::Explained if report.causes.len() >= config.max_causes => "capped",
        // Relaxations are tried smallest first; once one size yields causes,
        // larger ones are not tried.
        ExplainStatus::Explained => "smallest_only",
        _ => "complete",
    }
}

fn condition_json(c: &Condition) -> Value {
    let (site, query_atom, query_bond, query_atoms) = match c.site {
        ConditionSite::Atom(a) => ("atom", Some(a), None, vec![a]),
        ConditionSite::Bond { bond, atoms } => ("bond", None, Some(bond), vec![atoms.0, atoms.1]),
    };
    json!({
        "site": site,
        "query_atom": query_atom,
        "query_bond": query_bond,
        "query_atoms": query_atoms,
        "kind": c.kind.as_str(),
        "smarts": c.smarts,
        "requirement": c.requirement
    })
}

/// `smarts` if it parses and matches `mol` under `smarts_match`'s semantics.
fn rechecked(smarts: Option<&String>, mol: &Molecule) -> Option<String> {
    let smarts = smarts?;
    let query = parse_smarts(smarts).ok()?;
    match smarts_embeddings(&query, mol) {
        Ok(embeddings) if !embeddings.is_empty() => Some(smarts.clone()),
        _ => None,
    }
}

fn cause_json(cause: &Cause, mol: &Molecule) -> Value {
    json!({
        "conditions": cause.relaxed.iter().map(condition_json).collect::<Vec<_>>(),
        "target_atoms": cause.mapping,
        "observations": cause.observations.iter().map(|o| json!({
            "condition": o.condition,
            "target_atoms": o.target_atoms,
            "target_bond": o.target_bond,
            "value": o.value
        })).collect::<Vec<_>>(),
        "relaxed_smarts": rechecked(cause.relaxed_smarts.as_ref(), mol),
        "alternative_smarts": rechecked(cause.alternative_smarts.as_ref(), mol),
        "nested_summary": cause.nested.as_ref().map(|n| n.summary().trim_end().to_string())
    })
}

fn diagnostic_json(d: &AtomDiagnostic) -> Value {
    json!({
        "query_atom": d.query_atom,
        "smarts": d.smarts,
        "terms": d.terms.iter().map(|t| json!({
            "kind": t.condition.kind.as_str(),
            "smarts": t.condition.smarts,
            "requirement": t.condition.requirement,
            "satisfied_alone": t.satisfied_alone,
            "others_satisfied": t.others_satisfied,
            "observed": t.observed.iter().map(|(value, count)| json!({ "value": value, "count": count })).collect::<Vec<_>>()
        })).collect::<Vec<_>>()
    })
}

#[cfg(test)]
#[path = "smarts_explain_tests.rs"]
mod tests;
