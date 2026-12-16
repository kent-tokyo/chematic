//! Search tools that report how far their search got: `find_mcs`,
//! `find_mcs_checked`.
//!
//! `find_mcs` and `find_mcs_checked` share input checks, the search
//! configuration and the result conversion; the checked form only adds
//! `search_status`, so on an exhaustive search the shared fields are equal.

#![forbid(unsafe_code)]

use chematic_core::Molecule;
use chematic_smarts::{McsConfig, McsOutcome, find_mcs_rdkit_checked};
use serde_json::{Value, json};

use super::{ToolCallError, parse_mol_arg, qmol_to_molecule};

const MCS_MIN_MOLECULES: usize = 2;
const MCS_MAX_MOLECULES: usize = 20;
const MCS_MAX_ATOMS: usize = 200;
const MCS_TIMEOUT_MS: u64 = 5_000;

/// The search settings both MCS tools use: RDKit `FindMCS` defaults
/// (`CompareOrder` bonds, bond-first; see [`find_mcs_rdkit_checked`]) with a
/// 5 s timeout.
fn mcs_config() -> McsConfig {
    McsConfig {
        timeout_ms: Some(MCS_TIMEOUT_MS),
        ..McsConfig::default()
    }
}

/// Parse and check `smiles_list`; `tool` names the tool in error messages.
fn mcs_inputs(args: &Value, tool: &str) -> Result<Vec<Molecule>, ToolCallError> {
    let smiles_list = args
        .get("smiles_list")
        .and_then(|v| v.as_array())
        .ok_or_else(|| ToolCallError::invalid_args("Missing or invalid smiles_list argument"))?;
    if smiles_list.len() < MCS_MIN_MOLECULES {
        return Err(ToolCallError::invalid_args(format!(
            "{tool} requires at least 2 molecules"
        )));
    }
    if smiles_list.len() > MCS_MAX_MOLECULES {
        return Err(ToolCallError::invalid_args(format!(
            "{tool} accepts at most 20 molecules"
        )));
    }
    let mols = smiles_list
        .iter()
        .map(|v| {
            v.as_str()
                .ok_or_else(|| ToolCallError::invalid_args("smiles_list must contain strings"))
                .and_then(parse_mol_arg)
        })
        .collect::<Result<Vec<_>, _>>()?;
    if mols.iter().any(|mol| mol.atom_count() > MCS_MAX_ATOMS) {
        return Err(ToolCallError::domain(
            "MOLECULE_TOO_LARGE",
            format!("{tool}: molecule exceeds 200-atom limit"),
        ));
    }
    Ok(mols)
}

/// Stable wire name of an MCS outcome.
fn search_status(outcome: &McsOutcome) -> &'static str {
    match outcome {
        McsOutcome::Exhaustive(_) => "exhaustive",
        McsOutcome::TimedOut(_) => "timed_out",
        McsOutcome::ResourceLimited(_) => "resource_limited",
    }
}

/// Run the search and convert the result: `(payload, search_status)`.
/// The payload holds the three fields `find_mcs` has always returned.
fn run_mcs(
    mols: &[Molecule],
    config: &McsConfig,
) -> (serde_json::Map<String, Value>, &'static str) {
    let refs: Vec<&Molecule> = mols.iter().collect();
    let outcome = find_mcs_rdkit_checked(&refs, config);
    let status = search_status(&outcome);
    let qmol = outcome.into_query();
    let payload = if qmol.atoms.is_empty() {
        json!({ "mcs": null, "atom_count": 0, "bond_count": 0 })
    } else {
        let mol = qmol_to_molecule(&qmol);
        json!({
            "mcs": chematic_smiles::canonical_smiles(&mol),
            "atom_count": qmol.atoms.len(),
            "bond_count": qmol.bonds.len()
        })
    };
    let Value::Object(map) = payload else {
        unreachable!("json! object literal")
    };
    (map, status)
}

pub(super) fn tool_find_mcs(args: &Value) -> Result<Value, ToolCallError> {
    let mols = mcs_inputs(args, "find_mcs")?;
    Ok(Value::Object(run_mcs(&mols, &mcs_config()).0))
}

pub(super) fn tool_find_mcs_checked(args: &Value) -> Result<Value, ToolCallError> {
    find_mcs_checked_with_config(args, &mcs_config())
}

/// `find_mcs_checked` with an explicit configuration, so tests can reach the
/// cut-off outcomes with a small budget instead of waiting out the timeout.
fn find_mcs_checked_with_config(args: &Value, config: &McsConfig) -> Result<Value, ToolCallError> {
    let mols = mcs_inputs(args, "find_mcs_checked")?;
    let (mut map, status) = run_mcs(&mols, config);
    map.insert("search_status".to_string(), json!(status));
    Ok(Value::Object(map))
}

#[cfg(test)]
#[path = "search_diagnostics_tests.rs"]
mod tests;
