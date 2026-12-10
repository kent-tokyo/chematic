//! Deposited connections kept or cut by an export.

use std::collections::{BTreeMap, HashMap};

use super::{Copy, MmcifExportConnection, MmcifExportLoss, Row};
use crate::{MmcifDepositedConnection, MmcifMacromolecule, MmcifStructureError};

pub(super) fn resolve(
    structure: &MmcifMacromolecule,
    rows: &[Row],
    copies: &[Copy],
    losses: &mut Vec<MmcifExportLoss>,
) -> Result<Vec<MmcifExportConnection>, MmcifStructureError> {
    let atoms = &structure.structure.document().parsed.atoms;
    // (copy, model) -> source row -> first output row
    let mut groups: BTreeMap<(usize, i32), HashMap<usize, usize>> = BTreeMap::new();
    for (output, row) in rows.iter().enumerate() {
        groups
            .entry((row.copy, atoms[row.atom_index].model_num))
            .or_default()
            .entry(row.atom_index)
            .or_insert(output);
    }
    let mut cache: HashMap<i32, Vec<MmcifDepositedConnection>> = HashMap::new();
    let mut kept = Vec::new();
    for ((copy, model), map) in groups {
        if let std::collections::hash_map::Entry::Vacant(slot) = cache.entry(model) {
            slot.insert(structure.deposited_connections(model, None)?);
        }
        for connection in &cache[&model] {
            let found: Vec<Option<usize>> = connection
                .endpoints
                .iter()
                .map(|endpoint| {
                    endpoint
                        .atom_indices
                        .iter()
                        .find_map(|row| map.get(row).copied())
                })
                .collect();
            if found.iter().all(Option::is_none) {
                continue;
            }
            let complete = connection
                .endpoints
                .iter()
                .zip(&found)
                .all(|(endpoint, row)| {
                    row.is_some() && endpoint.partner.requires_symmetry() != Some(true)
                });
            match (complete, found.as_slice()) {
                (true, &[Some(a), Some(b)]) => kept.push(MmcifExportConnection {
                    id: connection.id.clone(),
                    kind: connection.kind.clone(),
                    atom_indices: [a, b],
                }),
                (true, _) => losses.push(MmcifExportLoss::UnwrittenConnection {
                    id: connection.id.clone(),
                }),
                (false, _) => losses.push(MmcifExportLoss::CutConnection {
                    id: connection.id.clone(),
                    kind: connection.kind.clone(),
                    operation_ids: copies[copy].operation_ids.clone(),
                }),
            }
        }
    }
    Ok(kept)
}
