use std::collections::{BTreeMap, HashMap};

use super::{MmcifSequenceAlias, MmcifStructureError, tables};
use crate::ccd::tokens::Token;

#[derive(Debug, Clone, Default)]
pub(super) struct Entity {
    pub(super) polymer_type: Option<String>,
    pub(super) canonical_sequence: Option<String>,
    pub(super) positions: BTreeMap<i64, Vec<String>>,
}

#[derive(Debug, Clone, Default)]
pub(super) struct Registration {
    pub(super) entities: HashMap<String, Entity>,
    pub(super) chains: HashMap<String, String>,
    pub(super) aliases: HashMap<String, HashMap<i64, Vec<MmcifSequenceAlias>>>,
    /// `_entity.type` by entity ID (polymer, non-polymer, water, branched...).
    pub(super) entity_types: HashMap<String, String>,
}

fn position(value: &str, category: &str) -> Result<i64, MmcifStructureError> {
    value
        .parse::<i64>()
        .ok()
        .filter(|&number| number > 0)
        .ok_or_else(|| tables::invalid(category, "sequence position"))
}

impl Registration {
    fn chain_entity(&mut self, chain: &str, entity: &str) -> Result<(), MmcifStructureError> {
        let stored = self
            .chains
            .entry(chain.to_owned())
            .or_insert_with(|| entity.to_owned());
        if stored == entity {
            Ok(())
        } else {
            Err(tables::invalid("struct_asym", "conflicting chain entity"))
        }
    }
}

pub(super) fn read(tokens: &[Token<'_>]) -> Result<Registration, MmcifStructureError> {
    let mut data = Registration::default();
    let tables = tables::read(
        tokens,
        &[
            "entity",
            "entity_poly",
            "entity_poly_seq",
            "struct_asym",
            "pdbx_poly_seq_scheme",
        ],
    )?;
    if let Some(table) = tables.get("entity") {
        read_entity_types(table, &mut data)?;
    }
    if let Some(table) = tables.get("entity_poly") {
        read_entity_poly(table, &mut data)?;
    }
    if let Some(table) = tables.get("entity_poly_seq") {
        for row in table.rows("entity_poly_seq") {
            let seq = position(row.require("num")?, "entity_poly_seq")?;
            let entry = data
                .entities
                .entry(row.require("entity_id")?.to_owned())
                .or_default();
            let component = row.require("mon_id")?;
            let components = entry.positions.entry(seq).or_default();
            if !components.iter().any(|item| item == component) {
                components.push(component.to_owned());
            }
        }
    }
    if let Some(table) = tables.get("struct_asym") {
        for row in table.rows("struct_asym") {
            data.chain_entity(row.require("id")?, row.require("entity_id")?)?;
        }
    }
    if let Some(table) = tables.get("pdbx_poly_seq_scheme") {
        for row in table.rows("pdbx_poly_seq_scheme") {
            let chain = row.require("asym_id")?;
            let entity = row.require("entity_id")?;
            let seq = position(row.require("seq_id")?, "pdbx_poly_seq_scheme")?;
            data.chain_entity(chain, entity)?;
            data.aliases
                .entry(chain.to_owned())
                .or_default()
                .entry(seq)
                .or_default()
                .push(MmcifSequenceAlias {
                    component_id: row.require("mon_id")?.to_owned(),
                    pdb_seq_num: row.get("pdb_seq_num").map(str::to_owned),
                    auth_seq_num: row.get("auth_seq_num").map(str::to_owned),
                    insertion_code: row.get("pdb_ins_code").map(str::to_owned),
                    author_chain_id: row.get("pdb_strand_id").map(str::to_owned),
                });
        }
    }
    Ok(data)
}

fn read_entity_types(
    table: &tables::Table<'_>,
    data: &mut Registration,
) -> Result<(), MmcifStructureError> {
    for row in table.rows("entity") {
        let id = row.require("id")?;
        if let Some(kind) = row.get("type") {
            data.entity_types
                .insert(id.to_owned(), kind.to_ascii_lowercase());
        }
    }
    Ok(())
}

fn read_entity_poly(
    table: &tables::Table<'_>,
    data: &mut Registration,
) -> Result<(), MmcifStructureError> {
    for row in table.rows("entity_poly") {
        let entity = row.require("entity_id")?.to_owned();
        let canonical_sequence = row
            .get("pdbx_seq_one_letter_code_can")
            .map(|value| value.chars().filter(|c| !c.is_whitespace()).collect());
        if data
            .entities
            .insert(
                entity,
                Entity {
                    polymer_type: row.get("type").map(str::to_owned),
                    canonical_sequence,
                    positions: BTreeMap::new(),
                },
            )
            .is_some()
        {
            return Err(tables::invalid("entity_poly", "duplicate entity"));
        }
    }
    Ok(())
}
