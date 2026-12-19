//! Bounded dictionary encoding for repeated SMILES rows.
use super::CompactStrings;
use std::{
    collections::{HashMap, HashSet},
    io::{self, Write},
};

pub(super) struct Dictionary<'a> {
    unique: Vec<&'a str>,
    ids: Vec<u32>,
}
impl<'a> Dictionary<'a> {
    pub(super) fn build(rows: &'a CompactStrings, limit: usize) -> Result<Self, String> {
        let mut map = HashMap::new();
        let mut unique = Vec::new();
        let mut ids = Vec::new();
        let mut expanded = 0usize;
        for row in rows.iter() {
            expanded = expanded
                .checked_add(row.len())
                .filter(|&n| n <= limit)
                .ok_or("expanded SMILES exceed max_metadata_bytes")?;
            let id = if let Some(&id) = map.get(row) {
                id
            } else {
                let id = u32::try_from(unique.len()).map_err(|_| "too many unique SMILES")?;
                u32::try_from(row.len()).map_err(|_| "SMILES too long")?;
                map.try_reserve(1)
                    .map_err(|_| "cannot allocate SMILES dictionary")?;
                unique
                    .try_reserve(1)
                    .map_err(|_| "cannot allocate SMILES dictionary")?;
                map.insert(row, id);
                unique.push(row);
                id
            };
            ids.try_reserve(1)
                .map_err(|_| "cannot allocate SMILES IDs")?;
            ids.push(id);
        }
        u32::try_from(unique.len()).map_err(|_| "too many unique SMILES")?;
        Ok(Self { unique, ids })
    }
    pub(super) fn write(&self, mut out: impl Write) -> io::Result<()> {
        out.write_all(&(self.unique.len() as u32).to_le_bytes())?;
        for row in &self.unique {
            out.write_all(&(row.len() as u32).to_le_bytes())?;
            out.write_all(row.as_bytes())?;
        }
        for id in &self.ids {
            out.write_all(&id.to_le_bytes())?;
        }
        Ok(())
    }
}

/// A verified dictionary and row map. Keep repeated strings once on reads;
/// only writers that need the expanded sequence materialize every row.
pub(super) struct DecodedDictionary {
    unique: CompactStrings,
    ids: Vec<u32>,
    expanded_bytes: usize,
}

impl DecodedDictionary {
    pub(super) fn expanded_bytes(&self) -> usize {
        self.expanded_bytes
    }

    /// Writers assign unique rows in first-seen order, with no unused or
    /// duplicate dictionary entries. Noncanonical but valid input must use
    /// the regular re-encoding path to preserve deterministic snapshots.
    pub(super) fn is_canonical(&self) -> Result<bool, String> {
        let mut unique = HashSet::new();
        unique
            .try_reserve(self.unique.len())
            .map_err(|_| "cannot allocate SMILES dictionary validation")?;
        for row in self.unique.iter() {
            if !unique.insert(row) {
                return Ok(false);
            }
        }
        let mut seen = Vec::new();
        seen.try_reserve_exact(self.unique.len())
            .map_err(|_| "cannot allocate SMILES dictionary validation")?;
        seen.resize(self.unique.len(), false);
        let mut next = 0usize;
        for &id in &self.ids {
            let id = id as usize;
            if !seen[id] {
                if id != next {
                    return Ok(false);
                }
                seen[id] = true;
                next += 1;
            }
        }
        Ok(next == self.unique.len())
    }

    pub(super) fn get(&self, index: usize) -> Option<&str> {
        self.unique.get(*self.ids.get(index)? as usize)
    }

    pub(super) fn expand(&self) -> Result<CompactStrings, String> {
        let mut rows = CompactStrings::default();
        for &id in &self.ids {
            rows.try_push(
                self.unique
                    .get(id as usize)
                    .ok_or("SMILES dictionary ID out of range")?,
            )?;
        }
        rows.shrink_to_fit();
        Ok(rows)
    }
}

pub(super) fn decode(data: &[u8], count: usize, limit: usize) -> Result<DecodedDictionary, String> {
    fn u32_at(data: &[u8], pos: &mut usize) -> Result<u32, String> {
        let end = pos.checked_add(4).ok_or("dictionary offset overflow")?;
        let bytes = data.get(*pos..end).ok_or("truncated SMILES dictionary")?;
        *pos = end;
        Ok(u32::from_le_bytes(bytes.try_into().expect("four bytes")))
    }
    let mut pos = 0;
    let unique_count = u32_at(data, &mut pos)? as usize;
    let ids_len = count.checked_mul(4).ok_or("SMILES ID size overflow")?;
    let available = data
        .len()
        .checked_sub(pos)
        .and_then(|n| n.checked_sub(ids_len))
        .ok_or("SMILES ID count exceeds data")?;
    if unique_count > count || unique_count > available / 4 {
        return Err("SMILES dictionary count exceeds rows or data".into());
    }
    let mut unique = CompactStrings::default();
    for _ in 0..unique_count {
        let len = u32_at(data, &mut pos)? as usize;
        let end = pos.checked_add(len).ok_or("dictionary offset overflow")?;
        let slice = data.get(pos..end).ok_or("truncated SMILES dictionary")?;
        unique.try_push(std::str::from_utf8(slice).map_err(|_| "invalid SMILES UTF-8")?)?;
        pos = end;
    }
    if data.len().checked_sub(pos) != Some(ids_len) {
        return Err("SMILES ID count differs from index".into());
    }
    let mut expanded = 0usize;
    let mut ids = Vec::new();
    ids.try_reserve_exact(count)
        .map_err(|_| "cannot allocate SMILES IDs")?;
    for _ in 0..count {
        let id = u32_at(data, &mut pos)? as usize;
        let row = unique.get(id).ok_or("SMILES dictionary ID out of range")?;
        expanded = expanded
            .checked_add(row.len())
            .filter(|&n| n <= limit)
            .ok_or("expanded SMILES exceed max_metadata_bytes")?;
        ids.push(u32::try_from(id).map_err(|_| "SMILES dictionary ID out of range")?);
    }
    unique.shrink_to_fit();
    Ok(DecodedDictionary {
        unique,
        ids,
        expanded_bytes: expanded,
    })
}
