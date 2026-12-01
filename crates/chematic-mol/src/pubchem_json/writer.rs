use std::collections::{HashMap, HashSet};

use serde_json::{Value, json};

use super::{PubchemCompound, PubchemJsonError, error, parse_pubchem_json};

/// Write source PubChem compound records with edited conformer positions.
/// Atom identity, bonds, charge and the number and type of conformers must
/// match the source. All other source fields are retained unchanged.
pub fn write_pubchem_json(compounds: &[PubchemCompound]) -> Result<String, PubchemJsonError> {
    let mut sources = Vec::with_capacity(compounds.len());
    for (index, compound) in compounds.iter().enumerate() {
        let fail = |message: &str| error(Some(index), message);
        let text = serde_json::to_string(&compound.source).map_err(|e| fail(&e.to_string()))?;
        let mut baseline = parse_pubchem_json(&text)?;
        if baseline.len() != 1 {
            return Err(fail("source must contain one compound"));
        }
        let original = baseline.remove(0);
        if compound.cid != original.cid
            || compound.atoms != original.atoms
            || compound.bonds != original.bonds
            || compound.total_charge != original.total_charge
            || compound.conformers.len() != original.conformers.len()
        {
            return Err(fail("edited compound contains unsupported changes"));
        }
        let Some(sets) = compound.source.get("coords") else {
            if !compound.conformers.is_empty() {
                return Err(fail("source has no coordinate sets"));
            }
            sources.push(compound.source.clone());
            continue;
        };
        let sets = sets
            .as_array()
            .ok_or_else(|| fail("coords must be an array"))?;
        let conformer_count: usize = sets
            .iter()
            .map(|s| {
                s.get("conformers")
                    .and_then(Value::as_array)
                    .map_or(0, Vec::len)
            })
            .sum();
        if conformer_count != compound.conformers.len() {
            return Err(fail("coordinate set count changed"));
        }
        let mut value = compound.source.clone();
        let sets_out = value
            .get_mut("coords")
            .and_then(Value::as_array_mut)
            .ok_or_else(|| fail("coords must be an array"))?;
        let atom_index: HashMap<u32, usize> = compound
            .atoms
            .iter()
            .enumerate()
            .map(|(i, a)| (a.aid, i))
            .collect();
        let mut conformer_index = 0;
        for set in sets_out {
            let two_d = set.get("type").and_then(Value::as_array).is_some_and(|ts| {
                ts.iter()
                    .any(|t| t.as_u64() == Some(1) || t.as_str() == Some("twod"))
            });
            let aids = set
                .get("aid")
                .and_then(Value::as_array)
                .ok_or_else(|| fail("missing coordinate atom ids"))?;
            let slots: Vec<usize> = aids
                .iter()
                .map(|a| {
                    let id = a
                        .as_u64()
                        .and_then(|n| u32::try_from(n).ok())
                        .ok_or_else(|| fail("invalid coordinate atom id"))?;
                    atom_index
                        .get(&id)
                        .copied()
                        .ok_or_else(|| fail("unknown coordinate atom id"))
                })
                .collect::<Result<_, _>>()?;
            let mut seen = HashSet::new();
            if slots.len() != atom_index.len() || slots.iter().any(|i| !seen.insert(*i)) {
                return Err(fail("coordinate atom IDs must be unique and complete"));
            }
            if set.get("conformers").is_none() {
                continue;
            }
            let confs = set
                .get_mut("conformers")
                .and_then(Value::as_array_mut)
                .ok_or_else(|| fail("missing conformers"))?;
            for conf in confs {
                let edited = &compound.conformers[conformer_index];
                conformer_index += 1;
                if edited.two_d != two_d || edited.positions.len() != compound.atoms.len() {
                    return Err(fail("coordinate dimension or atom count changed"));
                }
                if two_d && edited.positions.iter().any(|p| p[2] != 0.0) {
                    return Err(fail("2D coordinates cannot contain z positions"));
                }
                for (axis, axis_index) in [("x", 0), ("y", 1), ("z", 2)] {
                    if let Some(values) = conf.get_mut(axis) {
                        let values = values
                            .as_array_mut()
                            .ok_or_else(|| fail("coordinate axis must be an array"))?;
                        for (k, slot) in slots.iter().enumerate() {
                            let n =
                                serde_json::Number::from_f64(edited.positions[*slot][axis_index])
                                    .ok_or_else(|| fail("coordinates must be finite"))?;
                            values[k] = Value::Number(n);
                        }
                    } else if axis_index < 2
                        || edited.positions.iter().any(|p| p[axis_index] != 0.0)
                    {
                        return Err(fail("cannot add absent coordinate axis"));
                    }
                }
            }
        }
        sources.push(value);
    }
    serde_json::to_string(&json!({"PC_Compounds": sources})).map_err(|e| error(None, e.to_string()))
}
