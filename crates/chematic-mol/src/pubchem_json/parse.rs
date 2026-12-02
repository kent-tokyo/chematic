//! PubChem compound JSON reader.

use std::collections::{HashMap, HashSet};

use serde_json::Value;

use super::{
    PubchemAtom, PubchemBond, PubchemCompound, PubchemConformer, PubchemJsonError,
    PubchemJsonLimits, error,
};
use chematic_core::Element;

/// Read PubChem compound JSON with default limits.
pub fn parse_pubchem_json(input: &str) -> Result<Vec<PubchemCompound>, PubchemJsonError> {
    parse_pubchem_json_with_limits(input, &PubchemJsonLimits::default())
}

const ORDER_NAMES: [(&str, u32); 8] = [
    ("single", 1),
    ("double", 2),
    ("triple", 3),
    ("quadruple", 4),
    ("dative", 5),
    ("complex", 6),
    ("ionic", 7),
    ("unknown", 255),
];

struct Ctx {
    k: usize,
}

impl Ctx {
    fn err(&self, message: impl Into<String>) -> PubchemJsonError {
        error(Some(self.k), message)
    }

    fn array<'a>(&self, v: &'a Value, what: &str) -> Result<&'a Vec<Value>, PubchemJsonError> {
        v.as_array()
            .ok_or_else(|| self.err(format!("{what} must be an array")))
    }

    fn u32s(&self, v: Option<&Value>, what: &str) -> Result<Vec<u32>, PubchemJsonError> {
        let v = v.ok_or_else(|| self.err(format!("missing {what}")))?;
        self.array(v, what)?
            .iter()
            .map(|x| {
                x.as_u64()
                    .and_then(|n| u32::try_from(n).ok())
                    .ok_or_else(|| self.err(format!("{what} must hold unsigned integers")))
            })
            .collect()
    }

    fn element(&self, v: &Value) -> Result<Option<u8>, PubchemJsonError> {
        let bad = || self.err(format!("unknown element {v}"));
        if let Some(n) = v.as_u64() {
            return match n {
                1..=118 => Ok(Some(n as u8)),
                252..=255 => Ok(None),
                _ => Err(bad()),
            };
        }
        let name = v.as_str().ok_or_else(bad)?;
        if matches!(name, "lp" | "r" | "a" | "d") {
            return Ok(None);
        }
        let mut chars = name.chars();
        let first = chars.next().ok_or_else(bad)?.to_ascii_uppercase();
        let symbol = format!("{first}{}", chars.as_str().to_ascii_lowercase());
        Element::from_symbol(&symbol)
            .map(|e| Some(e.atomic_number()))
            .ok_or_else(bad)
    }

    fn order(&self, v: &Value) -> Result<u32, PubchemJsonError> {
        let code = match (v.as_u64(), v.as_str()) {
            (Some(n), _) => u32::try_from(n).ok(),
            (_, Some(name)) => ORDER_NAMES.iter().find(|(s, _)| *s == name).map(|p| p.1),
            _ => None,
        };
        code.filter(|c| (1..=7).contains(c) || *c == 255)
            .ok_or_else(|| self.err(format!("unknown bond order {v}")))
    }

    /// `[{"aid": n, "value": v}]` lists keyed by atom.
    fn per_atom(
        &self,
        atoms: &Value,
        key: &str,
        field: &str,
        index: &HashMap<u32, usize>,
    ) -> Result<Vec<(usize, i64)>, PubchemJsonError> {
        let Some(list) = atoms.get(key) else {
            return Ok(Vec::new());
        };
        let mut seen = HashSet::new();
        self.array(list, key)?
            .iter()
            .map(|e| {
                let aid = e
                    .get("aid")
                    .and_then(Value::as_u64)
                    .and_then(|a| u32::try_from(a).ok());
                let value = e.get(field).and_then(|v| {
                    v.as_i64().or_else(|| {
                        v.as_str()
                            .and_then(|s| RADICAL_NAMES.iter().find(|p| p.0 == s).map(|p| p.1))
                    })
                });
                match (aid.and_then(|a| index.get(&a)), value) {
                    (Some(&i), Some(v)) if seen.insert(i) => Ok((i, v)),
                    (Some(_), Some(_)) => Err(self.err(format!("duplicate atoms.{key} entry"))),
                    _ => Err(self.err(format!("atoms.{key} entries need a known aid and {field}"))),
                }
            })
            .collect()
    }
}

const RADICAL_NAMES: [(&str, i64); 4] = [
    ("singlet", 1),
    ("doublet", 2),
    ("triplet", 3),
    ("quartet", 4),
];

fn atoms(ctx: &Ctx, c: &Value, limit: usize) -> Result<Vec<PubchemAtom>, PubchemJsonError> {
    let Some(a) = c.get("atoms") else {
        return Ok(Vec::new());
    };
    let aids = ctx.u32s(a.get("aid"), "atoms.aid")?;
    if aids.len() > limit {
        return Err(ctx.err("atom limit exceeded"));
    }
    let elements = ctx.array(a.get("element").unwrap_or(&Value::Null), "atoms.element")?;
    if elements.len() != aids.len() {
        return Err(ctx.err("atoms.element and atoms.aid differ in length"));
    }
    let index: HashMap<u32, usize> = aids.iter().enumerate().map(|(i, &a)| (a, i)).collect();
    if index.len() != aids.len() {
        return Err(ctx.err("atoms.aid values are not unique"));
    }
    let mut out = aids
        .iter()
        .zip(elements)
        .map(|(&aid, e)| {
            Ok(PubchemAtom {
                aid,
                atomic_number: ctx.element(e)?,
                charge: 0,
                isotope: None,
                radical: None,
            })
        })
        .collect::<Result<Vec<_>, PubchemJsonError>>()?;
    let range = |v: i64| ctx.err(format!("atom value {v} out of range"));
    for (i, v) in ctx.per_atom(a, "charge", "value", &index)? {
        out[i].charge = i32::try_from(v).map_err(|_| range(v))?;
    }
    for (i, v) in ctx.per_atom(a, "isotope", "value", &index)? {
        out[i].isotope = Some(u32::try_from(v).map_err(|_| range(v))?);
    }
    for (i, v) in ctx.per_atom(a, "radical", "type", &index)? {
        out[i].radical = Some(u32::try_from(v).map_err(|_| range(v))?);
    }
    Ok(out)
}

fn bonds(
    ctx: &Ctx,
    c: &Value,
    atoms: &[PubchemAtom],
) -> Result<Vec<PubchemBond>, PubchemJsonError> {
    let Some(b) = c.get("bonds") else {
        return Ok(Vec::new());
    };
    let aid1 = ctx.u32s(b.get("aid1"), "bonds.aid1")?;
    let aid2 = ctx.u32s(b.get("aid2"), "bonds.aid2")?;
    let orders = match b.get("order") {
        Some(o) => ctx
            .array(o, "bonds.order")?
            .iter()
            .map(|v| ctx.order(v))
            .collect::<Result<Vec<_>, _>>()?,
        None => vec![1; aid1.len()],
    };
    if aid2.len() != aid1.len() || orders.len() != aid1.len() {
        return Err(ctx.err("bonds.aid1, aid2 and order differ in length"));
    }
    let known: std::collections::HashSet<u32> = atoms.iter().map(|a| a.aid).collect();
    let mut seen = std::collections::HashSet::new();
    aid1.iter()
        .zip(&aid2)
        .zip(orders)
        .map(|((&a1, &a2), order)| {
            if a1 == a2 || !known.contains(&a1) || !known.contains(&a2) {
                return Err(ctx.err(format!("bond {a1}-{a2} must join two different atoms")));
            }
            if !seen.insert((a1.min(a2), a1.max(a2))) {
                return Err(ctx.err(format!("bond {a1}-{a2} is listed twice")));
            }
            Ok(PubchemBond {
                aid1: a1,
                aid2: a2,
                order,
            })
        })
        .collect()
}

fn axis(
    ctx: &Ctx,
    conf: &Value,
    key: &str,
    n: usize,
) -> Result<Option<Vec<f64>>, PubchemJsonError> {
    let Some(v) = conf.get(key) else {
        return Ok(None);
    };
    let values = ctx
        .array(v, key)?
        .iter()
        .map(|x| {
            x.as_f64()
                .ok_or_else(|| ctx.err(format!("conformer {key} must hold numbers")))
        })
        .collect::<Result<Vec<_>, _>>()?;
    if values.len() != n {
        return Err(ctx.err(format!(
            "conformer {key} has {} values for {n} atoms",
            values.len()
        )));
    }
    Ok(Some(values))
}

fn conformers(
    ctx: &Ctx,
    c: &Value,
    atoms: &[PubchemAtom],
) -> Result<Vec<PubchemConformer>, PubchemJsonError> {
    let Some(sets) = c.get("coords") else {
        return Ok(Vec::new());
    };
    let index: HashMap<u32, usize> = atoms.iter().enumerate().map(|(i, a)| (a.aid, i)).collect();
    let mut out = Vec::new();
    for set in ctx.array(sets, "coords")? {
        let types = ctx.array(set.get("type").unwrap_or(&Value::Null), "coords.type")?;
        let two_d = types
            .iter()
            .any(|t| t.as_u64() == Some(1) || t.as_str() == Some("twod"));
        let aids = ctx.u32s(set.get("aid"), "coords.aid")?;
        let slots = aids
            .iter()
            .map(|a| {
                index
                    .get(a)
                    .copied()
                    .ok_or_else(|| ctx.err(format!("coords aid {a} is not an atom")))
            })
            .collect::<Result<Vec<_>, _>>()?;
        let mut unique_slots = HashSet::with_capacity(slots.len());
        if slots.iter().any(|slot| !unique_slots.insert(*slot)) {
            return Err(ctx.err("coords.aid values are not unique"));
        }
        let empty = Vec::new();
        let list = match set.get("conformers") {
            Some(v) => ctx.array(v, "conformers")?,
            None => &empty,
        };
        for conf in list {
            let n = aids.len();
            let x = axis(ctx, conf, "x", n)?.ok_or_else(|| ctx.err("conformer without x"))?;
            let y = axis(ctx, conf, "y", n)?.ok_or_else(|| ctx.err("conformer without y"))?;
            let z = axis(ctx, conf, "z", n)?.unwrap_or_else(|| vec![0.0; n]);
            let mut positions = vec![[f64::NAN; 3]; atoms.len()];
            for (k, &slot) in slots.iter().enumerate() {
                positions[slot] = [x[k], y[k], z[k]];
            }
            if positions.iter().any(|p| p[0].is_nan()) {
                return Err(ctx.err("a conformer leaves atoms without coordinates"));
            }
            out.push(PubchemConformer { two_d, positions });
        }
    }
    Ok(out)
}

fn compound(ctx: &Ctx, c: &Value, limit: usize) -> Result<PubchemCompound, PubchemJsonError> {
    if !c.is_object() {
        return Err(ctx.err("compound must be an object"));
    }
    let atoms = atoms(ctx, c, limit)?;
    let bonds = bonds(ctx, c, &atoms)?;
    let conformers = conformers(ctx, c, &atoms)?;
    let total_charge = match c.get("charge") {
        Some(v) => Some(
            v.as_i64()
                .ok_or_else(|| ctx.err("charge must be an integer"))?,
        ),
        None => None,
    };
    Ok(PubchemCompound {
        cid: c.pointer("/id/id/cid").and_then(Value::as_u64),
        atoms,
        bonds,
        total_charge,
        conformers,
        source: c.clone(),
    })
}

/// Read `{"PC_Compounds": [...]}` (or one compound object): per compound
/// the atoms, bonds, total charge and conformers, with the source object.
/// Atom ids must be unique, bonds must join two different listed atoms
/// once, and conformers must give every atom a position. Per-atom attribute
/// references and coordinate IDs must be in range, known and non-duplicated.
/// Errors name the 0-based compound.
pub fn parse_pubchem_json_with_limits(
    input: &str,
    limits: &PubchemJsonLimits,
) -> Result<Vec<PubchemCompound>, PubchemJsonError> {
    if input.len() > limits.max_input_bytes {
        return Err(error(None, "input byte limit exceeded"));
    }
    let root: Value = serde_json::from_str(input).map_err(|e| error(None, e.to_string()))?;
    let list = match root.get("PC_Compounds") {
        Some(Value::Array(list)) => list.as_slice(),
        Some(_) => return Err(error(None, "PC_Compounds must be an array")),
        None if root.get("atoms").is_some() => std::slice::from_ref(&root),
        None => return Err(error(None, "expected a PC_Compounds array")),
    };
    if list.len() > limits.max_compounds {
        return Err(error(None, "compound limit exceeded"));
    }
    let mut left = limits.max_atoms;
    let mut out = Vec::with_capacity(list.len());
    for (k, c) in list.iter().enumerate() {
        let parsed = compound(&Ctx { k }, c, left)?;
        left -= parsed.atoms.len();
        out.push(parsed);
    }
    Ok(out)
}
