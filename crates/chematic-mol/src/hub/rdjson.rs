//! Hub reader and writer for RDKit's JSON molecule format (`rdjson`),
//! including the CommonChem variant it extends.
//!
//! Atoms, bonds, charges, isotopes, hydrogen counts, tetrahedral and
//! double-bond stereo, enhanced stereo groups, the first conformer, the name
//! and string properties are carried. Query and substance-group data are not.

use chematic_core::{
    Atom, AtomIdx, BondOrder, Chirality, Element, Molecule, MoleculeBuilder, StereoGroup,
    StereoGroupKind, implicit_hcount,
};
use serde_json::{Map, Value, json};

use super::cml_stereo::{set_cis_trans, set_parity};
use super::graph::{graph, stereo_double_bonds};
use super::write_more::first_line;
use super::{HubOptions, HubStructure};

/// `None` when `id` is not this format.
pub(super) fn read(id: &str, text: &str) -> Option<Result<Vec<HubStructure>, String>> {
    (id == "rdjson").then(|| read_rdjson(text))
}

fn integer(v: &Value, defaults: &Value, key: &str, fallback: i64) -> Result<i64, String> {
    match v.get(key).or_else(|| defaults.get(key)) {
        None => Ok(fallback),
        Some(x) => x
            .as_i64()
            .ok_or_else(|| format!("rdjson: {key:?} is not an integer")),
    }
}

fn text_of<'a>(v: &'a Value, defaults: &'a Value, key: &str) -> Option<&'a str> {
    v.get(key).or_else(|| defaults.get(key))?.as_str()
}

fn index(v: &Value, count: usize) -> Result<AtomIdx, String> {
    v.as_u64()
        .filter(|&i| i < count as u64)
        .map(|i| AtomIdx(i as u32))
        .ok_or_else(|| format!("rdjson: atom index {v} is out of range"))
}

fn list<'a>(v: &'a Value, key: &str) -> &'a [Value] {
    v.get(key)
        .and_then(Value::as_array)
        .map_or(&[], Vec::as_slice)
}

fn atom(a: &Value, d: &Value) -> Result<Atom, String> {
    let z = integer(a, d, "z", 6)?;
    let mut atom = if z == 0 {
        let mut dummy = Atom::new(Element::C);
        dummy.wildcard = true;
        dummy
    } else {
        let element = u8::try_from(z)
            .ok()
            .and_then(Element::from_atomic_number)
            .ok_or_else(|| format!("rdjson: no element {z}"))?;
        Atom::new(element)
    };
    atom.charge =
        i8::try_from(integer(a, d, "chg", 0)?).map_err(|_| "rdjson: charge out of range")?;
    let hydrogens =
        u8::try_from(integer(a, d, "impHs", 0)?).map_err(|_| "rdjson: bad hydrogen count")?;
    atom.hydrogen_count = Some(hydrogens);
    let isotope = u16::try_from(integer(a, d, "isotope", 0)?).map_err(|_| "rdjson: bad isotope")?;
    atom.isotope = (isotope != 0).then_some(isotope);
    Ok(atom)
}

fn order(code: i64) -> Result<BondOrder, String> {
    Ok(match code {
        1 => BondOrder::Single,
        2 => BondOrder::Double,
        3 => BondOrder::Triple,
        4 => BondOrder::Quadruple,
        12 => BondOrder::Aromatic,
        17 => BondOrder::Dative,
        0 | 21 => BondOrder::Zero,
        other => return Err(format!("rdjson: unsupported bond type {other}")),
    })
}

struct Record {
    molecule: Molecule,
    positions: Option<Vec<[f64; 3]>>,
    two_dimensional: bool,
}

/// Positions, and whether they are two-dimensional.
type Conformer = (Option<Vec<[f64; 3]>>, bool);

fn conformer(m: &Value, count: usize) -> Result<Conformer, String> {
    let Some(c) = list(m, "conformers").first() else {
        return Ok((None, false));
    };
    let positions = list(c, "coords")
        .iter()
        .map(|p| {
            let v: Vec<f64> = p.as_array()?.iter().filter_map(Value::as_f64).collect();
            match v[..] {
                [x, y] => Some([x, y, 0.0]),
                [x, y, z] => Some([x, y, z]),
                _ => None,
            }
        })
        .collect::<Option<Vec<_>>>()
        .filter(|p| p.len() == count)
        .ok_or("rdjson: conformer coordinates do not match the atoms")?;
    let two_dimensional = c.get("dim").and_then(Value::as_i64) == Some(2);
    Ok((Some(positions), two_dimensional))
}

fn record(m: &Value, atom_defaults: &Value, bond_defaults: &Value) -> Result<Record, String> {
    let atoms = list(m, "atoms");
    if atoms.is_empty() {
        return Err("rdjson: a molecule without atoms".into());
    }
    let count = atoms.len();
    let mut builder = MoleculeBuilder::new();
    for a in atoms {
        builder.add_atom(atom(a, atom_defaults)?);
    }
    let bonds = list(m, "bonds");
    // Neighbours of each atom in bond order: what cw/ccw refers to.
    let mut around: Vec<Vec<AtomIdx>> = vec![Vec::new(); count];
    let mut pairs = Vec::with_capacity(bonds.len());
    for b in bonds {
        let [x, y] = &list(b, "atoms") else {
            return Err("rdjson: a bond needs two atoms".into());
        };
        let (x, y) = (index(x, count)?, index(y, count)?);
        let code = integer(b, bond_defaults, "bo", 1)?;
        builder
            .add_bond(x, y, order(code)?)
            .map_err(|e| format!("rdjson: {e}"))?;
        around[x.0 as usize].push(y);
        around[y.0 as usize].push(x);
        pairs.push((x, y));
    }
    let mut molecule = builder.build();
    for (i, a) in atoms.iter().enumerate() {
        let sign = match text_of(a, atom_defaults, "stereo") {
            Some("cw") => 1.0,
            Some("ccw") => -1.0,
            _ => continue,
        };
        let centre = AtomIdx(i as u32);
        let mut refs = around[i].clone();
        if refs.len() == 3 {
            refs.push(centre);
        }
        if let Ok(refs) = <[AtomIdx; 4]>::try_from(refs) {
            set_parity(&mut molecule, centre, refs, sign);
        }
    }
    for (b, &(x, y)) in bonds.iter().zip(&pairs) {
        let cis = match text_of(b, bond_defaults, "stereo") {
            Some("cis") => true,
            Some("trans") => false,
            _ => continue,
        };
        let [a, d] = list(b, "stereoAtoms") else {
            return Err("rdjson: cis/trans needs two stereo atoms".into());
        };
        let (a, d) = (index(a, count)?, index(d, count)?);
        let _ = set_cis_trans(&mut molecule, [a, x, y, d], cis);
    }
    for g in list(m, "stereoGroups") {
        let id = g.get("id").and_then(Value::as_u64).unwrap_or(0) as u32 + 1;
        let kind = match g.get("type").and_then(Value::as_str) {
            Some("abs") => StereoGroupKind::Absolute,
            Some("or") => StereoGroupKind::Or(id),
            Some("and") => StereoGroupKind::And(id),
            _ => return Err("rdjson: unknown stereo group type".into()),
        };
        let members = list(g, "atoms")
            .iter()
            .map(|a| index(a, count))
            .collect::<Result<Vec<_>, _>>()?;
        molecule.add_stereo_group(StereoGroup::new(kind, members));
    }
    let (positions, two_dimensional) = conformer(m, count)?;
    Ok(Record {
        molecule,
        positions,
        two_dimensional,
    })
}

fn read_rdjson(text: &str) -> Result<Vec<HubStructure>, String> {
    let root: Value = serde_json::from_str(text).map_err(|e| format!("rdjson: {e}"))?;
    let version = root
        .get("rdkitjson")
        .or_else(|| root.get("commonchem"))
        .and_then(|h| h.get("version"))
        .and_then(Value::as_i64)
        .ok_or("rdjson: no rdkitjson or commonchem version header")?;
    if !(10..=12).contains(&version) {
        return Err(format!("rdjson: unsupported version {version}"));
    }
    let empty = json!({});
    let defaults = root.get("defaults").unwrap_or(&empty);
    let atom_defaults = defaults.get("atom").unwrap_or(&empty);
    let bond_defaults = defaults.get("bond").unwrap_or(&empty);
    list(&root, "molecules")
        .iter()
        .map(|m| {
            let r = record(m, atom_defaults, bond_defaults)?;
            let title = m.get("name").and_then(Value::as_str).unwrap_or("");
            let mut s = HubStructure::from_molecule(r.molecule, r.positions, title);
            s.two_dimensional = r.two_dimensional;
            if let Some(p) = m.get("properties").and_then(Value::as_object) {
                for (k, v) in p {
                    let value = v.as_str().map_or_else(|| v.to_string(), str::to_string);
                    s.properties.push((k.clone(), value));
                }
            }
            Ok(s)
        })
        .collect()
}

// ---------------------------------------------------------------- writer

/// Unpaired electrons of a neutral main-group atom with a stated hydrogen
/// count below its normal valence.
fn radicals(m: &Molecule, i: AtomIdx) -> u8 {
    let a = m.atom(i);
    if a.charge != 0 || a.wildcard || a.hydrogen_count.is_none() {
        return 0;
    }
    let used: u8 = m
        .neighbors(i)
        .map(|(_, b)| match m.bond(b).order {
            BondOrder::Double => 2,
            BondOrder::Triple => 3,
            BondOrder::Zero | BondOrder::Dative => 0,
            _ => 1,
        })
        .fold(implicit_hcount(m, i), u8::saturating_add);
    a.element
        .normal_valences()
        .iter()
        .find(|&&v| v >= used)
        .map_or(0, |v| v - used)
}

/// `cw`/`ccw` relative to the order of the atom's bonds, a missing
/// neighbour last.
fn tag(m: &Molecule, i: AtomIdx) -> Option<&'static str> {
    let (mut refs, parity) = crate::cml::atom_parity(m, i)?;
    let mut target: Vec<u32> = m
        .bonds()
        .filter_map(|(_, b)| {
            if b.atom1 == i {
                Some(b.atom2.0)
            } else if b.atom2 == i {
                Some(b.atom1.0)
            } else {
                None
            }
        })
        .collect();
    if target.len() == 3 {
        target.push(i.0);
    }
    if target.len() != 4 {
        return None;
    }
    let mut sign = parity;
    for (k, &wanted) in target.iter().enumerate().take(4) {
        let at = refs.iter().position(|&r| r == wanted)?;
        if at != k {
            refs.swap(at, k);
            sign = -sign;
        }
    }
    Some(if sign > 0 { "cw" } else { "ccw" })
}

/// The stereo atoms of a double bond with marked sides, and whether they are
/// cis.
fn cis_trans(m: &Molecule, a: AtomIdx, b: AtomIdx) -> Option<(AtomIdx, AtomIdx, bool)> {
    let (x, above_x) = crate::stereo_depiction::marked_substituent(m, a, b)?;
    let (y, above_y) = crate::stereo_depiction::marked_substituent(m, b, a)?;
    Some((x, y, above_x == above_y))
}

fn molecule_json(s: &HubStructure, o: &HubOptions) -> Result<Value, String> {
    let mut m = graph(s, o)?.into_owned();
    chematic_perception::kekulize_inplace(&mut m).map_err(|e| format!("rdjson: {e}"))?;
    let atoms: Vec<Value> = m
        .atoms()
        .map(|(i, a)| {
            let mut v = Map::new();
            let z = if a.wildcard {
                0
            } else {
                a.element.atomic_number()
            };
            v.insert("z".into(), z.into());
            v.insert("impHs".into(), implicit_hcount(&m, i).into());
            v.insert("chg".into(), a.charge.into());
            if let Some(isotope) = a.isotope {
                v.insert("isotope".into(), isotope.into());
            }
            let unpaired = radicals(&m, i);
            if unpaired > 0 {
                v.insert("nRad".into(), unpaired.into());
            }
            if a.chirality != Chirality::None
                && let Some(t) = tag(&m, i)
            {
                v.insert("stereo".into(), t.into());
            }
            Value::Object(v)
        })
        .collect();
    let stereo = stereo_double_bonds(&m);
    let bonds = m
        .bonds()
        .map(|(_, b)| {
            let code = match b.order {
                BondOrder::Single | BondOrder::Up | BondOrder::Down => 1,
                BondOrder::Double => 2,
                BondOrder::Triple => 3,
                BondOrder::Quadruple => 4,
                BondOrder::Aromatic => 12,
                BondOrder::Dative => 17,
                BondOrder::Zero => 21,
                other => return Err(format!("rdjson cannot write a {other:?} bond")),
            };
            let mut v = json!({"bo": code, "atoms": [b.atom1.0, b.atom2.0]});
            if stereo.contains(&(b.atom1, b.atom2))
                && let Some((x, y, cis)) = cis_trans(&m, b.atom1, b.atom2)
            {
                v["stereo"] = if cis { "cis" } else { "trans" }.into();
                v["stereoAtoms"] = json!([x.0, y.0]);
            }
            Ok(v)
        })
        .collect::<Result<Vec<_>, String>>()?;
    let mut out = json!({"name": first_line(&s.title), "atoms": atoms, "bonds": bonds});
    if let Some(p) = &s.positions {
        let two = s.two_dimensional;
        let coords: Vec<Value> = p
            .iter()
            .map(|q| {
                if two {
                    json!([q[0], q[1]])
                } else {
                    json!([q[0], q[1], q[2]])
                }
            })
            .collect();
        if coords.len() == m.atom_count() {
            out["conformers"] = json!([{"dim": if two { 2 } else { 3 }, "coords": coords}]);
        }
    }
    let groups: Vec<Value> = m
        .stereo_groups()
        .iter()
        .map(|g| {
            let (kind, id) = match g.kind {
                StereoGroupKind::Absolute => ("abs", 0),
                StereoGroupKind::Or(n) => ("or", n.saturating_sub(1)),
                StereoGroupKind::And(n) => ("and", n.saturating_sub(1)),
            };
            let members: Vec<u32> = g.atom_indices.iter().map(|a| a.0).collect();
            json!({"type": kind, "id": id, "atoms": members})
        })
        .collect();
    if !groups.is_empty() {
        out["stereoGroups"] = groups.into();
    }
    if !s.properties.is_empty() {
        let properties: Map<String, Value> = s
            .properties
            .iter()
            .map(|(k, v)| (k.clone(), v.clone().into()))
            .collect();
        out["properties"] = properties.into();
    }
    Ok(out)
}

/// One document holding every structure.
pub(super) fn write(all: &[HubStructure], o: &HubOptions) -> Result<String, String> {
    let molecules = all
        .iter()
        .map(|s| molecule_json(s, o))
        .collect::<Result<Vec<_>, _>>()?;
    let root = json!({
        "rdkitjson": {"version": 12},
        "defaults": {
            "atom": {"z": 6, "impHs": 0, "chg": 0, "nRad": 0, "isotope": 0, "stereo": "unspecified"},
            "bond": {"bo": 1, "stereo": "unspecified"},
        },
        "molecules": molecules,
    });
    Ok(format!("{root}\n"))
}
