//! QCSchema `Molecule` and `Provenance`: model, parser and writer.

use super::*;

/// QCSchema `Provenance` object: which program/library/person created the
/// enclosing document.
#[derive(Debug, Clone, PartialEq)]
pub struct Provenance {
    pub creator: String,
    /// Defaults to `""` per spec.
    pub version: String,
    /// Defaults to `""` per spec.
    pub routine: String,
    pub unknown_fields: JsonObject,
}

pub(super) const PROVENANCE_KEYS: &[&str] = &["creator", "version", "routine"];

pub(super) fn parse_provenance(v: &Value) -> Result<Provenance, QcSchemaError> {
    let o = obj(v, "provenance")?;
    Ok(Provenance {
        creator: req_str(o, "creator")?,
        version: get_str(o, "version")?.unwrap_or_default(),
        routine: get_str(o, "routine")?.unwrap_or_default(),
        unknown_fields: collect_unknown(o, PROVENANCE_KEYS),
    })
}

pub(super) fn provenance_to_value(p: &Provenance) -> Value {
    let mut o = Map::new();
    o.insert("creator".into(), json!(p.creator));
    o.insert("version".into(), json!(p.version));
    o.insert("routine".into(), json!(p.routine));
    insert_unknown(&mut o, &p.unknown_fields);
    Value::Object(o)
}

// ─── Molecule ────────────────────────────────────────────────────────────────

/// The QCSchema `Molecule` object (`schema_name: "qcschema_molecule"`).
///
/// Named `QcMolecule` (not `Molecule`) to avoid colliding with
/// [`chematic_core::Molecule`] when both are imported together. See
/// [`qc_molecule_to_chematic`] / [`chematic_to_qc_molecule`] for conversion.
#[derive(Debug, Clone, PartialEq)]
pub struct QcMolecule {
    /// `"qcschema_molecule"` or the legacy `"qc_schema_molecule"` spelling,
    /// preserved verbatim.
    pub schema_name: String,
    pub schema_version: i64,
    /// Element symbols, title case, length `nat`.
    pub symbols: Vec<String>,
    /// Flat Cartesian coordinates, length `3 * nat`, **Bohr (a0)** -- see
    /// [`BOHR_TO_ANGSTROM`].
    pub geometry: Vec<f64>,
    pub molecular_charge: f64,
    pub molecular_multiplicity: i64,
    pub fix_com: bool,
    pub fix_orientation: bool,
    pub masses: Option<Vec<f64>>,
    pub real: Option<Vec<bool>>,
    pub atomic_numbers: Option<Vec<i64>>,
    /// Isotope mass numbers; `-1` means unspecified (per spec).
    pub mass_numbers: Option<Vec<i64>>,
    pub atom_labels: Option<Vec<String>>,
    pub name: Option<String>,
    pub comment: Option<String>,
    /// `(atom1, atom2, bond_order)` triples, 0-indexed.
    pub connectivity: Option<Connectivity>,
    pub fragments: Option<Vec<Vec<usize>>>,
    pub fragment_charges: Option<Vec<f64>>,
    pub fragment_multiplicities: Option<Vec<i64>>,
    pub fix_symmetry: Option<String>,
    pub provenance: Option<Provenance>,
    pub id: Option<String>,
    pub extras: JsonObject,
    pub unknown_fields: JsonObject,
}

pub(super) const QCSCHEMA_MOLECULE_NAMES: &[&str] = &["qcschema_molecule", "qc_schema_molecule"];

pub(super) const MOLECULE_KEYS: &[&str] = &[
    "schema_name",
    "schema_version",
    "symbols",
    "geometry",
    "molecular_charge",
    "molecular_multiplicity",
    "fix_com",
    "fix_orientation",
    "masses",
    "real",
    "atomic_numbers",
    "mass_numbers",
    "atom_labels",
    "name",
    "comment",
    "connectivity",
    "fragments",
    "fragment_charges",
    "fragment_multiplicities",
    "fix_symmetry",
    "provenance",
    "id",
    "extras",
];

pub(super) fn get_connectivity_opt(
    o: &Map<String, Value>,
    key: &str,
    natoms: usize,
) -> Result<Option<Connectivity>, QcSchemaError> {
    let arr = match o.get(key) {
        None | Some(Value::Null) => return Ok(None),
        Some(Value::Array(a)) => a,
        Some(_) => {
            return Err(QcSchemaError::WrongType {
                field: key.to_string(),
                expected: "array",
            });
        }
    };
    let mut out = Vec::with_capacity(arr.len());
    let mut seen: BTreeSet<(usize, usize)> = BTreeSet::new();
    for (i, item) in arr.iter().enumerate() {
        let field = format!("{key}[{i}]");
        let triple = item.as_array().ok_or_else(|| QcSchemaError::WrongType {
            field: field.clone(),
            expected: "[atom1, atom2, order]",
        })?;
        if triple.len() != 3 {
            return Err(QcSchemaError::WrongType {
                field,
                expected: "array of length 3",
            });
        }
        let a = item_usize(&triple[0], &format!("{field}[0]"))?;
        let b = item_usize(&triple[1], &format!("{field}[1]"))?;
        let order = get_f64_checked(&triple[2], &format!("{field}[2]"))?;
        if a >= natoms || b >= natoms {
            return Err(QcSchemaError::IndexOutOfRange {
                detail: format!(
                    "{field} references atom index {} but there are only {natoms} atoms",
                    a.max(b)
                ),
            });
        }
        if a == b {
            return Err(QcSchemaError::Inconsistent {
                detail: format!("{field} is a self-bond (atom {a} to itself)"),
            });
        }
        let pair = (a.min(b), a.max(b));
        if !seen.insert(pair) {
            return Err(QcSchemaError::DuplicateBond {
                detail: format!(
                    "{field} duplicates an earlier bond between atoms {} and {}",
                    pair.0, pair.1
                ),
            });
        }
        out.push((a, b, order));
    }
    Ok(Some(out))
}

pub(super) fn get_fragments_opt(
    o: &Map<String, Value>,
    key: &str,
    natoms: usize,
) -> Result<Option<Vec<Vec<usize>>>, QcSchemaError> {
    let arr = match o.get(key) {
        None | Some(Value::Null) => return Ok(None),
        Some(Value::Array(a)) => a,
        Some(_) => {
            return Err(QcSchemaError::WrongType {
                field: key.to_string(),
                expected: "array",
            });
        }
    };
    let mut out = Vec::with_capacity(arr.len());
    for (i, item) in arr.iter().enumerate() {
        let field = format!("{key}[{i}]");
        let inner = item.as_array().ok_or_else(|| QcSchemaError::WrongType {
            field: field.clone(),
            expected: "array of atom indices",
        })?;
        let idxs: Vec<usize> = inner
            .iter()
            .enumerate()
            .map(|(j, v)| item_usize(v, &format!("{field}[{j}]")))
            .collect::<Result<_, _>>()?;
        for &ix in &idxs {
            if ix >= natoms {
                return Err(QcSchemaError::IndexOutOfRange {
                    detail: format!(
                        "{field} references atom index {ix} but there are only {natoms} atoms"
                    ),
                });
            }
        }
        out.push(idxs);
    }
    Ok(Some(out))
}

/// Parse a QCSchema `Molecule` JSON document.
pub fn parse_qcschema_molecule(input: &str) -> Result<QcMolecule, QcSchemaError> {
    parse_qcschema_molecule_with_limits(input, &QcSchemaParseLimits::default())
}

/// Parse a QCSchema `Molecule` JSON document with explicit resource limits.
pub fn parse_qcschema_molecule_with_limits(
    input: &str,
    limits: &QcSchemaParseLimits,
) -> Result<QcMolecule, QcSchemaError> {
    let root = parse_json_with_limits(input, limits)?;
    parse_qc_molecule_value(&root)
}

pub(super) struct QcAtomFields {
    pub(super) symbols: Vec<String>,
    pub(super) geometry: Vec<f64>,
    pub(super) masses: Option<Vec<f64>>,
    pub(super) real: Option<Vec<bool>>,
    pub(super) atomic_numbers: Option<Vec<i64>>,
    pub(super) mass_numbers: Option<Vec<i64>>,
    pub(super) atom_labels: Option<Vec<String>>,
}

pub(super) fn parse_qc_atom_fields(o: &Map<String, Value>) -> Result<QcAtomFields, QcSchemaError> {
    let symbols = req_array(o, "symbols", item_string)?;
    let geometry = req_array(o, "geometry", get_f64_checked)?;
    if geometry.len() != symbols.len() * 3 {
        return Err(QcSchemaError::LengthMismatch {
            detail: format!(
                "geometry has {} values, expected {} (3 * {} atoms)",
                geometry.len(),
                symbols.len() * 3,
                symbols.len()
            ),
        });
    }
    let fields = QcAtomFields {
        symbols,
        geometry,
        masses: get_array_opt(o, "masses", get_f64_checked)?,
        real: get_array_opt(o, "real", item_bool)?,
        atomic_numbers: get_array_opt(o, "atomic_numbers", item_i64)?,
        mass_numbers: get_array_opt(o, "mass_numbers", item_i64)?,
        atom_labels: get_array_opt(o, "atom_labels", item_string)?,
    };
    validate_qc_atom_field_lengths(&fields)?;
    Ok(fields)
}

pub(super) fn validate_qc_atom_field_lengths(fields: &QcAtomFields) -> Result<(), QcSchemaError> {
    for (field, length) in [
        ("masses", fields.masses.as_ref().map(Vec::len)),
        ("real", fields.real.as_ref().map(Vec::len)),
        (
            "atomic_numbers",
            fields.atomic_numbers.as_ref().map(Vec::len),
        ),
        ("mass_numbers", fields.mass_numbers.as_ref().map(Vec::len)),
        ("atom_labels", fields.atom_labels.as_ref().map(Vec::len)),
    ] {
        if let Some(length) = length
            && length != fields.symbols.len()
        {
            return Err(QcSchemaError::LengthMismatch {
                detail: format!(
                    "{field} has {length} entries, expected {} (one per atom)",
                    fields.symbols.len()
                ),
            });
        }
    }
    Ok(())
}

pub(super) fn parse_optional_provenance(
    o: &Map<String, Value>,
) -> Result<Option<Provenance>, QcSchemaError> {
    match o.get("provenance") {
        None | Some(Value::Null) => Ok(None),
        Some(value) => parse_provenance(value).map(Some),
    }
}

pub(super) fn parse_qc_molecule_value(v: &Value) -> Result<QcMolecule, QcSchemaError> {
    let o = obj(v, "molecule")?;

    let schema_name = get_str(o, "schema_name")?.unwrap_or_else(|| "qcschema_molecule".to_string());
    if !QCSCHEMA_MOLECULE_NAMES.contains(&schema_name.as_str()) {
        return Err(QcSchemaError::InvalidSchemaName {
            object: "Molecule",
            expected: QCSCHEMA_MOLECULE_NAMES,
            found: schema_name,
        });
    }
    let schema_version = get_i64_field(o, "schema_version")?.unwrap_or(1);

    let atoms = parse_qc_atom_fields(o)?;

    let molecular_charge = get_f64_field(o, "molecular_charge")?.unwrap_or(0.0);
    let molecular_multiplicity = get_i64_field(o, "molecular_multiplicity")?.unwrap_or(1);
    let fix_com = get_bool_field(o, "fix_com")?.unwrap_or(false);
    let fix_orientation = get_bool_field(o, "fix_orientation")?.unwrap_or(false);

    let name = get_str(o, "name")?;
    let comment = get_str(o, "comment")?;
    let connectivity = get_connectivity_opt(o, "connectivity", atoms.symbols.len())?;
    let fragments = get_fragments_opt(o, "fragments", atoms.symbols.len())?;
    let fragment_charges = get_array_opt(o, "fragment_charges", get_f64_checked)?;
    let fragment_multiplicities = get_array_opt(o, "fragment_multiplicities", item_i64)?;
    let fix_symmetry = get_str(o, "fix_symmetry")?;
    let provenance = parse_optional_provenance(o)?;
    let id = get_str(o, "id")?;
    let extras = get_object_opt(o, "extras")?.unwrap_or_default();
    let unknown_fields = collect_unknown(o, MOLECULE_KEYS);

    Ok(QcMolecule {
        schema_name,
        schema_version,
        symbols: atoms.symbols,
        geometry: atoms.geometry,
        molecular_charge,
        molecular_multiplicity,
        fix_com,
        fix_orientation,
        masses: atoms.masses,
        real: atoms.real,
        atomic_numbers: atoms.atomic_numbers,
        mass_numbers: atoms.mass_numbers,
        atom_labels: atoms.atom_labels,
        name,
        comment,
        connectivity,
        fragments,
        fragment_charges,
        fragment_multiplicities,
        fix_symmetry,
        provenance,
        id,
        extras,
        unknown_fields,
    })
}

pub(super) fn qc_molecule_to_value(m: &QcMolecule) -> Value {
    let mut o = Map::new();
    o.insert("schema_name".into(), json!(m.schema_name));
    o.insert("schema_version".into(), json!(m.schema_version));
    o.insert("symbols".into(), json!(m.symbols));
    o.insert("geometry".into(), json!(m.geometry));
    o.insert("molecular_charge".into(), json!(m.molecular_charge));
    o.insert(
        "molecular_multiplicity".into(),
        json!(m.molecular_multiplicity),
    );
    o.insert("fix_com".into(), json!(m.fix_com));
    o.insert("fix_orientation".into(), json!(m.fix_orientation));
    if let Some(v) = &m.masses {
        o.insert("masses".into(), json!(v));
    }
    if let Some(v) = &m.real {
        o.insert("real".into(), json!(v));
    }
    if let Some(v) = &m.atomic_numbers {
        o.insert("atomic_numbers".into(), json!(v));
    }
    if let Some(v) = &m.mass_numbers {
        o.insert("mass_numbers".into(), json!(v));
    }
    if let Some(v) = &m.atom_labels {
        o.insert("atom_labels".into(), json!(v));
    }
    if let Some(v) = &m.name {
        o.insert("name".into(), json!(v));
    }
    if let Some(v) = &m.comment {
        o.insert("comment".into(), json!(v));
    }
    if let Some(c) = &m.connectivity {
        let arr: Vec<Value> = c.iter().map(|(a, b, ord)| json!([a, b, ord])).collect();
        o.insert("connectivity".into(), Value::Array(arr));
    }
    if let Some(v) = &m.fragments {
        o.insert("fragments".into(), json!(v));
    }
    if let Some(v) = &m.fragment_charges {
        o.insert("fragment_charges".into(), json!(v));
    }
    if let Some(v) = &m.fragment_multiplicities {
        o.insert("fragment_multiplicities".into(), json!(v));
    }
    if let Some(v) = &m.fix_symmetry {
        o.insert("fix_symmetry".into(), json!(v));
    }
    if let Some(p) = &m.provenance {
        o.insert("provenance".into(), provenance_to_value(p));
    }
    if let Some(v) = &m.id {
        o.insert("id".into(), json!(v));
    }
    if !m.extras.is_empty() {
        o.insert("extras".into(), json_object_value(&m.extras));
    }
    insert_unknown(&mut o, &m.unknown_fields);
    Value::Object(o)
}

/// Serialize a [`QcMolecule`] to a pretty-printed QCSchema JSON document.
pub fn write_qcschema_molecule(m: &QcMolecule) -> String {
    serde_json::to_string_pretty(&qc_molecule_to_value(m)).unwrap_or_default()
}

// ─── Model / Driver ──────────────────────────────────────────────────────────
