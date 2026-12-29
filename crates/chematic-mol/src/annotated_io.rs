//! File readers and writers for [`AnnotatedMolecule`]: load a CTfile
//! (MOL V2000/V3000, SDF) or CDXML document, edit it with the
//! metadata-preserving API, and save it again without losing its S-groups,
//! coordinates, properties or source mapping.
//!
//! # What is carried
//!
//! | File data | In the document |
//! |---|---|
//! | MOL header name / comment | molecule properties `_Name` / `_MolFileComments` |
//! | SD data items | molecule properties, in file order |
//! | Atom block coordinates | one conformer (3D when the atom block is non-flat) |
//! | CTfile S-groups (V2000 `M  S**` lines, V3000 `SGROUP` block) | [`SGroup`]s; atom and bond lists become members |
//! | S-group fields that name atoms or bonds (`SAP`, `PATOMS`/`SPA`, `CSTATE`/`SBV`, `XBCORR`/`CRS`, `XBHEAD`, `CBONDS`) | [`SGroupIndexField`]s, renumbered by every edit |
//! | Other V3000 atom / bond attributes | atom / bond property `ctfile:v3000` |
//! | V2000 `M  SUB` / `M  RBC` / `M  UNS` | `SUBST=` / `RBCNT=` / `UNSAT=` in `ctfile:v3000` |
//! | Atom lists (V2000 `L` + `M  ALS`, V3000 `[C,N]`) | wildcard atom with property `ctfile:atom_list` |
//! | V3000 haptic bond `ENDPTS` | bond property `ctfile:endpts` (source atom indices) |
//! | CDXML abbreviations | `SUP` S-groups with a `LABEL` |
//! | File position of every atom and bond | [`SourceRef`] `(input, index)` |
//!
//! S-group field keys use the V3000 keyword names (`LABEL`, `SUBTYPE`,
//! `CONNECT`, `MULT`, `BRKXYZ`, `FIELDNAME`, `FIELDDATA`, …), so a V2000 file
//! can be written as V3000 and back. Values are stored unquoted.
//!
//! # Writing never drops data silently
//!
//! Every writer returns an [`AnnotatedWrite`] whose `omitted` list names
//! each piece of the document the target format could not hold, for example
//! a second conformer, an index reference whose atom an edit removed, or an
//! S-group in a CDXML file. An empty list means the file carries the whole
//! document (atom and bond properties other than the `ctfile:` keys have no
//! CTfile representation and are always listed).

use chematic_core::annotated::{
    AnnotatedMolecule, Conformer, EditError, SGroup, SGroupIndexField, SourceRef,
};
use chematic_core::{BondIdx, Coords3D, Point3};

use crate::cdxml::CdxmlError;
use crate::error::MolParseError;
use crate::mol2000::{MolFormat, MolMetadata, MolReadReport};

#[path = "annotated_io/cdxml.rs"]
mod cdxml_io;
#[path = "annotated_io/query.rs"]
mod query;
#[path = "annotated_io/sdf.rs"]
mod sdf_io;
#[path = "annotated_io/v2000.rs"]
mod v2000;
#[path = "annotated_io/v3000.rs"]
mod v3000;

pub use cdxml_io::CDXML_NODE_ID_FIELD;
pub use cdxml_io::{read_annotated_cdxml, write_annotated_cdxml};
pub use query::ATOM_LIST_PROPERTY;
pub use sdf_io::{AnnotatedSdfWrite, read_annotated_sdf, write_annotated_sdf};

/// Molecule property holding the MOL header name.
pub const NAME_PROPERTY: &str = "_Name";
/// Molecule property holding the MOL header comment (line 3).
pub const COMMENT_PROPERTY: &str = "_MolFileComments";
/// Atom / bond property holding V3000 attributes chematic does not model.
pub const V3000_ATTRIBUTES_PROPERTY: &str = "ctfile:v3000";
/// Bond property holding a haptic bond's `ENDPTS` as space-separated
/// 0-based **source** atom indices (see [`SourceRef`]); the writer maps
/// them to the current atoms.
pub const ENDPOINTS_PROPERTY: &str = "ctfile:endpts";

/// Why an annotated read or write failed.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum AnnotatedIoError {
    /// The underlying CTfile parser refused the input.
    Mol(MolParseError),
    /// The underlying CDXML parser refused the input.
    Cdxml(CdxmlError),
    /// An S-group record is malformed or references a missing atom, bond or
    /// parent.
    SGroup { line: usize, message: String },
    /// The document's annotations are inconsistent with its graph.
    Edit(EditError),
}

impl std::fmt::Display for AnnotatedIoError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::Mol(e) => write!(f, "{e}"),
            Self::Cdxml(e) => write!(f, "{e}"),
            Self::SGroup { line, message } => write!(f, "S-group (line {line}): {message}"),
            Self::Edit(e) => write!(f, "{e}"),
        }
    }
}

impl std::error::Error for AnnotatedIoError {}

impl From<MolParseError> for AnnotatedIoError {
    fn from(e: MolParseError) -> Self {
        Self::Mol(e)
    }
}
impl From<CdxmlError> for AnnotatedIoError {
    fn from(e: CdxmlError) -> Self {
        Self::Cdxml(e)
    }
}
impl From<EditError> for AnnotatedIoError {
    fn from(e: EditError) -> Self {
        Self::Edit(e)
    }
}

/// Something in the document that the written file does not carry.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum Omission {
    /// Conformer `index` (the format holds one coordinate set).
    Conformer(usize),
    /// S-group `index` (the format has no S-groups).
    SGroup(usize),
    /// S-group field `key` has no representation in the target format.
    SGroupField { sgroup: usize, key: String },
    /// An index reference of S-group `sgroup` field `key` whose atom or bond
    /// an edit removed.
    RemovedReference { sgroup: usize, key: String },
    /// Atom property `key` (listed once, however many atoms carry it).
    AtomProperty(String),
    /// Bond property `key` (listed once).
    BondProperty(String),
    /// Molecule property `key`.
    Property(String),
}

impl std::fmt::Display for Omission {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::Conformer(i) => write!(f, "conformer {i}"),
            Self::SGroup(i) => write!(f, "sgroup {i}"),
            Self::SGroupField { sgroup, key } => write!(f, "sgroup {sgroup} field {key}"),
            Self::RemovedReference { sgroup, key } => {
                write!(f, "sgroup {sgroup} removed reference {key}")
            }
            Self::AtomProperty(k) => write!(f, "atom property {k}"),
            Self::BondProperty(k) => write!(f, "bond property {k}"),
            Self::Property(k) => write!(f, "property {k}"),
        }
    }
}

/// A written file plus what it could not carry.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct AnnotatedWrite {
    pub text: String,
    pub omitted: Vec<Omission>,
}

/// Read one MOL block (V2000 or V3000, detected from the counts line) into
/// an [`AnnotatedMolecule`]. Every atom and bond gets the source reference
/// `(input, file position)`.
pub fn read_annotated_mol(
    input: &str,
    input_id: u32,
) -> Result<AnnotatedMolecule, AnnotatedIoError> {
    if is_v3000(input) {
        let prepared = query::prepare_v3000(input);
        let report = crate::mol3000::read_mol_v3000_with_diagnostics(&prepared.text)?;
        let ids = v3000::ctab_ids(&prepared.text);
        let mut doc = base_document(report, input_id);
        v3000::attach_attributes(&mut doc)?;
        v3000::read_sgroups(&mut doc, &ids)?;
        prepared.attach(&mut doc.doc);
        Ok(doc.doc)
    } else {
        let prepared = query::prepare_v2000(input);
        let report = crate::mol2000::read_mol_with_diagnostics(&prepared.text)?;
        let mut doc = base_document(report, input_id);
        v2000::read_sgroups(&mut doc.doc, &prepared.text)?;
        prepared.attach(&mut doc.doc);
        Ok(doc.doc)
    }
}

/// Write `doc` as one MOL block in `format`. The first conformer supplies the
/// coordinates (a 3D conformer writes a `3D` block); with no conformer the
/// molecule is laid out.
pub fn write_annotated_mol(
    doc: &AnnotatedMolecule,
    format: MolFormat,
) -> Result<AnnotatedWrite, AnnotatedIoError> {
    let mut omitted = Vec::new();
    let metadata = header_metadata(doc);
    // A V2000 counts line has three-digit atom and bond counts. Like RDKit's
    // `MolToMolBlock`, write a V3000 block when the molecule does not fit.
    let format = if format == MolFormat::V2000 && !fits_v2000(doc.molecule()) {
        MolFormat::V3000
    } else {
        format
    };
    let mut text = match format {
        MolFormat::V2000 => {
            let body = write_ctab(doc, &metadata, MolFormat::V2000);
            let body = query::place_v2000(&body, doc, &mut omitted);
            v2000::splice_sgroups(&body, doc, &mut omitted)
        }
        MolFormat::V3000 => {
            let mut metadata = metadata;
            v3000::fill_metadata(doc, &mut metadata, &mut omitted)?;
            let body = write_ctab(doc, &metadata, MolFormat::V3000);
            query::place_v3000(&body, doc, &mut omitted)
        }
    };
    if !text.ends_with('\n') {
        text.push('\n');
    }
    for entry in conformer_and_property_omissions(doc, Some(format)) {
        note(&mut omitted, entry);
    }
    for (key, _) in doc.properties() {
        if key != NAME_PROPERTY && key != COMMENT_PROPERTY {
            note(&mut omitted, Omission::Property(key.clone()));
        }
    }
    if let Some(name) = doc.property(NAME_PROPERTY) {
        let mut title = String::new();
        crate::mol_header::append_title(&mut title, name);
        if title.strip_suffix('\n') != Some(name) {
            note(&mut omitted, Omission::Property(NAME_PROPERTY.to_owned()));
        }
    }
    if doc
        .property(COMMENT_PROPERTY)
        .is_some_and(|comment| comment.is_empty() || comment.contains(['\r', '\n']))
    {
        note(
            &mut omitted,
            Omission::Property(COMMENT_PROPERTY.to_owned()),
        );
    }
    Ok(AnnotatedWrite { text, omitted })
}

// ---- shared helpers -------------------------------------------------------

/// Whether the atom and bond counts fit the three-digit V2000 counts line.
fn fits_v2000(mol: &chematic_core::Molecule) -> bool {
    mol.atom_count() <= 999 && mol.bond_count() <= 999
}

/// A document under construction plus the V3000 metadata it came from.
struct ReadDoc {
    doc: AnnotatedMolecule,
    metadata: MolMetadata,
}

fn is_v3000(input: &str) -> bool {
    input
        .lines()
        .nth(3)
        .is_some_and(|counts| counts.contains("V3000"))
}

fn base_document(report: MolReadReport, input_id: u32) -> ReadDoc {
    let MolReadReport {
        mol,
        metadata,
        coords,
        conformer,
        ..
    } = report;
    let n = mol.atom_count();
    let mut doc = AnnotatedMolecule::new(mol, input_id);
    doc.set_property(NAME_PROPERTY, metadata.name.clone());
    if !metadata.comment.is_empty() {
        doc.set_property(COMMENT_PROPERTY, metadata.comment.clone());
    }
    let conformer = match conformer {
        Some(c) => Some(Conformer {
            is_3d: true,
            points: c.points.iter().map(|p| [p.x, p.y, p.z]).collect(),
        }),
        None if coords.len() == n && n > 0 => Some(Conformer {
            is_3d: false,
            points: coords.iter().map(|&(x, y)| [x, y, 0.0]).collect(),
        }),
        None => None,
    };
    if let Some(c) = conformer {
        doc.add_conformer(c)
            .expect("reader returns one coordinate per atom");
    }
    ReadDoc { doc, metadata }
}

fn header_metadata(doc: &AnnotatedMolecule) -> MolMetadata {
    MolMetadata::default()
        .with_name(doc.property(NAME_PROPERTY).unwrap_or(""))
        .with_comment(
            &doc.property(COMMENT_PROPERTY)
                .unwrap_or("")
                .replace(['\r', '\n'], " "),
        )
}

fn write_ctab(doc: &AnnotatedMolecule, metadata: &MolMetadata, format: MolFormat) -> String {
    let mol = doc.molecule();
    match doc.conformers().first() {
        Some(c) if c.is_3d => {
            let conformer = Coords3D {
                points: c
                    .points
                    .iter()
                    .map(|p| Point3::new(p[0], p[1], p[2]))
                    .collect(),
            };
            match format {
                MolFormat::V2000 => {
                    crate::mol2000::write_mol_with_conformer(mol, metadata, &conformer)
                }
                MolFormat::V3000 => {
                    crate::mol3000::write_mol_v3000_with_conformer(mol, metadata, &conformer)
                }
            }
        }
        first => {
            let coords: Vec<(f64, f64)> = first
                .map(|c| c.points.iter().map(|p| (p[0], p[1])).collect())
                .unwrap_or_default();
            match format {
                MolFormat::V2000 if coords.is_empty() => {
                    crate::mol2000::write_laid_out_mol(mol, metadata).0
                }
                // The coordinates come from the file, which drew undeclared
                // double bonds "either"; keep them "either".
                MolFormat::V2000 => {
                    crate::mol2000::write_mol_with_file_coords(mol, metadata, &coords)
                }
                MolFormat::V3000 => {
                    crate::mol3000::write_mol_v3000_with_file_coords(mol, metadata, &coords)
                }
            }
        }
    }
}

/// Conformers past the first and atom/bond properties without a file
/// representation in `ctfile` (`None` for CDXML). The `ctfile:` keys exist
/// in V3000; V2000 carries atom lists and the `SUBST`/`RBCNT`/`UNSAT`
/// attributes only.
fn conformer_and_property_omissions(
    doc: &AnnotatedMolecule,
    ctfile: Option<MolFormat>,
) -> Vec<Omission> {
    let v3000 = ctfile == Some(MolFormat::V3000);
    let mut out: Vec<Omission> = (1..doc.conformers().len())
        .map(Omission::Conformer)
        .collect();
    let mut atom_keys: Vec<&str> = Vec::new();
    for i in 0..doc.molecule().atom_count() {
        for (key, value) in doc.atom_properties(chematic_core::AtomIdx(i as u32)) {
            let modelled = match key.as_str() {
                V3000_ATTRIBUTES_PROPERTY => {
                    v3000 || (ctfile.is_some() && query::v2000_carries(value))
                }
                // Placed (or reported) by the query writers.
                ATOM_LIST_PROPERTY => ctfile.is_some(),
                _ => false,
            };
            if !modelled && !atom_keys.contains(&key.as_str()) {
                atom_keys.push(key);
            }
        }
    }
    let mut bond_keys: Vec<&str> = Vec::new();
    for i in 0..doc.molecule().bond_count() {
        for (key, _) in doc.bond_properties(BondIdx(i as u32)) {
            let modelled = v3000 && (key == V3000_ATTRIBUTES_PROPERTY || key == ENDPOINTS_PROPERTY);
            if !modelled && !bond_keys.contains(&key.as_str()) {
                bond_keys.push(key);
            }
        }
    }
    out.extend(
        atom_keys
            .into_iter()
            .map(|k| Omission::AtomProperty(k.to_owned())),
    );
    out.extend(
        bond_keys
            .into_iter()
            .map(|k| Omission::BondProperty(k.to_owned())),
    );
    out
}

/// Current atom index of each source atom index of `input`.
fn source_atom_lookup(doc: &AnnotatedMolecule) -> std::collections::HashMap<SourceRef, u32> {
    (0..doc.molecule().atom_count() as u32)
        .filter_map(|i| {
            doc.atom_source(chematic_core::AtomIdx(i))
                .map(|source| (source, i))
        })
        .collect()
}

/// Record `entry` once.
fn note(omitted: &mut Vec<Omission>, entry: Omission) {
    if !omitted.contains(&entry) {
        omitted.push(entry);
    }
}

/// Report a list-valued index field (`PATOMS`, `CBONDS`, `XBHEAD`) that lost
/// entries because an edit removed the atoms or bonds they named.
fn note_removed_entries<T>(
    omitted: &mut Vec<Omission>,
    sgroup: usize,
    key: &str,
    entries: &[Option<T>],
) {
    if entries.iter().any(Option::is_none) {
        note(
            omitted,
            Omission::RemovedReference {
                sgroup,
                key: key.to_owned(),
            },
        );
    }
}

fn sgroup_error(line: usize, message: impl Into<String>) -> AnnotatedIoError {
    AnnotatedIoError::SGroup {
        line,
        message: message.into(),
    }
}

/// Add `group` and its index fields, mapping a reference error to a typed
/// S-group error at `line`.
fn push_sgroup(
    doc: &mut AnnotatedMolecule,
    group: SGroup,
    refs: Vec<SGroupIndexField>,
    line: usize,
) -> Result<(), AnnotatedIoError> {
    let index = doc
        .add_sgroup(group)
        .map_err(|e| sgroup_error(line, e.to_string()))?;
    for field in refs {
        doc.add_sgroup_index_field(index, field)
            .map_err(|e| sgroup_error(line, e.to_string()))?;
    }
    Ok(())
}
