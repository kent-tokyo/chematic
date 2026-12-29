//! Format conversion hub: read any supported format into a common structure
//! and write it to any other, the way `obabel -i<in> -o<out>` does.
//!
//! Every format with a reader or writer elsewhere in this crate can be
//! registered here under its Open Babel format ID (plus aliases). A reader
//! returns [`HubStructure`] values; a writer takes them.
//!
//! * Graph formats (SMILES, MOL/SDF, MOL2, CML, …) carry a [`Molecule`].
//! * Coordinate formats (XYZ, quantum-chemistry outputs, …) carry only
//!   elements and positions. When such a structure goes to a graph format,
//!   bonds and bond orders are perceived from the coordinates
//!   ([`chematic_3d::determine_bonds`]) unless
//!   [`HubOptions::perceive_bonds`] is off, in which case the graph has no
//!   bonds.
//! * A structure without coordinates gets a 2D depiction layout when the
//!   target format accepts 2D coordinates; 3D-only targets refuse it.
//! * Quantum-chemistry outputs give their last geometry, as Open Babel does,
//!   or every geometry with [`HubFrames::All`].
//!
//! Nothing is silently invented: every refusal names the format and reason.

use chematic_core::{Element, Molecule};

#[path = "hub/bcif.rs"]
mod bcif;
#[path = "hub/cdx.rs"]
mod cdx;
#[path = "hub/checked.rs"]
mod checked;
#[path = "hub/cml_stereo.rs"]
mod cml_stereo;
#[path = "hub/cmlr.rs"]
mod cmlr;
#[path = "hub/crd.rs"]
mod crd;
#[path = "hub/cx_records.rs"]
mod cx_records;
#[path = "hub/decks.rs"]
mod decks;
#[path = "hub/detect.rs"]
mod detect;
#[path = "hub/dft.rs"]
mod dft;
#[path = "hub/dftin.rs"]
mod dftin;
#[path = "hub/dftout.rs"]
mod dftout;
#[path = "hub/extxyz.rs"]
mod extxyz;
#[path = "hub/graph.rs"]
mod graph;
#[cfg(feature = "crystal")]
pub(crate) use graph::{MIN_BOND, max_bonds, perceive_bonded_3d, stereo_from_3d};
#[path = "hub/checked_input_stereo.rs"]
mod checked_input_stereo;
#[path = "hub/inchi.rs"]
mod inchi;
#[path = "hub/lammpstrj.rs"]
mod lammpstrj;
#[path = "hub/legacy.rs"]
mod legacy;
#[path = "hub/legacy_out.rs"]
mod legacy_out;
#[path = "hub/mae.rs"]
mod mae;
#[path = "hub/misc.rs"]
mod misc;
#[path = "hub/mol2_charges.rs"]
mod mol2_charges;
#[path = "hub/mol2_checked.rs"]
mod mol2_checked;
#[path = "hub/mol2_out.rs"]
mod mol2_out;
#[path = "hub/ob_types.rs"]
mod ob_types;
#[path = "hub/rdjson.rs"]
mod rdjson;
#[path = "hub/reaction.rs"]
mod reaction;
#[path = "hub/read.rs"]
mod read;
#[path = "hub/read_extra.rs"]
mod read_extra;
#[path = "hub/read_more.rs"]
mod read_more;
#[path = "hub/read_qc.rs"]
mod read_qc;
#[path = "hub/read_qc_more.rs"]
mod read_qc_more;
#[path = "hub/registry.rs"]
mod registry;
#[path = "hub/report.rs"]
mod report;
#[path = "hub/reports.rs"]
mod reports;
#[path = "hub/selfies.rs"]
mod selfies;
#[path = "hub/simple.rs"]
mod simple;
#[path = "hub/surface.rs"]
mod surface;
#[cfg(test)]
#[path = "hub/tests.rs"]
mod tests;
#[cfg(test)]
mod tests_cdx;
#[cfg(test)]
mod tests_checked;
#[cfg(test)]
mod tests_decks;
#[cfg(test)]
mod tests_dft;
#[cfg(test)]
mod tests_exchange;
#[cfg(test)]
mod tests_extra;
#[cfg(test)]
mod tests_fixtures;
#[cfg(test)]
mod tests_inchi;
#[cfg(test)]
mod tests_inputs;
#[cfg(test)]
mod tests_legacy;
#[cfg(test)]
#[path = "hub/tests_legacy_out.rs"]
mod tests_legacy_out;
#[cfg(test)]
mod tests_md;
#[cfg(test)]
mod tests_misc;
#[cfg(test)]
mod tests_mol2_out;
#[cfg(test)]
#[path = "hub/tests_ob_reports.rs"]
mod tests_ob_reports;
#[cfg(test)]
mod tests_outputs;
#[cfg(test)]
mod tests_pdb_fields;
#[cfg(test)]
mod tests_reaction;
#[cfg(test)]
mod tests_reports;
#[cfg(test)]
#[path = "hub/tests_simple.rs"]
mod tests_simple;
#[cfg(test)]
mod tests_stereo2d;
#[cfg(test)]
#[path = "hub/tests_surface.rs"]
mod tests_surface;
#[cfg(test)]
#[path = "hub/tests_upstream_io.rs"]
mod tests_upstream_io;
#[cfg(test)]
mod tests_vasp;
#[path = "hub/vasp.rs"]
mod vasp;
#[path = "hub/write.rs"]
mod write;
#[path = "hub/write_extra.rs"]
mod write_extra;
#[path = "hub/write_more.rs"]
mod write_more;

#[cfg(test)]
mod tests_pdb_aromatic;

pub use checked::{
    HubCheckOptions, HubCheckPolicy, HubCheckSpec, HubCheckedConversion, HubCheckedRecord,
    HubExtraFields, HubFieldCheck, HubRequiredFields, hub_check_structure,
    hub_check_structure_with_options, hub_check_structure_with_spec, hub_convert_checked,
    hub_convert_checked_with_options, hub_convert_checked_with_spec,
};
pub use checked_input_stereo::hub_convert_checked_with_input_stereo;
pub use detect::{hub_detect_format, hub_detect_output_program};
pub use mol2_checked::{
    HubCheckedMol2Conversion, HubCheckedMol2Record, HubMol2CheckOptions,
    hub_convert_to_mol2_checked,
};
pub use registry::{HUB_FORMATS, HubFormat, hub_format};

/// One structure passed between a reader and a writer.
#[derive(Clone, Default)]
pub struct HubStructure {
    /// Title, record name or comment line.
    pub title: String,
    /// Atomic number of each atom (0 for a dummy or unknown atom).
    pub atomic_numbers: Vec<u8>,
    /// Molecular graph, when the source has one. Atom `i` of the graph is
    /// atom `i` of [`Self::atomic_numbers`].
    pub molecule: Option<Molecule>,
    /// Cartesian coordinates in Å, one per atom.
    pub positions: Option<Vec<[f64; 3]>>,
    /// The coordinates are a 2D drawing (z = 0).
    pub two_dimensional: bool,
    /// Hydrogens may be missing from the coordinates (PDB-style heavy-atom
    /// files): when bonds are perceived and the structure has no hydrogen
    /// atom, valence left over becomes implicit hydrogens. Off for
    /// full-atom formats (XYZ, program outputs), where it stays radical,
    /// as Open Babel does.
    pub implicit_hydrogens: bool,
    /// Lattice vectors in Å (rows a, b, c) for periodic structures.
    pub cell: Option<[[f64; 3]; 3]>,
    /// Explicit per-atom formal charges from a coordinate-only source.
    /// `None` for an atom means the source did not specify a charge.
    pub formal_charges: Option<Vec<Option<i8>>>,
    /// Per-atom partial charges.
    pub partial_charges: Option<Vec<f64>>,
    /// Total charge, when the source states it.
    pub charge: Option<i32>,
    /// Spin multiplicity, when the source states it.
    pub multiplicity: Option<u32>,
    /// Energy of this geometry in Hartree, when the source states it.
    pub energy_hartree: Option<f64>,
    /// Name/value data fields (SD data, program name, …), in source order.
    pub properties: Vec<(String, String)>,
    /// Residue membership of each atom (PDB-style sources).
    pub residues: Option<Vec<HubResidueAtom>>,
}

/// Residue membership of one atom, as PDB-style formats record it.
#[derive(Debug, Clone, PartialEq, Eq, Default)]
pub struct HubResidueAtom {
    /// Atom name as written (PDB columns 13-16, padding kept).
    pub atom_name: String,
    /// Residue name (`ALA`, `HOH`, ` DA`).
    pub residue_name: String,
    /// Residue sequence number.
    pub residue_number: i32,
    /// Chain identifier.
    pub chain: String,
    /// The record was `HETATM`.
    pub hetero: bool,
}

impl std::fmt::Debug for HubStructure {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("HubStructure")
            .field("title", &self.title)
            .field("atomic_numbers", &self.atomic_numbers)
            .field(
                "bonds",
                &self
                    .molecule
                    .as_ref()
                    .map(chematic_core::Molecule::bond_count),
            )
            .field("positions", &self.positions)
            .field("two_dimensional", &self.two_dimensional)
            .field("implicit_hydrogens", &self.implicit_hydrogens)
            .field("cell", &self.cell)
            .field("formal_charges", &self.formal_charges)
            .field("charge", &self.charge)
            .field("multiplicity", &self.multiplicity)
            .field("energy_hartree", &self.energy_hartree)
            .field("properties", &self.properties)
            .field("residues", &self.residues.as_ref().map(Vec::len))
            .finish()
    }
}

impl HubStructure {
    /// A structure from a molecular graph and optional 3D coordinates.
    pub fn from_molecule(
        molecule: Molecule,
        positions: Option<Vec<[f64; 3]>>,
        title: impl Into<String>,
    ) -> Self {
        let atomic_numbers = molecule
            .atoms()
            .map(|(_, a)| {
                if a.wildcard {
                    0
                } else {
                    a.element.atomic_number()
                }
            })
            .collect();
        Self {
            title: title.into(),
            atomic_numbers,
            molecule: Some(molecule),
            positions,
            ..Self::default()
        }
    }

    /// A coordinate-only structure.
    pub fn from_atoms(
        elements: &[Element],
        positions: Vec<[f64; 3]>,
        title: impl Into<String>,
    ) -> Self {
        Self {
            title: title.into(),
            atomic_numbers: elements.iter().map(|e| e.atomic_number()).collect(),
            positions: Some(positions),
            ..Self::default()
        }
    }

    /// Number of atoms.
    pub fn atom_count(&self) -> usize {
        self.atomic_numbers.len()
    }

    /// The molecular graph a graph writer would use: the source graph, else
    /// bonds perceived from the coordinates (see [`HubOptions`]).
    pub fn graph(&self, options: &HubOptions) -> Result<Molecule, HubError> {
        graph::graph(self, options)
            .map(std::borrow::Cow::into_owned)
            .map_err(|message| HubError::Write {
                format: "graph".into(),
                message,
            })
    }

    /// JSON used by the Python and WASM bindings: `title`,
    /// `atomic_numbers`, `positions` (Å or null), `two_dimensional`, `cell`,
    /// `formal_charges`, `partial_charges`, `charge`, `multiplicity`, `energy_hartree`,
    /// `properties` ([[name, value]]) and `residues` ([{atom_name,
    /// residue_name, residue_number, chain, hetero}] or null).
    pub fn to_json(&self) -> serde_json::Value {
        serde_json::json!({
            "title": self.title,
            "atomic_numbers": self.atomic_numbers,
            "positions": self.positions,
            "two_dimensional": self.two_dimensional,
            "cell": self.cell,
            "formal_charges": self.formal_charges,
            "partial_charges": self.partial_charges,
            "charge": self.charge,
            "multiplicity": self.multiplicity,
            "energy_hartree": self.energy_hartree,
            "properties": self.properties,
            "residues": self.residues.as_ref().map(|r| r.iter().map(|a| serde_json::json!({
                "atom_name": a.atom_name,
                "residue_name": a.residue_name,
                "residue_number": a.residue_number,
                "chain": a.chain,
                "hetero": a.hetero,
            })).collect::<Vec<_>>()),
        })
    }

    /// Value of a property by name.
    pub fn property(&self, name: &str) -> Option<&str> {
        self.properties
            .iter()
            .find(|(k, _)| k == name)
            .map(|(_, v)| v.as_str())
    }
}

/// Which geometries of a multi-geometry output (optimization, trajectory)
/// a reader returns.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum HubFrames {
    /// The last geometry (Open Babel's behavior for program outputs).
    #[default]
    Last,
    /// Every geometry, in file order.
    All,
}

/// Conversion options.
#[derive(Debug, Clone, PartialEq)]
pub struct HubOptions {
    /// Perceive bonds and bond orders from coordinates when a coordinate-only
    /// structure is written to a graph format (default on, as Open Babel).
    pub perceive_bonds: bool,
    /// Read PDB bonds exclusively from explicit CONECT records. Unlisted
    /// pairs remain unbonded, even when nearby. Only the single-model,
    /// no-alternate-location profile of `parse_pdb_conect` is supported.
    pub pdb_explicit_connectivity: bool,
    /// Extra distance (Å) added to the covalent radius sum when perceiving
    /// bonds.
    pub bond_tolerance: f64,
    /// Geometries returned from multi-geometry outputs.
    pub frames: HubFrames,
    /// Remove hydrogens that SMILES output can leave implicit (default on).
    pub smiles_implicit_hydrogens: bool,
    /// Largest input accepted, in bytes.
    pub max_input_bytes: usize,
}

impl Default for HubOptions {
    fn default() -> Self {
        Self {
            perceive_bonds: true,
            pdb_explicit_connectivity: false,
            bond_tolerance: 0.40,
            frames: HubFrames::Last,
            smiles_implicit_hydrogens: true,
            max_input_bytes: 1 << 30,
        }
    }
}

/// Why a conversion was refused.
#[derive(Debug, Clone, PartialEq, Eq)]
#[non_exhaustive]
pub enum HubError {
    /// The format ID is not registered.
    UnknownFormat(String),
    /// The format is registered but cannot be read.
    NotReadable(String),
    /// The format is registered but cannot be written.
    NotWritable(String),
    /// The input could not be read in this format.
    Read { format: String, message: String },
    /// The structures could not be written in this format.
    Write { format: String, message: String },
    /// The input holds no structure.
    Empty { format: String },
    /// The input exceeds [`HubOptions::max_input_bytes`].
    TooLarge { bytes: usize, limit: usize },
}

impl std::fmt::Display for HubError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::UnknownFormat(id) => write!(f, "unknown format '{id}'"),
            Self::NotReadable(id) => write!(f, "format '{id}' cannot be read"),
            Self::NotWritable(id) => write!(f, "format '{id}' cannot be written"),
            Self::Read { format, message } => write!(f, "reading {format}: {message}"),
            Self::Write { format, message } => write!(f, "writing {format}: {message}"),
            Self::Empty { format } => write!(f, "{format} input holds no structure"),
            Self::TooLarge { bytes, limit } => {
                write!(f, "input is {bytes} bytes, above the {limit}-byte limit")
            }
        }
    }
}

impl std::error::Error for HubError {}

/// Read every structure of `text` in format `format` (an ID or alias).
pub fn hub_read(
    format: &str,
    text: &str,
    options: &HubOptions,
) -> Result<Vec<HubStructure>, HubError> {
    let spec = hub_format(format).ok_or_else(|| HubError::UnknownFormat(format.to_string()))?;
    if !spec.read {
        return Err(HubError::NotReadable(spec.id.to_string()));
    }
    if options.pdb_explicit_connectivity && spec.id != "pdb" {
        return Err(HubError::Read {
            format: spec.id.to_string(),
            message: "explicit PDB connectivity requires PDB input".into(),
        });
    }
    if text.len() > options.max_input_bytes {
        return Err(HubError::TooLarge {
            bytes: text.len(),
            limit: options.max_input_bytes,
        });
    }
    let structures = read::read(spec.id, text, options).map_err(|message| HubError::Read {
        format: spec.id.to_string(),
        message,
    })?;
    if structures.is_empty() {
        return Err(HubError::Empty {
            format: spec.id.to_string(),
        });
    }
    Ok(structures)
}

/// Write `structures` in format `format` (an ID or alias).
pub fn hub_write(
    format: &str,
    structures: &[HubStructure],
    options: &HubOptions,
) -> Result<String, HubError> {
    let spec = hub_format(format).ok_or_else(|| HubError::UnknownFormat(format.to_string()))?;
    if !spec.write {
        return Err(HubError::NotWritable(spec.id.to_string()));
    }
    if structures.is_empty() {
        return Err(HubError::Write {
            format: spec.id.to_string(),
            message: "no structure to write".into(),
        });
    }
    write::write(spec.id, structures, options).map_err(|message| HubError::Write {
        format: spec.id.to_string(),
        message,
    })
}

/// Registered formats as JSON: [{id, aliases, description, read, write}].
pub fn hub_formats_json() -> serde_json::Value {
    serde_json::Value::Array(
        HUB_FORMATS
            .iter()
            .map(|f| {
                serde_json::json!({
                    "id": f.id, "aliases": f.aliases, "description": f.description,
                    "read": f.read, "write": f.write,
                })
            })
            .collect(),
    )
}

/// Convert `text` from one format to another.
pub fn hub_convert(
    text: &str,
    input_format: &str,
    output_format: &str,
    options: &HubOptions,
) -> Result<String, HubError> {
    // Check the output format before reading, so an unknown output ID is
    // reported without parsing the input.
    let out = hub_format(output_format)
        .ok_or_else(|| HubError::UnknownFormat(output_format.to_string()))?;
    if !out.write {
        return Err(HubError::NotWritable(out.id.to_string()));
    }
    let structures = hub_read(input_format, text, options)?;
    // An SDF-to-SDF conversion does not request a graph or coordinate edit.
    // Retain the validated source records instead of projecting their CTfile
    // annotations through HubStructure, which cannot represent them all.
    if out.id == "sdf" && hub_format(input_format).is_some_and(|f| f.id == "sdf") {
        let mut retained = text.to_owned();
        let terminated = text
            .lines()
            .rev()
            .find(|line| !line.trim().is_empty())
            .is_some_and(|line| line.trim_end_matches('\r') == "$$$$");
        if !terminated {
            if !retained.ends_with('\n') {
                retained.push('\n');
            }
            retained.push_str("$$$$\n");
        }
        return Ok(retained);
    }
    hub_write(out.id, &structures, options)
}

/// Generate a screened 3D MOL2 from one plain SMILES token and check its
/// read-back using chematic's RDKit-compatible MOL2 reader and SMILES writer.
///
/// The geometry screen verifies supported declared stereo, bond lengths and
/// close contacts. It is heuristic and does not prove experimental geometry.
/// The read-back check rejects changes, including extra perceived stereo, as
/// seen by the in-process reader. Other readers can interpret MOL2 differently.
/// Disconnected graphs, unsupported stereo, enhanced groups, and exhausted
/// embedding attempts fail rather than returning an unchecked result.
pub fn hub_smiles_to_mol2_3d_checked(
    smiles: &str,
    random_seed: i32,
    max_seeds: usize,
) -> Result<String, HubError> {
    let fail = |message: String| HubError::Write {
        format: "mol2".into(),
        message,
    };
    let token = smiles.trim();
    if token.is_empty() || token.chars().any(char::is_whitespace) || token.contains('|') {
        return Err(fail(
            "expected one plain SMILES token without title or CX fields".into(),
        ));
    }
    let options = HubOptions::default();
    let mut structures = hub_read("smi", token, &options)?;
    if structures.len() != 1 {
        return Err(fail("3D MOL2 requires exactly one SMILES record".into()));
    }
    let structure = &mut structures[0];
    let graph = graph::graph(structure, &options)
        .map_err(fail)?
        .into_owned();
    if graph.has_atropisomers() {
        return Err(fail(
            "3D embedding does not verify atropisomer stereo".into(),
        ));
    }
    let expected = chematic_smiles::rdkit_canonical_smiles(&graph)
        .map_err(|e| fail(format!("input identity: {e}")))?;
    let with_h = chematic_chem::add_hydrogens(&graph);
    let embed = chematic_3d::rdkit_embed::RdkitEmbedOptions {
        random_seed,
        ..Default::default()
    };
    let result =
        chematic_3d::rdkit_embed::etkdg_embed_corrected_checked(&with_h, &embed, max_seeds)
            .map_err(|e| fail(format!("3D embedding: {e}")))?;
    let positions = result.coordinates.ok_or_else(|| fail(format!(
        "no screened conformer after {} attempts (embedding {}, geometry {}, stereo {}, unevaluable {})",
        result.attempts, result.embedding_failures, result.geometry_rejections,
        result.stereo_rejections, result.unevaluable_stereo
    )))?;
    structure.atomic_numbers = with_h
        .atoms()
        .map(|(_, a)| a.element.atomic_number())
        .collect();
    structure.molecule = Some(with_h);
    structure.positions = Some(positions);
    structure.two_dimensional = false;
    structure.implicit_hydrogens = false;
    let text = hub_write("mol2", &structures, &options)?;
    let actual = chematic_smiles::rdkit::rdkit_mol_from_mol2_block_with_charge_fallback(
        &text, true, true, true,
    )
    .map_err(|e| fail(format!("MOL2 read-back: {e}")))?
    .smiles;
    if actual != expected {
        return Err(fail(format!(
            "MOL2 read-back identity differs: expected {expected}, got {actual}"
        )));
    }
    Ok(text)
}

/// Selected metadata and stereo risks when writing one structure as MOL2.
///
/// Indices are zero-based in the source graph before implicit hydrogens are
/// added. This is not an exhaustive loss report: source formats may discard
/// information during parsing, and MOL2 readers differ in their interpretation.
#[derive(Debug, Clone, PartialEq, Eq, serde::Serialize)]
pub struct HubMol2StructureReport {
    /// Mass numbers are not written by the hub MOL2 writer.
    pub isotope_atoms: Vec<u32>,
    /// Atom-map numbers are not written by the hub MOL2 writer.
    pub atom_map_atoms: Vec<u32>,
    /// Input atom stereo has no explicit MOL2 descriptor. A 3D geometry may
    /// encode it, while a flat layout cannot encode a tetrahedral center.
    pub configured_stereo_atoms: Vec<u32>,
    /// Directional bond marks are not written directly; readers may infer
    /// geometry from coordinates.
    pub directional_bonds: Vec<u32>,
    /// Dative bond type and donor-to-acceptor direction are not encoded by
    /// the hub MOL2 writer. Indices refer to source bonds.
    pub projected_dative_bonds: Vec<u32>,
    /// Quadruple, zero and query bond types use a non-exact MOL2 projection
    /// whose interpretation can vary by reader.
    pub generic_mol2_bond_type_bonds: Vec<u32>,
    /// Atropisomer configurations and enhanced stereo groups are not written.
    pub atropisomer_bonds: Vec<u32>,
    pub enhanced_stereo_groups: usize,
    /// Unconfigured S/P atoms with four neighbors after implicit hydrogens
    /// are expanded in a flat layout. Some readers infer stereo from geometry.
    pub flat_unconfigured_four_neighbor_s_or_p: Vec<u32>,
    /// Source atoms detected as potential tetrahedral centers without a
    /// configuration. A reader may assign them from the output coordinates.
    /// This detector is not a complete survey of all stereogenic atoms.
    pub unconfigured_potential_stereo_atoms: Vec<u32>,
    /// Number of potential E/Z bonds without a resolved configuration.
    /// Coordinates may cause a reader to assign one. This is a count, not
    /// a guarantee that all stereogenic bond classes were detected.
    pub unconfigured_potential_ez_count: usize,
    /// Whether the RDKit-style default stereoisomer flippers have more than
    /// one assignment, or `None` when that model cannot process the graph.
    /// This is a molecule-level warning and does not locate stereo elements.
    pub rdkit_style_multiple_stereo_assignments: Option<bool>,
    /// True when the writer uses a flat drawing, including a generated layout.
    pub flat_coordinates: bool,
}

/// A hub MOL2 conversion and selected source-graph loss/risk information.
#[derive(Debug, Clone, serde::Serialize)]
pub struct HubMol2ConversionReport {
    pub text: String,
    pub structures: Vec<HubMol2StructureReport>,
}

/// Convert to MOL2 and report selected source-graph fields not explicitly
/// represented by this writer. This does not assess all metadata loss or
/// validate a round-trip through an external reader.
pub fn hub_convert_to_mol2_with_report(
    text: &str,
    input_format: &str,
    options: &HubOptions,
) -> Result<HubMol2ConversionReport, HubError> {
    use chematic_core::{BondOrder, Chirality, Element};
    let structures = hub_read(input_format, text, options)?;
    let output = hub_write("mol2", &structures, options)?;
    let mut reports = Vec::with_capacity(structures.len());
    for source in &structures {
        let mol = graph::graph(source, options).map_err(|message| HubError::Write {
            format: "mol2".into(),
            message,
        })?;
        let flat = source.positions.is_none() || source.two_dimensional;
        reports.push(HubMol2StructureReport {
            isotope_atoms: mol
                .atoms()
                .filter_map(|(i, a)| a.isotope.map(|_| i.0))
                .collect(),
            atom_map_atoms: mol
                .atoms()
                .filter_map(|(i, a)| a.atom_map.map(|_| i.0))
                .collect(),
            configured_stereo_atoms: mol
                .atoms()
                .filter_map(|(i, a)| (a.chirality != Chirality::None).then_some(i.0))
                .collect(),
            directional_bonds: mol
                .bonds()
                .filter_map(|(i, b)| {
                    (matches!(b.order, BondOrder::Up | BondOrder::Down)
                        || mol.bond_direction(i).is_some())
                    .then_some(i.0)
                })
                .collect(),
            projected_dative_bonds: mol
                .bonds()
                .filter_map(|(i, b)| (b.order == BondOrder::Dative).then_some(i.0))
                .collect(),
            generic_mol2_bond_type_bonds: mol
                .bonds()
                .filter_map(|(i, b)| {
                    matches!(
                        b.order,
                        BondOrder::Quadruple
                            | BondOrder::Zero
                            | BondOrder::QueryAny
                            | BondOrder::QuerySingleOrDouble
                            | BondOrder::QuerySingleOrAromatic
                            | BondOrder::QueryDoubleOrAromatic
                    )
                    .then_some(i.0)
                })
                .collect(),
            atropisomer_bonds: mol.atropisomers().into_iter().map(|(i, _)| i.0).collect(),
            enhanced_stereo_groups: mol.stereo_groups().len(),
            flat_unconfigured_four_neighbor_s_or_p: mol
                .atoms()
                .filter_map(|(i, a)| {
                    (flat
                        && matches!(a.element, Element::S | Element::P)
                        && mol.degree(i) + usize::from(chematic_core::implicit_hcount(&mol, i))
                            == 4
                        && a.chirality == Chirality::None)
                        .then_some(i.0)
                })
                .collect(),
            unconfigured_potential_stereo_atoms: chematic_chem::potential_stereocenter_indices(
                &mol,
            )
            .into_iter()
            .filter(|&i| {
                let atom = mol.atom(i);
                atom.chirality == Chirality::None && atom.cip_code.is_none()
            })
            .map(|i| i.0)
            .collect(),
            unconfigured_potential_ez_count: chematic_chem::ez_completeness(&mol).unspecified,
            rdkit_style_multiple_stereo_assignments: chematic_smiles::rdkit_stereoisomer_count(
                &mol,
            )
            .ok()
            .map(|n| n > 1),
            flat_coordinates: flat,
        });
    }
    Ok(HubMol2ConversionReport {
        text: output,
        structures: reports,
    })
}

/// A checked conversion whose format is either `mol2` or V2000 `mol`.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct CheckedMol2OrMol {
    /// Generated text. A `mol2` result has screened 3D coordinates; a `mol`
    /// result is a 2D V2000 representation.
    pub text: String,
    /// Exact output format identifier: `mol2` or `mol`.
    pub format: &'static str,
    /// The checked MOL2 rejection when V2000 was used; absent for MOL2.
    pub mol2_rejection: Option<String>,
}

/// Try checked 3D MOL2, then checked 2D V2000 when MOL2 cannot be returned.
///
/// Both identity checks use chematic's in-process readers and canonical
/// writer, not an external reader. Other readers can differ; atom maps or
/// other properties not covered by canonical identity may not be preserved.
/// A V2000 result is not a MOL2 record or a 3D conformer.
pub fn hub_smiles_to_mol2_or_mol_checked(
    smiles: &str,
    random_seed: i32,
    max_seeds: usize,
) -> Result<CheckedMol2OrMol, HubError> {
    let fail = |message: String| HubError::Write {
        format: "mol".into(),
        message,
    };
    if !(1..=16).contains(&max_seeds)
        || random_seed < 0
        || random_seed.checked_mul(max_seeds as i32).is_none()
    {
        return Err(fail("invalid 3D seed schedule".into()));
    }
    let token = smiles.trim();
    if token.is_empty() || token.chars().any(char::is_whitespace) || token.contains('|') {
        return Err(fail(
            "expected one plain SMILES token without title or CX fields".into(),
        ));
    }
    if token.contains('.') {
        return Err(fail("disconnected SMILES are not supported".into()));
    }
    let options = HubOptions::default();
    let structures = hub_read("smi", token, &options)?;
    if structures.len() != 1 {
        return Err(fail("expected exactly one SMILES record".into()));
    }
    let input = graph::graph(&structures[0], &options).map_err(fail)?;
    if input.has_atropisomers() {
        return Err(fail("conversion does not verify atropisomer stereo".into()));
    }
    let expected = chematic_smiles::rdkit_canonical_smiles(&input)
        .map_err(|error| fail(format!("input identity: {error}")))?;
    let mol2_rejection = match hub_smiles_to_mol2_3d_checked(token, random_seed, max_seeds) {
        Ok(text) => {
            return Ok(CheckedMol2OrMol {
                text,
                format: "mol2",
                mol2_rejection: None,
            });
        }
        Err(error) => error.to_string(),
    };
    let fail_fallback =
        |message: String| fail(format!("MOL2 rejected: {mol2_rejection}; V2000: {message}"));
    let text = hub_write("mol", &structures, &options).map_err(|e| fail_fallback(e.to_string()))?;
    let output = hub_read("mol", &text, &options).map_err(|e| fail_fallback(e.to_string()))?;
    if output.len() != 1 {
        return Err(fail_fallback(
            "read-back did not return exactly one molecule".into(),
        ));
    }
    let output_graph = graph::graph(&output[0], &options).map_err(fail_fallback)?;
    let actual = chematic_smiles::rdkit_canonical_smiles(&output_graph)
        .map_err(|error| fail_fallback(format!("read-back identity: {error}")))?;
    if actual != expected {
        return Err(fail_fallback(format!(
            "read-back identity differs: expected {expected}, got {actual}"
        )));
    }
    Ok(CheckedMol2OrMol {
        text,
        format: "mol",
        mol2_rejection: Some(mol2_rejection),
    })
}

/// Whether `format` names a binary format (read and written as base64 by
/// the text API).
fn is_binary(format: &str) -> bool {
    hub_format(format).is_some_and(|f| matches!(f.id, "bcif" | "cdx" | "png" | "stl"))
}

/// [`hub_read`] for a file's bytes: binary formats (`cdx`) as they are,
/// text formats as UTF-8.
pub fn hub_read_bytes(
    format: &str,
    bytes: &[u8],
    options: &HubOptions,
) -> Result<Vec<HubStructure>, HubError> {
    // CDX and BinaryCIF are the binary formats the hub reads.
    let id = hub_format(format).map_or("", |f| f.id);
    if !matches!(id, "bcif" | "cdx") {
        let text = std::str::from_utf8(bytes).map_err(|e| HubError::Read {
            format: format.to_string(),
            message: format!("input is not UTF-8: {e}"),
        })?;
        return hub_read(format, text, options);
    }
    if bytes.len() > options.max_input_bytes {
        return Err(HubError::TooLarge {
            bytes: bytes.len(),
            limit: options.max_input_bytes,
        });
    }
    let failed = |message| HubError::Read {
        format: id.to_string(),
        message,
    };
    let structures = if id == "bcif" {
        bcif::read_bytes(bytes, options).map_err(failed)?
    } else {
        let cdxml = cdx::to_cdxml(bytes).map_err(failed)?;
        read::cdxml(&cdxml).map_err(failed)?
    };
    if structures.is_empty() {
        return Err(HubError::Empty { format: id.into() });
    }
    Ok(structures)
}

/// [`hub_write`] as a file's bytes: binary formats (`cdx`) raw, text
/// formats as UTF-8.
pub fn hub_write_bytes(
    format: &str,
    structures: &[HubStructure],
    options: &HubOptions,
) -> Result<Vec<u8>, HubError> {
    let text = hub_write(format, structures, options)?;
    if !is_binary(format) {
        return Ok(text.into_bytes());
    }
    // The hub's own base64 always decodes.
    Ok(cdx::base64_decode(&text).unwrap_or_default())
}

/// [`hub_convert`] on a file's bytes, so binary formats (`cdx`) can be
/// read and written.
pub fn hub_convert_bytes(
    input: &[u8],
    input_format: &str,
    output_format: &str,
    options: &HubOptions,
) -> Result<Vec<u8>, HubError> {
    if !is_binary(input_format) && !is_binary(output_format) {
        let text = std::str::from_utf8(input).map_err(|e| HubError::Read {
            format: input_format.to_string(),
            message: format!("input is not UTF-8: {e}"),
        })?;
        return hub_convert(text, input_format, output_format, options).map(String::into_bytes);
    }
    let out = hub_format(output_format)
        .ok_or_else(|| HubError::UnknownFormat(output_format.to_string()))?;
    if !out.write {
        return Err(HubError::NotWritable(out.id.to_string()));
    }
    let structures = hub_read_bytes(input_format, input, options)?;
    hub_write_bytes(out.id, &structures, options)
}

/// A ChemDraw CDX file as CDXML text (pages, groups, fragments, nodes,
/// bonds and text; graphics and reaction arrows are left out).
pub fn cdx_to_cdxml(bytes: &[u8]) -> Result<String, String> {
    cdx::to_cdxml(bytes)
}

/// CDXML text (pages, groups, fragments, nodes, bonds and text) as a
/// ChemDraw CDX file.
pub fn cdxml_to_cdx(text: &str) -> Result<Vec<u8>, String> {
    cdx::from_cdxml(text)
}
