//! Small, composable CLI for the common topology-bearing format bridge.

#![forbid(unsafe_code)]

use clap::{Args, Parser, Subcommand};
use std::fs;
use std::io::{self, Read, Write};
use std::path::PathBuf;

mod batch_cli;
mod checked_cli;
mod checkpoint_cli;
mod conformer_batch_cli;
mod conversion_format;
mod dispatch;
mod element_cli;
mod format_record;
mod fract;
mod gpr;
mod gromos96;
mod hub_cli;
mod lpmd;
mod normalize_table;
mod sdf_validate_cli;
mod smarts_explain_cli;
mod smarts_rewrite_cli;
mod smarts_stereo_cli;
mod trajectory_cli;
mod trajectory_json;
mod unixyz;
mod viewmol;
use batch_cli::*;

use chemilva_cli::{
    ghs as ghs_cli, mixture as mixture_cli, regulatory as regulatory_cli, sds as sds_cli,
};

#[derive(Parser, Debug)]
#[command(
    name = "chematic",
    version,
    about = "Common chematic molecule utilities"
)]
struct Cli {
    #[command(subcommand)]
    command: Command,
}

#[derive(Args, Clone, Debug)]
struct BatchLimits {
    /// Maximum batch input size in bytes.
    #[arg(long, default_value_t = 64 * 1024 * 1024)]
    max_input_bytes: usize,
    /// Maximum number of non-empty, non-comment records.
    #[arg(long, default_value_t = 100_000)]
    max_records: usize,
    /// Maximum physical line size in bytes.
    #[arg(long, default_value_t = 1 * 1024 * 1024)]
    max_line_bytes: usize,
}

const MAX_OUTPUT_BYTES: usize = 64 * 1024 * 1024;
const MAX_INPUT_BYTES: usize = 64 * 1024 * 1024;
const MAX_SMILES_INPUT_BYTES: usize = 1 << 20;
const MAX_SMILES_ATOMS: usize = 10_000;

impl Default for BatchLimits {
    fn default() -> Self {
        Self {
            max_input_bytes: 64 * 1024 * 1024,
            max_records: 100_000,
            max_line_bytes: 1024 * 1024,
        }
    }
}

#[derive(Subcommand, Debug)]
enum Command {
    /// Deprecated, use the chemilva command: evaluate sourced mixture concentrations and reviewed rule conditions offline.
    Mixture(mixture_cli::Options),
    /// Deprecated, use the chemilva command: validate or roundtrip structured sixteen-section SDS JSON offline.
    Sds(sds_cli::Options),
    /// Deprecated, use the chemilva command: look up published GHS classification and label evidence offline.
    Ghs(ghs_cli::Options),
    /// Deprecated, use the chemilva command: screen Japan's chemical regulatory list offline (not a compliance decision).
    Regulatory(regulatory_cli::Options),
    /// Append molecular normalization results to a CSV or TSV table.
    Normalize {
        /// Input table path, or - for stdin.
        input: PathBuf,
        /// Output table path, or - for stdout.
        #[arg(short, long)]
        output: PathBuf,
        /// Name of the SMILES column.
        #[arg(long, default_value = "smiles")]
        smiles_column: String,
        /// Input format. SMILES line input is written as TSV.
        #[arg(long, default_value = "csv", value_parser = ["csv", "tsv", "smi"])]
        format: String,
        /// Result columns to append, separated by commas. Status and diagnostics are always included.
        #[arg(long, value_delimiter = ',', default_value = "canonical_smiles,parent_smiles,tautomer_smiles,identity_key", value_parser = ["canonical_smiles", "parent_smiles", "tautomer_smiles", "identity_key"])]
        fields: Vec<String>,
    },
    /// Stream XTC coordinates to Extended XYZ with caller-provided elements.
    TrajectoryXtcToExtxyz(trajectory_cli::Options),
    /// Convert XTC / TRR / DCD to or from frame JSON (Å, Å/ps, kJ/(mol Å), ps).
    TrajectoryConvert(trajectory_json::Options),
    /// Look up a chemical element by name, symbol, or atomic number.
    Element(element_cli::Options),
    /// Search chemical elements by periodic-table and property filters.
    ElementSearch(element_cli::SearchOptions),

    /// Generate 3D conformer ensembles from a JSON array of SMILES.
    ConformerBatch(conformer_batch_cli::Options),
    /// Validate every record of an SDF file; exit 1 if any record is rejected.
    Validate(sdf_validate_cli::ValidateArgs),
    /// Inspect or rewrite one bounded format-specific record without graph projection.
    FormatRecord {
        /// Format-specific record profile.
        #[arg(long, value_enum)]
        format: format_record::RecordFormat,
        #[arg(short, long)]
        input: Option<PathBuf>,
        #[arg(short, long)]
        output: Option<PathBuf>,
        /// Emit represented data as JSON; POS is inspect-only.
        #[arg(long, conflicts_with = "from_json")]
        inspect: bool,
        /// Read record JSON and write the selected format.
        #[arg(long)]
        from_json: bool,
        #[arg(long, default_value_t = 16 * 1024 * 1024)]
        max_input_bytes: usize,
    },
    /// Retain checked GROMOS96 blocks, labels and all coordinate frames.
    Gromos96 {
        #[arg(short, long)]
        input: Option<PathBuf>,
        #[arg(short, long)]
        output: Option<PathBuf>,
        #[arg(long, conflicts_with_all = ["from_json", "angstrom"])]
        inspect: bool,
        #[arg(long)]
        from_json: bool,
        /// Emit Angstrom positions and BOX vectors; requires declared source units.
        #[arg(long)]
        angstrom: bool,
        /// Caller-owned unit: nm or angstrom; absence means unspecified.
        #[arg(long, conflicts_with = "from_json")]
        length_unit: Option<String>,
        #[arg(long, default_value_t = 64 * 1024 * 1024)]
        max_input_bytes: usize,
    },
    /// Read/write all frames of a checked LPMD 2.0 text trajectory.
    Lpmd {
        #[arg(short, long)]
        input: Option<PathBuf>,
        #[arg(short, long)]
        output: Option<PathBuf>,
        #[arg(long, conflicts_with_all = ["from_json", "angstrom"])]
        inspect: bool,
        #[arg(long)]
        from_json: bool,
        /// Explicit Cartesian positions (angstroms), grouped by frame.
        #[arg(long)]
        angstrom: bool,
        #[arg(long, default_value_t = 64 * 1024 * 1024)]
        max_input_bytes: usize,
    },
    /// Retain ViewMol raw units/fixed axes or explicitly inspect/project geometry.
    Viewmol {
        #[arg(short, long)]
        input: Option<PathBuf>,
        #[arg(short, long)]
        output: Option<PathBuf>,
        #[arg(long, conflicts_with_all = ["from_json", "angstrom"])]
        inspect: bool,
        #[arg(long)]
        from_json: bool,
        /// Emit only checked Angstrom coordinate arrays as JSON.
        #[arg(long)]
        angstrom: bool,
        #[arg(long, default_value_t = 64 * 1024 * 1024)]
        max_input_bytes: usize,
    },
    /// Read/write one UniChem XYZ record, retaining title and coordinate decimals.
    Unixyz {
        #[arg(short, long)]
        input: Option<PathBuf>,
        #[arg(short, long)]
        output: Option<PathBuf>,
        /// Emit editable JSON instead of UniChem XYZ text.
        #[arg(long, conflicts_with = "from_json")]
        inspect: bool,
        /// Read strict record JSON and emit UniChem XYZ text.
        #[arg(long)]
        from_json: bool,
        #[arg(long, default_value_t = 64 * 1024 * 1024)]
        max_input_bytes: usize,
    },
    /// Read/write gpr 100, retaining nm coordinates, bond codes and partial charges.
    Gpr {
        #[arg(short, long)]
        input: Option<PathBuf>,
        #[arg(short, long)]
        output: Option<PathBuf>,
        /// Emit editable JSON instead of gpr text.
        #[arg(long, conflicts_with = "from_json")]
        inspect: bool,
        /// Read strict record JSON and emit gpr text.
        #[arg(long)]
        from_json: bool,
        #[arg(long, default_value_t = 64 * 1024 * 1024)]
        max_input_bytes: usize,
    },
    /// Read/write a single-cell fract record while retaining decimal/uncertainty tokens.
    Fract {
        #[arg(short, long)]
        input: Option<PathBuf>,
        #[arg(short, long)]
        output: Option<PathBuf>,
        /// Emit editable JSON instead of fract text.
        #[arg(long, conflicts_with = "from_json")]
        inspect: bool,
        /// Read strict record JSON and emit fract text.
        #[arg(long)]
        from_json: bool,
        #[arg(long, default_value_t = 64 * 1024 * 1024)]
        max_input_bytes: usize,
    },
    /// Preserve all frames of a formatted Classic DL-POLY HISTORY trajectory.
    DlpolyHistory {
        #[arg(short, long)]
        input: Option<PathBuf>,
        #[arg(short, long)]
        output: Option<PathBuf>,
        #[arg(long, conflicts_with = "from_json")]
        inspect: bool,
        #[arg(long, conflicts_with = "inspect")]
        from_json: bool,
        #[arg(long, default_value_t = 64 * 1024 * 1024)]
        max_input_bytes: usize,
    },
    /// Preserve a Cartesian NWChem GEOMETRY block; full calculation decks refuse.
    NwchemGeometry {
        #[arg(short, long)]
        input: Option<PathBuf>,
        #[arg(short, long)]
        output: Option<PathBuf>,
        #[arg(long, conflicts_with = "from_json")]
        inspect: bool,
        #[arg(long, conflicts_with = "inspect")]
        from_json: bool,
        #[arg(long, default_value_t = 16 * 1024 * 1024)]
        max_input_bytes: usize,
    },
    /// Read/write one Tinker XYZ frame, preserving names, force-field types and connectivity.
    TinkerXyz {
        #[arg(short, long)]
        input: Option<PathBuf>,
        #[arg(short, long)]
        output: Option<PathBuf>,
        /// Emit an editable JSON record instead of Tinker XYZ text.
        #[arg(long, conflicts_with = "from_json")]
        inspect: bool,
        /// Read an edited JSON record and write Tinker XYZ text.
        #[arg(long)]
        from_json: bool,
        #[arg(long, default_value_t = 64 * 1024 * 1024)]
        max_input_bytes: usize,
    },
    /// Preserve standard nonperiodic BIOGRF 200 atom and connectivity fields.
    Bgf {
        #[arg(short, long)]
        input: Option<PathBuf>,
        #[arg(short, long)]
        output: Option<PathBuf>,
        #[arg(long, conflicts_with = "from_json")]
        inspect: bool,
        #[arg(long, conflicts_with = "inspect")]
        from_json: bool,
        #[arg(long, default_value_t = 16 * 1024 * 1024)]
        max_input_bytes: usize,
    },
    /// Retain Molden geometry/vibration data; refuse electronic/trajectory sections.
    Molden {
        #[arg(short, long)]
        input: Option<PathBuf>,
        #[arg(short, long)]
        output: Option<PathBuf>,
        /// Emit an editable record as JSON.
        #[arg(long, conflicts_with = "from_json")]
        inspect: bool,
        /// Read edited record JSON and write Molden text.
        #[arg(long)]
        from_json: bool,
        #[arg(long, default_value_t = 64 * 1024 * 1024)]
        max_input_bytes: usize,
    },
    /// Read/write one DL-POLY CONFIG, retaining positions, velocities, forces and cell.
    DlpolyConfig {
        #[arg(short, long)]
        input: Option<PathBuf>,
        #[arg(short, long)]
        output: Option<PathBuf>,
        /// Emit the editable record as JSON.
        #[arg(long, conflicts_with = "from_json")]
        inspect: bool,
        /// Read an edited JSON record and write CONFIG text.
        #[arg(long)]
        from_json: bool,
        #[arg(long, default_value_t = 64 * 1024 * 1024)]
        max_input_bytes: usize,
    },
    /// Retain all explicit Cartesian GJF/COM Link1 jobs, or inspect them as JSON.
    GjfDocument {
        #[arg(short, long)]
        input: Option<PathBuf>,
        #[arg(short, long)]
        output: Option<PathBuf>,
        /// Emit ordered geometry/source ranges instead of exact source text.
        #[arg(long)]
        inspect: bool,
        #[arg(long, default_value_t = 64 * 1024 * 1024)]
        max_input_bytes: usize,
        /// Whole-document job limit, at most 128 (atom limit: 10000 total).
        #[arg(long, default_value_t = 128)]
        max_jobs: usize,
    },
    /// Emit a checked conversion report (MOL2, CJSON, or same-format CML input).
    ConvertWithReport {
        #[arg(long)]
        input_format: String,
        #[arg(long)]
        output_format: String,
        /// strict, allow_loss, or preserve_source.
        #[arg(long, default_value = "strict")]
        policy: String,
        #[arg(short, long)]
        input: Option<PathBuf>,
        /// Write the JSON report here; molecule output is only inside the report.
        #[arg(short, long)]
        output: Option<PathBuf>,
        #[arg(long, default_value_t = 16 * 1024 * 1024)]
        max_input_bytes: usize,
    },
    /// Convert common text formats; GJF/COM supports same-format source retention.
    Convert(hub_cli::ConvertCli),
    /// Compare the molecules of two files record by record (exit 1 if any differ).
    Diff(checked_cli::DiffArgs),
    /// Which molecules of a file a SMARTS rewrite gains and loses (exit 1 if any).
    SmartsDiff(smarts_rewrite_cli::SmartsDiffArgs),
    /// Per molecule: does a chiral SMARTS match all, some or none of its stereoisomers?
    StereoDetermination(smarts_stereo_cli::StereoDeterminationArgs),
    /// List the formats `convert` reads and writes (Open Babel IDs and aliases).
    Formats {
        /// Emit JSON instead of a table.
        #[arg(long)]
        json: bool,
    },
    /// Parse and validate a SMILES molecule without descriptor calculation.
    Parse {
        /// SMILES to parse.
        smiles: String,
    },
    /// Read an English systematic name (offline) and print it as JSON.
    ParseName {
        /// Name such as "(2R)-butan-2-ol".
        name: String,
    },
    /// Parse and re-serialize supported CXSMILES metadata as an auditable JSON record.
    Cxsmiles {
        /// CXSMILES to parse.
        cxsmiles: String,
    },
    /// Calculate a compact JSON descriptor record from a SMILES string.
    Descriptors {
        /// SMILES to analyze.
        smiles: String,
    },
    /// Calculate a fingerprint and emit its set-bit indices as JSON.
    Fingerprint {
        /// SMILES to analyze.
        smiles: String,
        /// Algorithm: ecfp4, ecfp6, maccs, rdkit_morgan, rdkit_pattern, rdkit_rdk, rdkit_torsion, or rdkit_atom_pair.
        #[arg(long, default_value = "ecfp4")]
        algorithm: String,
    },
    /// Compare two SMILES strings with fingerprint Tanimoto similarity.
    Similarity {
        /// First SMILES to analyze.
        smiles_a: String,
        /// Second SMILES to analyze.
        smiles_b: String,
        /// Algorithm: ecfp4, ecfp6, maccs, rdkit_morgan, rdkit_pattern, rdkit_rdk, rdkit_torsion, or rdkit_atom_pair.
        #[arg(long, default_value = "ecfp4")]
        algorithm: String,
    },
    /// Find all SMARTS substructure matches in a SMILES molecule.
    Substructure {
        /// Molecule SMILES to search.
        smiles: String,
        /// SMARTS query.
        smarts: String,
        /// Enforce atom and bond stereochemistry in the SMARTS query.
        #[arg(long)]
        use_chirality: bool,
        /// Use RDKit 2026.09.1-aligned aromaticity and ring-query models.
        #[arg(long)]
        rdkit_parity: bool,
        /// Add an `explanation`: which query conditions block a match, the
        /// target's values there and a matching alternative SMARTS.
        #[arg(long)]
        explain: bool,
        /// With --explain: most conditions dropped together (1-3).
        #[arg(long, default_value_t = 3)]
        max_relaxed_conditions: usize,
    },
    /// Standardize a SMILES molecule and emit an auditable JSON report.
    Standardize {
        /// SMILES to standardize.
        smiles: String,
        /// Keep only the largest connected fragment (Phase 1 fragment-selection profile).
        #[arg(long)]
        largest_fragment_only: bool,
    },
    /// Generate a complete single-molecule analysis report as JSON.
    Report {
        /// SMILES to analyze.
        smiles: String,
    },
    /// Normalize a reaction SMILES and report its mapped reaction center.
    Reaction {
        /// Reaction SMILES in `reactants>agents>products` form.
        reaction_smiles: String,
    },
    /// Match a reaction against a reaction SMARTS query.
    ReactionMatch {
        /// Reaction SMILES in `reactants>agents>products` form.
        reaction_smiles: String,
        /// Reaction SMARTS in `reactant>>product` form.
        query: String,
    },
    /// Check atom balance for a reaction and report element counts.
    ReactionBalance {
        /// Reaction SMILES in `reactants>agents>products` form.
        reaction_smiles: String,
    },
    /// Generate an inspectable reaction fingerprint.
    ReactionFingerprint {
        /// Reaction SMILES in `reactants>agents>products` form.
        reaction_smiles: String,
        /// Combination mode: xor (transformation) or or (composition).
        #[arg(long, default_value = "xor")]
        mode: String,
    },
    /// Compare two reactions with reaction-fingerprint Tanimoto similarity.
    ReactionSimilarity {
        /// First reaction SMILES.
        reaction_a: String,
        /// Second reaction SMILES.
        reaction_b: String,
    },
    /// Process one SMILES per line and retain per-record errors in JSON.
    BatchReport {
        /// Read line-delimited SMILES from this file instead of stdin.
        #[arg(short, long)]
        input: Option<PathBuf>,
        #[command(flatten)]
        limits: BatchLimits,
    },
    /// Process one SMILES per line and return lightweight descriptor records.
    BatchDescriptors {
        /// Read line-delimited SMILES from this file instead of stdin.
        #[arg(short, long)]
        input: Option<PathBuf>,
        #[command(flatten)]
        limits: BatchLimits,
    },
    /// Canonicalize one SMILES per line without calculating descriptors.
    BatchCanonicalize {
        /// Read line-delimited SMILES from this file instead of stdin.
        #[arg(short, long)]
        input: Option<PathBuf>,
        #[command(flatten)]
        limits: BatchLimits,
    },
    /// Process one SMILES per line and return fingerprint records.
    BatchFingerprints {
        /// Read line-delimited SMILES from this file instead of stdin.
        #[arg(short, long)]
        input: Option<PathBuf>,
        /// Algorithm: ecfp4, ecfp6, maccs, rdkit_morgan, rdkit_pattern, rdkit_rdk, rdkit_torsion, or rdkit_atom_pair.
        #[arg(long, default_value = "ecfp4")]
        algorithm: String,
        #[command(flatten)]
        limits: BatchLimits,
    },
    /// Process one SMILES per line with the auditable standardization pipeline.
    BatchStandardize {
        /// Read line-delimited SMILES from this file instead of stdin.
        #[arg(short, long)]
        input: Option<PathBuf>,
        /// Keep only the largest connected fragment (Phase 1 fragment-selection profile).
        #[arg(long)]
        largest_fragment_only: bool,
        #[command(flatten)]
        limits: BatchLimits,
    },
    /// Compare one tab-separated pair of SMILES per line.
    BatchSimilarity {
        /// Read tab-separated pairs from this file instead of stdin.
        #[arg(short, long)]
        input: Option<PathBuf>,
        /// Algorithm: ecfp4, ecfp6, maccs, rdkit_morgan, rdkit_pattern, rdkit_rdk, rdkit_torsion, or rdkit_atom_pair.
        #[arg(long, default_value = "ecfp4")]
        algorithm: String,
        #[command(flatten)]
        limits: BatchLimits,
    },
    /// Search one tab-separated SMILES/SMARTS pair per line.
    BatchSubstructure {
        /// Read tab-separated pairs from this file instead of stdin.
        #[arg(short, long)]
        input: Option<PathBuf>,
        /// Enforce atom and bond stereochemistry in each SMARTS query.
        #[arg(long)]
        use_chirality: bool,
        /// Use RDKit 2026.09.1-aligned aromaticity and ring-query models.
        #[arg(long)]
        rdkit_parity: bool,
        #[command(flatten)]
        limits: BatchLimits,
    },
    /// Process one reaction SMILES per line and retain per-record errors.
    BatchReactions {
        /// Read line-delimited reaction SMILES from this file instead of stdin.
        #[arg(short, long)]
        input: Option<PathBuf>,
        #[command(flatten)]
        limits: BatchLimits,
    },
}

fn convert_text(text: &str, input_format: &str, output_format: &str) -> Result<String, String> {
    let input = conversion_format::format_name(input_format)
        .ok_or_else(|| format!("unsupported input format: {input_format}"))?;
    let output = conversion_format::format_name(output_format)
        .ok_or_else(|| format!("unsupported output format: {output_format}"))?;

    if let Some(result) = conversion_format::source_format_conversion(text, &input, &output) {
        return result;
    }
    if input == "mol2" && output == "mol2" {
        let record = chematic_mol::parse_mol2_source_record_with_limits(
            text,
            &chematic_mol::Mol2ParseLimits {
                max_atoms: MAX_SMILES_ATOMS,
                ..Default::default()
            },
        )
        .map_err(|error| error.to_string())?;
        return Ok(chematic_mol::write_mol2_source_record(&record));
    }

    // A V3000-to-V3000 conversion is a file-format round trip, not merely a
    // topology conversion.  The generic path below intentionally discards
    // layout metadata because most output formats cannot represent it, but
    // doing that here rewrites every atom at (0, 0, 0) and silently loses
    // wedge/direction-derived stereochemistry on re-read.  Preserve the
    // parsed coordinates and V3000 metadata when the target can carry them.
    if input == "mol_v3000" && output == "mol_v3000" {
        let (mol, metadata, coords) =
            chematic_mol::parse_mol_v3000_with_coords(text).map_err(|e| e.to_string())?;
        if mol.atom_count() > MAX_SMILES_ATOMS {
            return Err(format!(
                "molecule exceeds maximum atom count ({MAX_SMILES_ATOMS})"
            ));
        }
        return Ok(chematic_mol::write_mol_v3000_with_stereo_report(&mol, &metadata, &coords).0);
    }
    let mol = match input.as_str() {
        "smiles" => chematic_smiles::parse(text).map_err(|e| e.to_string())?,
        "mol" => chematic_mol::parse_mol(text)
            .map(|(mol, _)| mol)
            .map_err(|e| e.to_string())?,
        "mol_v3000" => {
            let (mol, metadata) = chematic_mol::parse_mol_v3000(text).map_err(|e| e.to_string())?;
            if v3000_has_unmodeled_query_semantics(&mol, &metadata) {
                return Err(format!(
                    "unsupported V3000 query semantics for output format '{output}'; use mol_v3000 for opaque round-trip preservation"
                ));
            }
            mol
        }
        "mol2" => chematic_mol::parse_mol2(text)
            .map(|(mol, _)| mol)
            .map_err(|e| e.to_string())?,
        "cml" => chematic_mol::parse_cml(text)
            .map(|(mol, _)| mol)
            .map_err(|e| e.to_string())?,
        "cjson" => chematic_mol::parse_cjson_checked_with_limits(
            text,
            &chematic_mol::CjsonParseLimits {
                max_atoms: MAX_SMILES_ATOMS,
                ..Default::default()
            },
        )
        .map(|(mol, _)| mol)
        .map_err(|e| e.to_string())?,
        "moljson" => chematic_mol::parse_moljson(text).map_err(|e| e.to_string())?,
        "cdxml" => chematic_mol::parse_cdxml(text)
            .map(|(mol, _)| mol)
            .map_err(|e| e.to_string())?,
        _ => unreachable!(),
    };
    if mol.atom_count() > MAX_SMILES_ATOMS {
        return Err(format!(
            "molecule exceeds maximum atom count ({MAX_SMILES_ATOMS})"
        ));
    }
    Ok(match output.as_str() {
        // CTAB writers use Kekule bonds when aromatic bond type 4 would
        // discard an aromatic heteroatom's or charged carbon's hydrogen.
        // Recover the aromatic SMILES spelling after reading either CTAB;
        // leave the parsed graph unchanged for other output formats.
        "smiles" if matches!(input.as_str(), "mol" | "mol_v3000") => {
            chematic_smiles::canonical_smiles(&chematic_perception::apply_aromaticity(&mol))
        }
        "smiles" => chematic_smiles::canonical_smiles(&mol),
        "mol" => chematic_mol::write_mol(&mol, &chematic_mol::MolMetadata::default()),
        "mol_v3000" => {
            chematic_mol::write_mol_v3000(&mol, &chematic_mol::MolMetadata::default(), &[])
        }
        "mol2" => chematic_mol::write_mol2(&mol, &[]),
        "cml" => chematic_mol::write_cml(&mol, None),
        "cjson" => {
            return chematic_mol::write_cjson_checked(&mol, &[]).map_err(|error| error.to_string());
        }
        "moljson" => chematic_mol::write_moljson(&mol),
        "cdxml" => chematic_mol::write_cdxml(&mol, &[]),
        _ => unreachable!(),
    })
}

/// True when a V3000 record carries a query constraint outside chematic's
/// ordinary-molecule model.  The V3000 -> V3000 path retains those attributes
/// verbatim; conversion into an ordinary molecule format must instead refuse
/// so callers cannot mistake a weakened query for a concrete structure.
fn v3000_has_unmodeled_query_semantics(
    mol: &chematic_core::Molecule,
    metadata: &chematic_mol::MolMetadata,
) -> bool {
    use chematic_core::BondOrder;

    let query_bond = mol.bonds().any(|(_, bond)| {
        matches!(
            bond.order,
            BondOrder::QuerySingleOrDouble
                | BondOrder::QuerySingleOrAromatic
                | BondOrder::QueryDoubleOrAromatic
                | BondOrder::QueryAny
        )
    });
    let query_atom_attribute = metadata
        .v3000_atom_properties
        .iter()
        .any(|(_, properties)| {
            [
                "SUBST=",
                "RBCNT=",
                "UNSAT=",
                "RINGBONDCNT=",
                "ATTCHPT=",
                "RGROUPS=",
            ]
            .iter()
            .any(|key| properties.contains(key))
        });
    query_bond || query_atom_attribute
}

fn read_limited_input(path: Option<&PathBuf>, max_input_bytes: usize) -> Result<String, String> {
    let bytes = hub_cli::read_limited_bytes(path, max_input_bytes)?;
    String::from_utf8(bytes).map_err(|e| format!("batch input is not UTF-8: {e}"))
}

fn parse_cli_smiles(smiles: &str) -> Result<chematic_core::Molecule, String> {
    if smiles.len() > MAX_SMILES_INPUT_BYTES {
        return Err(format!(
            "SMILES exceeds maximum input size ({} > {MAX_SMILES_INPUT_BYTES} bytes)",
            smiles.len()
        ));
    }
    let mol = chematic_smiles::parse(smiles).map_err(|e| e.to_string())?;
    if mol.atom_count() > MAX_SMILES_ATOMS {
        return Err(format!(
            "SMILES exceeds maximum atom count ({MAX_SMILES_ATOMS})"
        ));
    }
    Ok(mol)
}

fn write_output(path: Option<&PathBuf>, text: &str) -> Result<(), String> {
    hub_cli::write_output_bytes(path, text.as_bytes())
}

fn descriptors_json(smiles: &str) -> Result<String, String> {
    let mol = parse_cli_smiles(smiles)?;
    Ok(serde_json::json!({
        "smiles": chematic_smiles::canonical_smiles(&mol),
        "formula": chematic_chem::calc_mol_formula(&mol),
        "heavy_atoms": chematic_chem::heavy_atom_count(&mol),
        "molecular_weight": chematic_chem::molecular_weight(&mol),
        "rdkit_molecular_weight": chematic_chem::rdkit_molecular_weight(&mol),
        "exact_mass": chematic_chem::exact_mass(&mol),
        "logp": chematic_chem::logp_crippen(&mol),
        "molar_refractivity": chematic_chem::molar_refractivity(&mol),
        "tpsa": chematic_chem::tpsa(&mol),
        "hbd": chematic_chem::hbd_count(&mol),
        "hba": chematic_chem::hba_count(&mol),
        "fsp3": chematic_chem::fsp3(&mol),
        "aromatic_ring_count": chematic_chem::aromatic_ring_count(&mol),
        "rotatable_bonds": chematic_chem::rotatable_bond_count(&mol),
    })
    .to_string())
}

fn parse_name_json(name: &str) -> Result<String, String> {
    let mol = chematic_chem::name_to_mol(name).map_err(|e| e.to_string())?;
    Ok(serde_json::json!({
        "input_name": name,
        "canonical_smiles": chematic_smiles::canonical_smiles(&mol),
        "formula": mol.total_formula(),
    })
    .to_string())
}

fn parse_json(smiles: &str) -> Result<String, String> {
    let mol = parse_cli_smiles(smiles)?;
    Ok(serde_json::json!({
        "input_smiles": smiles,
        "canonical_smiles": chematic_smiles::canonical_smiles(&mol),
        "formula": mol.total_formula(),
        "atoms": mol.atom_count(),
        "bonds": mol.bond_count(),
        "formal_charge": chematic_chem::formal_charge_sum(&mol),
    })
    .to_string())
}

fn cxsmiles_json(cxsmiles: &str) -> Result<String, String> {
    if cxsmiles.len() > MAX_SMILES_INPUT_BYTES {
        return Err(format!(
            "CXSMILES input exceeds {MAX_SMILES_INPUT_BYTES} byte limit ({} bytes)",
            cxsmiles.len()
        ));
    }
    let cx = chematic_smiles::parse_cxsmiles(cxsmiles).map_err(|e| e.to_string())?;
    if cx.mol.atom_count() > MAX_SMILES_ATOMS {
        return Err(format!(
            "molecule exceeds maximum atom count ({MAX_SMILES_ATOMS})"
        ));
    }

    let atom_maps = cx
        .mol
        .atoms()
        .map(|(_, atom)| atom.atom_map)
        .collect::<Vec<_>>();
    let marked_attachment_points = (0..cx.mol.atom_count())
        .filter_map(|index| {
            let atom = chematic_core::AtomIdx(index as u32);
            cx.marked_attachment_point(atom).map(|identifier| {
                serde_json::json!({
                    "atom_index": index,
                    "atom_map": cx.mol.atom(atom).atom_map,
                    "identifier": identifier,
                })
            })
        })
        .collect::<Vec<_>>();
    Ok(serde_json::json!({
        "input_cxsmiles": cxsmiles,
        "cxsmiles": chematic_smiles::write_cxsmiles(&cx),
        "atom_count": cx.mol.atom_count(),
        "bond_count": cx.mol.bond_count(),
        "atom_maps": atom_maps,
        "atom_labels": cx.atom_labels,
        "marked_attachment_points": marked_attachment_points,
    })
    .to_string())
}

fn fingerprint_json(smiles: &str, algorithm: &str) -> Result<String, String> {
    let mol = parse_cli_smiles(smiles)?;
    let algorithm = algorithm.to_ascii_lowercase();
    let fp = fingerprint_for(&mol, &algorithm)?;
    let bits: Vec<usize> = (0..2048).filter(|&bit| fp.get(bit)).collect();
    Ok(serde_json::json!({
        "algorithm": algorithm,
        "n_bits": 2048,
        "set_bits": bits,
        "popcount": bits.len(),
        "smiles": chematic_smiles::canonical_smiles(&mol),
    })
    .to_string())
}

fn fingerprint_for(
    mol: &chematic_core::Molecule,
    algorithm: &str,
) -> Result<chematic_fp::BitVec2048, String> {
    match algorithm.to_ascii_lowercase().as_str() {
        "ecfp4" => Ok(chematic_fp::ecfp4(mol)),
        "ecfp6" => Ok(chematic_fp::ecfp6(mol)),
        "maccs" => Ok(chematic_fp::maccs(mol)),
        "rdkit_morgan" => {
            chematic_fp::rdkit_morgan_ecfp4_bitvec(mol).map_err(|error| error.to_string())
        }
        "rdkit_pattern" => Ok(chematic_fp::rdkit_pattern_fp(mol)),
        "rdkit_rdk" => Ok(chematic_fp::rdkit_rdk_fp(mol)),
        "rdkit_torsion" => Ok(chematic_fp::rdkit_torsion_fp(mol)),
        "rdkit_atom_pair" => Ok(chematic_fp::rdkit_atom_pair_fp(mol)),
        other => Err(format!("unsupported fingerprint algorithm: {other}")),
    }
}

fn similarity_json(smiles_a: &str, smiles_b: &str, algorithm: &str) -> Result<String, String> {
    let mol_a = parse_cli_smiles(smiles_a)?;
    let mol_b = parse_cli_smiles(smiles_b)?;
    let algorithm = algorithm.to_ascii_lowercase();
    let fp_a = fingerprint_for(&mol_a, &algorithm)?;
    let fp_b = fingerprint_for(&mol_b, &algorithm)?;
    Ok(serde_json::json!({
        "algorithm": algorithm,
        "similarity": fp_a.tanimoto(&fp_b),
        "smiles_a": chematic_smiles::canonical_smiles(&mol_a),
        "smiles_b": chematic_smiles::canonical_smiles(&mol_b),
    })
    .to_string())
}

fn substructure_json(
    smiles: &str,
    smarts: &str,
    use_chirality: bool,
    rdkit_parity: bool,
) -> Result<String, String> {
    let (mol, stereo) =
        smarts_explain_cli::substructure_target(smiles, use_chirality, rdkit_parity)?;
    let query = chematic_smarts::parse_smarts(smarts).map_err(|e| e.to_string())?;
    let config = chematic_smarts::MatchConfig {
        use_chirality,
        ..Default::default()
    };
    let mut matches = if rdkit_parity {
        let parity_config = chematic_smarts::RdkitParityConfig {
            base: config,
            use_rdkit_parity_aromaticity: true,
            ring_count_model: chematic_smarts::RdkitRingCountModel::RelevantCycles,
            ..Default::default()
        };
        let (matches, budget_exhausted) =
            chematic_smarts::find_matches_rdkit_parity(&query, &mol, &parity_config)
                .map_err(|e| e.to_string())?;
        if budget_exhausted {
            return Err("RDKit-parity matcher visit budget exhausted".to_string());
        }
        matches
    } else {
        chematic_smarts::find_matches_with_config(&query, &mol, &config)
    };
    if let Some(stereo) = &stereo {
        // A slash-written bond is not always stereogenic (e.g. identical
        // substituents at an alkene end). The matcher checks marker parity;
        // RDKit's target perception additionally rejects such double bonds.
        let stereo_doubles: Vec<_> = query
            .bonds
            .iter()
            .filter(|bond| {
                bond.query
                    == chematic_smarts::BondQuery::Primitive(chematic_smarts::BondPrimitive::Double)
                    && [bond.atom1, bond.atom2].into_iter().all(|end| {
                        query.adj[end].iter().any(|&(edge, other)| {
                            other != bond.atom1
                                && other != bond.atom2
                                && matches!(
                                    query.bonds[edge].query,
                                    chematic_smarts::BondQuery::Primitive(
                                        chematic_smarts::BondPrimitive::Up
                                            | chematic_smarts::BondPrimitive::Down
                                    )
                                )
                        })
                    })
            })
            .collect();
        matches.retain(|mapping| {
            stereo_doubles.iter().all(|bond| {
                let left = mapping[&bond.atom1];
                let right = mapping[&bond.atom2];
                mol.bond_between(left, right)
                    .is_some_and(|(idx, _)| stereo.bond_stereo[idx.0 as usize] > 1)
            })
        });
    }
    let matches: Vec<Vec<usize>> = matches
        .iter()
        .map(|mapping| {
            let mut pairs: Vec<(usize, usize)> = mapping
                .iter()
                .map(|(query, atom)| (*query, atom.0 as usize))
                .collect();
            pairs.sort_unstable_by_key(|(query, _)| *query);
            pairs.into_iter().map(|(_, atom)| atom).collect()
        })
        .collect();
    Ok(serde_json::json!({
        "smiles": chematic_smiles::canonical_smiles(&mol),
        "smarts": smarts,
        "use_chirality": use_chirality,
        "rdkit_parity": rdkit_parity,
        "match_count": matches.len(),
        "matches": matches,
    })
    .to_string())
}

fn standardize_json(smiles: &str, largest_fragment_only: bool) -> Result<String, String> {
    let mol = parse_cli_smiles(smiles)?;
    let input_smiles = chematic_smiles::canonical_smiles(&mol);
    let options = chematic_chem::StandardizeOptions {
        largest_fragment_only,
        ..Default::default()
    };
    let (standardized, report) = chematic_chem::StandardizationPipeline::new(options).run(&mol);
    let output_smiles = chematic_smiles::canonical_smiles(&standardized);
    let status = match report.status {
        chematic_chem::PipelineStatus::Unchanged => "unchanged",
        chematic_chem::PipelineStatus::Modified => "modified",
        chematic_chem::PipelineStatus::CompletedWithWarnings => "completed_with_warnings",
    };
    let steps: Vec<_> = report
        .steps
        .iter()
        .map(|step| {
            serde_json::json!({
                "step": step.step.as_str(),
                "enabled": step.enabled,
                "changed": step.changed,
                "before": {
                    "atoms": step.before.atoms,
                    "bonds": step.before.bonds,
                    "hash": step.before.hash,
                },
                "after": {
                    "atoms": step.after.atoms,
                    "bonds": step.after.bonds,
                    "hash": step.after.hash,
                },
            })
        })
        .collect();
    let warnings: Vec<_> = report
        .warnings
        .iter()
        .map(|warning| {
            serde_json::json!({
                "code": warning.code,
                "message": warning.message,
            })
        })
        .collect();
    Ok(serde_json::json!({
        "input_smiles": input_smiles,
        "output_smiles": output_smiles,
        "changed": report.changed(),
        "status": status,
        "input": {
            "atoms": report.input.atoms,
            "bonds": report.input.bonds,
            "hash": report.input.hash,
        },
        "output": {
            "atoms": report.output.atoms,
            "bonds": report.output.bonds,
            "hash": report.output.hash,
        },
        "steps": steps,
        "warnings": warnings,
    })
    .to_string())
}

fn report_json(smiles: &str) -> Result<String, String> {
    let _ = parse_cli_smiles(smiles)?;
    let report = chematic_chem::molecule_report(smiles).map_err(|e| e.to_string())?;
    serde_json::to_string(&report).map_err(|e| format!("serialize report: {e}"))
}

fn reaction_json(reaction_smiles: &str) -> Result<String, String> {
    let reaction = chematic_rxn::parse_reaction(reaction_smiles).map_err(|e| e.to_string())?;
    let canonical_part = |molecules: &[chematic_core::Molecule]| {
        molecules
            .iter()
            .map(chematic_smiles::canonical_smiles)
            .collect::<Vec<_>>()
            .join(".")
    };
    let reactants = canonical_part(&reaction.reactants);
    let agents = canonical_part(&reaction.agents);
    let products = canonical_part(&reaction.products);
    let center = chematic_rxn::find_reaction_center(&reaction);
    let pairs = |pairs: &[(chematic_core::AtomIdx, chematic_core::AtomIdx)]| {
        pairs
            .iter()
            .map(|(left, right)| vec![left.0 as usize, right.0 as usize])
            .collect::<Vec<_>>()
    };
    Ok(serde_json::json!({
        "reaction_smiles": format!("{reactants}>{agents}>{products}"),
        "reactants": reaction.reactants.len(),
        "agents": reaction.agents.len(),
        "products": reaction.products.len(),
        "mapped": !center.changed_atoms.is_empty()
            || !center.broken_bonds.is_empty()
            || !center.formed_bonds.is_empty(),
        "reaction_center": {
            "changed_atoms": center.changed_atoms.iter().map(|idx| idx.0 as usize).collect::<Vec<_>>(),
            "broken_bonds": pairs(&center.broken_bonds),
            "formed_bonds": pairs(&center.formed_bonds),
        },
    })
    .to_string())
}

fn reaction_match_json(reaction_smiles: &str, query: &str) -> Result<String, String> {
    let reaction = chematic_rxn::parse_reaction(reaction_smiles).map_err(|e| e.to_string())?;
    let parsed_query = chematic_rxn::parse_reaction_query(query)
        .map_err(|e| format!("invalid reaction SMARTS: {e}"))?;
    let matched = chematic_rxn::has_reaction_substructure_match(&reaction, &parsed_query);
    Ok(serde_json::json!({
        "reaction_smiles": chematic_rxn::write_reaction(&reaction),
        "query": query,
        "matched": matched,
    })
    .to_string())
}

fn reaction_balance_json(reaction_smiles: &str) -> Result<String, String> {
    let reaction = chematic_rxn::parse_reaction(reaction_smiles).map_err(|e| e.to_string())?;
    let balance = chematic_rxn::balance_check(&reaction);
    Ok(serde_json::json!({
        "reaction_smiles": chematic_rxn::write_reaction(&reaction),
        "balanced": balance.balanced,
        "reactant_formula": balance.reactant_formula,
        "product_formula": balance.product_formula,
        "differences": balance.diff(),
    })
    .to_string())
}

fn reaction_fingerprint_json(reaction_smiles: &str, mode: &str) -> Result<String, String> {
    let reaction = chematic_rxn::parse_reaction(reaction_smiles).map_err(|e| e.to_string())?;
    let mode = mode.to_ascii_lowercase();
    let use_xor = match mode.as_str() {
        "xor" => true,
        "or" => false,
        _ => return Err(format!("unsupported reaction fingerprint mode: {mode}")),
    };
    let fingerprint =
        chematic_fp::reaction_fp_with_config(&reaction, &chematic_fp::ReactionFpConfig { use_xor });
    let set_bits = |fp: &chematic_fp::BitVec2048| -> Vec<usize> {
        (0..2048).filter(|&bit| fp.get(bit)).collect()
    };
    let reactant_bits = set_bits(&fingerprint.reactant_fp);
    let product_bits = set_bits(&fingerprint.product_fp);
    let formed_bits = set_bits(&fingerprint.formed_fp);
    let broken_bits = set_bits(&fingerprint.broken_fp);
    let combined_bits = set_bits(&fingerprint.combined_fp);
    Ok(serde_json::json!({
        "reaction_smiles": chematic_rxn::write_reaction(&reaction),
        "mode": mode,
        "n_bits": 2048,
        "reactant_popcount": reactant_bits.len(),
        "product_popcount": product_bits.len(),
        "formed_popcount": formed_bits.len(),
        "broken_popcount": broken_bits.len(),
        "popcount": combined_bits.len(),
        "formed_bits": formed_bits,
        "broken_bits": broken_bits,
        "set_bits": combined_bits,
    })
    .to_string())
}

fn reaction_similarity_json(reaction_a: &str, reaction_b: &str) -> Result<String, String> {
    let first = chematic_rxn::parse_reaction(reaction_a).map_err(|e| e.to_string())?;
    let second = chematic_rxn::parse_reaction(reaction_b).map_err(|e| e.to_string())?;
    Ok(serde_json::json!({
        "similarity": chematic_fp::tanimoto_reaction_fp(&first, &second),
        "reaction_a": chematic_rxn::write_reaction(&first),
        "reaction_b": chematic_rxn::write_reaction(&second),
        "fingerprint": "reaction_ecfp4_xor",
    })
    .to_string())
}

fn main() {
    if let Err(error) = dispatch::run(Cli::parse()) {
        eprintln!("chematic: {error}");
        std::process::exit(2);
    }
}

#[cfg(test)]
mod tests;
