//! Self-contained coordinate documents for selections and environments,
//! written as mmCIF (both identifier namespaces) or checked PDB records.

mod connections;
mod write;

use std::collections::{BTreeMap, HashMap};

use super::{MmcifEnvironment, MmcifMacromolecule, MmcifSelection, MmcifStructureError};
use crate::{
    MmcifPdbError, MmcifPdbReport, MmcifResidue, MmcifResidueDocument, MmcifResult, PdbNamespace,
    write_mmcif_pdb_checked,
};

/// Information that an exported document does not carry from the source.
#[derive(Debug, Clone, PartialEq, Eq)]
#[non_exhaustive]
pub enum MmcifExportLoss {
    /// A deposited connection with an endpoint outside the export, or a
    /// partner that needs a crystallographic symmetry operation.
    CutConnection {
        id: String,
        kind: String,
        operation_ids: Vec<String>,
    },
    /// A deposited connection with more than two partners is not written.
    UnwrittenConnection { id: String },
    /// Only some rows of this source residue are exported.
    PartialResidue {
        residue_index: usize,
        operation_ids: Vec<String>,
    },
    /// An assembly copy of a chain was given new label and author chain IDs.
    RenamedChain {
        label_asym_id: String,
        operation_ids: Vec<String>,
        new_label_asym_id: String,
        new_auth_asym_id: Option<String>,
    },
    /// Coordinates are those of an assembly copy, not the deposited model.
    TransformedCoordinates { operation_ids: Vec<String> },
    /// Atom serial numbers were renumbered because a source row is exported
    /// more than once.
    RenumberedSerials,
    /// Entity, sequence, secondary-structure and assembly categories are not
    /// written.
    StructureMetadata,
    /// `_atom_site` columns that the reader kept only by name.
    UnhandledAtomSiteColumns(Vec<String>),
}

impl MmcifExportLoss {
    /// Stable code for reports.
    pub fn code(&self) -> &'static str {
        match self {
            Self::CutConnection { .. } => "cut_connection",
            Self::UnwrittenConnection { .. } => "unwritten_connection",
            Self::PartialResidue { .. } => "partial_residue",
            Self::RenamedChain { .. } => "renamed_chain",
            Self::TransformedCoordinates { .. } => "transformed_coordinates",
            Self::RenumberedSerials => "renumbered_serials",
            Self::StructureMetadata => "structure_metadata",
            Self::UnhandledAtomSiteColumns(_) => "unhandled_atom_site_columns",
        }
    }
}

/// A connection whose partners are both in the export, by output atom row.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct MmcifExportConnection {
    pub id: String,
    pub kind: String,
    pub atom_indices: [usize; 2],
}

/// A residue document holding only the exported rows, plus provenance.
#[derive(Debug, Clone, PartialEq)]
pub struct MmcifExport {
    /// Output rows with copy coordinates and (for copies) renamed chains.
    pub document: MmcifResidueDocument,
    /// Source atom row of each output row.
    pub source_atom_indices: Vec<usize>,
    /// Assembly operations of each output row (empty for deposited rows).
    pub operation_ids: Vec<Vec<String>>,
    pub connections: Vec<MmcifExportConnection>,
    pub losses: Vec<MmcifExportLoss>,
}

impl MmcifExport {
    /// mmCIF text with complete label and author identifiers, cell and
    /// space group, and `_struct_conn` rows for the kept connections.
    pub fn to_mmcif(&self, data_block_name: &str) -> String {
        write::mmcif(self, data_block_name)
    }

    /// Fixed-width PDB records via [`write_mmcif_pdb_checked`]: identifiers
    /// that PDB cannot hold are refused, never truncated. PDB records always
    /// lose namespace detail, so `allow_metadata_loss` must be true.
    pub fn to_pdb(
        &self,
        namespace: PdbNamespace,
        allow_metadata_loss: bool,
    ) -> Result<MmcifPdbReport, MmcifPdbError> {
        write_mmcif_pdb_checked(&self.document, namespace, allow_metadata_loss)
    }

    /// Stable loss codes, deduplicated, in first-seen order.
    pub fn loss_codes(&self) -> Vec<&'static str> {
        let mut codes = Vec::new();
        for loss in &self.losses {
            if !codes.contains(&loss.code()) {
                codes.push(loss.code());
            }
        }
        codes
    }
}

/// One output row: source row, copy index and coordinates.
struct Row {
    atom_index: usize,
    copy: usize,
    coordinates: [f64; 3],
}

struct Copy {
    operation_ids: Vec<String>,
    /// New (label, author) chain names by source label chain.
    renamed: bool,
}

impl MmcifMacromolecule {
    /// Export the selected rows with their deposited coordinates. Rows may
    /// span several models.
    pub fn export_selection(
        &self,
        selection: &MmcifSelection,
    ) -> Result<MmcifExport, MmcifStructureError> {
        self.check_selection(selection)?;
        if selection.is_empty() {
            return Err(MmcifStructureError::EmptySelection);
        }
        let atoms = &self.structure.document().parsed.atoms;
        let rows = selection
            .atom_indices()
            .iter()
            .map(|&atom_index| Row {
                atom_index,
                copy: 0,
                coordinates: crate::mmcif::structure::polymer::selection::xyz(&atoms[atom_index]),
            })
            .collect();
        let copies = vec![Copy {
            operation_ids: Vec::new(),
            renamed: false,
        }];
        self.export_rows(rows, copies)
    }

    /// Export one environment. When it holds several assembly copies of
    /// one or more chains, each copy made by a non-empty operation list gets
    /// chain IDs suffixed with `-` and its operation IDs (for example `A-2`).
    pub fn export_environment(
        &self,
        environment: &MmcifEnvironment,
    ) -> Result<MmcifExport, MmcifStructureError> {
        if environment.atoms.is_empty() {
            return Err(MmcifStructureError::EmptySelection);
        }
        let atom_count = self.structure.document().parsed.atoms.len();
        if let Some(atom) = environment
            .atoms
            .iter()
            .find(|a| a.atom_index >= atom_count)
        {
            return Err(MmcifStructureError::AtomIndex(atom.atom_index));
        }
        let mut paths: Vec<&[String]> = Vec::new();
        for instance in &environment.instances {
            if !paths.contains(&instance.operation_ids.as_slice()) {
                paths.push(&instance.operation_ids);
            }
        }
        let rename = paths.len() > 1;
        let copies = paths
            .iter()
            .map(|path| Copy {
                operation_ids: path.to_vec(),
                renamed: rename && !path.is_empty(),
            })
            .collect();
        let rows = environment
            .atoms
            .iter()
            .map(|atom| {
                let path = &environment.instances[atom.instance].operation_ids;
                Row {
                    atom_index: atom.atom_index,
                    copy: paths.iter().position(|p| p == path).unwrap_or(0),
                    coordinates: atom.coordinates,
                }
            })
            .collect();
        self.export_rows(rows, copies)
    }

    fn export_rows(
        &self,
        rows: Vec<Row>,
        copies: Vec<Copy>,
    ) -> Result<MmcifExport, MmcifStructureError> {
        let source = self.structure.document();
        let renumber = {
            let mut seen = std::collections::HashSet::new();
            !rows.iter().all(|row| seen.insert(row.atom_index))
        };
        let mut document = MmcifResidueDocument {
            parsed: MmcifResult {
                atoms: Vec::with_capacity(rows.len()),
                cell: source.parsed.cell.clone(),
                space_group: source.parsed.space_group.clone(),
                unhandled_columns: source.parsed.unhandled_columns.clone(),
            },
            residues: Vec::new(),
            atom_ids: Vec::with_capacity(rows.len()),
            atom_to_residue: Vec::with_capacity(rows.len()),
        };
        let mut residue_map: HashMap<(usize, usize), usize> = HashMap::new();
        let mut losses = Vec::new();
        let mut renamed: BTreeMap<(usize, String), (String, Option<String>)> = BTreeMap::new();
        for (output, row) in rows.iter().enumerate() {
            let residue_index = source.atom_to_residue[row.atom_index];
            let copy = &copies[row.copy];
            let next = document.residues.len();
            let target = *residue_map.entry((row.copy, residue_index)).or_insert(next);
            if target == next {
                let mut residue = MmcifResidue {
                    identity: source.residues[residue_index].identity.clone(),
                    atom_indices: Vec::new(),
                };
                if copy.renamed {
                    rename_chain(&mut residue, copy, row.copy, &mut renamed);
                }
                document.residues.push(residue);
            }
            document.residues[target].atom_indices.push(output);
            document.atom_to_residue.push(target);
            document
                .atom_ids
                .push(source.atom_ids[row.atom_index].clone());
            let mut record = source.parsed.atoms[row.atom_index].clone();
            [record.x, record.y, record.z] = row.coordinates;
            let identity = &document.residues[target].identity;
            if let Some(chain) = identity
                .auth_asym_id
                .as_ref()
                .or(identity.label_asym_id.as_ref())
            {
                record.chain_id.clone_from(chain);
            }
            if renumber {
                record.serial = i64::try_from(output + 1).unwrap_or(i64::MAX);
            }
            document.parsed.atoms.push(record);
        }
        self.residue_losses(&document, &rows, &residue_map, &copies, &mut losses);
        for ((copy, label), (new_label, new_auth)) in renamed {
            losses.push(MmcifExportLoss::RenamedChain {
                label_asym_id: label,
                operation_ids: copies[copy].operation_ids.clone(),
                new_label_asym_id: new_label,
                new_auth_asym_id: new_auth,
            });
        }
        for copy in &copies {
            if !copy.operation_ids.is_empty() {
                losses.push(MmcifExportLoss::TransformedCoordinates {
                    operation_ids: copy.operation_ids.clone(),
                });
            }
        }
        if renumber {
            losses.push(MmcifExportLoss::RenumberedSerials);
        }
        let connections = connections::resolve(self, &rows, &copies, &mut losses)?;
        losses.push(MmcifExportLoss::StructureMetadata);
        if !source.parsed.unhandled_columns.is_empty() {
            losses.push(MmcifExportLoss::UnhandledAtomSiteColumns(
                source.parsed.unhandled_columns.clone(),
            ));
        }
        Ok(MmcifExport {
            document,
            source_atom_indices: rows.iter().map(|row| row.atom_index).collect(),
            operation_ids: rows
                .iter()
                .map(|row| copies[row.copy].operation_ids.clone())
                .collect(),
            connections,
            losses,
        })
    }

    fn residue_losses(
        &self,
        document: &MmcifResidueDocument,
        rows: &[Row],
        residue_map: &HashMap<(usize, usize), usize>,
        copies: &[Copy],
        losses: &mut Vec<MmcifExportLoss>,
    ) {
        let source = self.structure.document();
        let mut partial: Vec<(usize, usize)> = residue_map
            .iter()
            .filter(|&(&(_, residue), &target)| {
                document.residues[target].atom_indices.len()
                    < source.residues[residue].atom_indices.len()
            })
            .map(|(&(_, residue), &target)| (target, residue))
            .collect();
        partial.sort_unstable();
        for (target, residue) in partial {
            let copy = rows[document.residues[target].atom_indices[0]].copy;
            losses.push(MmcifExportLoss::PartialResidue {
                residue_index: residue,
                operation_ids: copies[copy].operation_ids.clone(),
            });
        }
    }
}

fn rename_chain(
    residue: &mut MmcifResidue,
    copy: &Copy,
    copy_index: usize,
    renamed: &mut BTreeMap<(usize, String), (String, Option<String>)>,
) {
    let suffix = format!("-{}", copy.operation_ids.join("-"));
    let identity = &mut residue.identity;
    let label = identity.label_asym_id.clone().unwrap_or_default();
    let new_label = format!("{label}{suffix}");
    let new_auth = identity
        .auth_asym_id
        .as_ref()
        .map(|chain| format!("{chain}{suffix}"));
    identity.label_asym_id = Some(new_label.clone());
    identity.auth_asym_id.clone_from(&new_auth);
    renamed
        .entry((copy_index, label))
        .or_insert((new_label, new_auth));
}
