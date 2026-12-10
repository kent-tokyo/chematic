//! One observed CCD ligand written as an SDF record with deposited
//! coordinates and provenance properties.

use std::collections::HashMap;

use chematic_core::{AtomIdx, Coords3D, Molecule, Point3};

use super::{MmcifStructure, MmcifStructureError};
use crate::{CcdComponent, MolMetadata, write_sdf_record_with_conformer_checked};

/// An SDF record for an observed ligand and how its atoms map back.
#[derive(Clone)]
pub struct MmcifLigandSdf {
    /// One V2000 record ending with `$$$$`.
    pub sdf: String,
    /// The written graph: the CCD graph without unobserved hydrogens.
    pub molecule: Molecule,
    /// Deposited coordinates in written atom order.
    pub coordinates: Vec<[f64; 3]>,
    /// Source atom_site row of each written atom.
    pub source_atom_indices: Vec<usize>,
    /// CCD atom ID of each written atom.
    pub ccd_atom_ids: Vec<String>,
    /// CCD hydrogens without an observed position (not written).
    pub omitted_hydrogen_ids: Vec<String>,
    pub stereo_lost: bool,
    /// Deposited covalent links to atoms outside the ligand (not written).
    pub covalent_connection_ids: Vec<String>,
}

impl MmcifStructure {
    /// Write the selected residue as an SDF record using its CCD graph and
    /// observed coordinates (see [`Self::extract_ligand`]). Unobserved
    /// hydrogens are left out; an unobserved heavy atom is refused, because
    /// it has no coordinates to write. SD properties record the residue
    /// identifiers, alternate location and source atom rows.
    pub fn ligand_sdf(
        &self,
        residue_index: usize,
        component: &CcdComponent,
        alt_id: Option<&str>,
        allow_stereo_loss: bool,
    ) -> Result<MmcifLigandSdf, MmcifStructureError> {
        let ligand = self.extract_ligand(residue_index, component, alt_id, allow_stereo_loss)?;
        if !ligand.missing_heavy_atom_ids.is_empty() {
            return Err(MmcifStructureError::UnobservedHeavyAtoms(
                ligand.missing_heavy_atom_ids,
            ));
        }
        let mut keep = Vec::new();
        let mut omitted_hydrogen_ids = Vec::new();
        let mut observed = Vec::new();
        for (index, observation) in ligand.observations.iter().enumerate() {
            match observation {
                Some(row) => {
                    keep.push(AtomIdx(
                        u32::try_from(index).expect("CCD atom count fits u32"),
                    ));
                    observed.push(*row);
                }
                None => omitted_hydrogen_ids.push(component.atoms[index].atom_id.clone()),
            }
        }
        let (mut molecule, _) = ligand
            .molecule
            .retain_atoms(&keep, &[])
            .map_err(|error| MmcifStructureError::Output(error.to_string()))?;
        restore_hydrogen_counts(&ligand.molecule, &keep, &mut molecule);
        let coordinates: Vec<[f64; 3]> = observed.iter().map(|row| row.coordinates).collect();
        let conformer = Coords3D {
            points: coordinates
                .iter()
                .map(|&[x, y, z]| Point3::new(x, y, z))
                .collect(),
        };
        let identity = &self.document.residues[residue_index].identity;
        let ccd_atom_ids: Vec<String> = keep
            .iter()
            .map(|atom| component.atoms[atom.0 as usize].atom_id.clone())
            .collect();
        let source_atom_indices: Vec<usize> = observed.iter().map(|row| row.atom_index).collect();
        let mut properties = HashMap::new();
        for (key, value) in [
            ("mmcif_component", Some(component.component_id.clone())),
            ("mmcif_label_asym_id", identity.label_asym_id.clone()),
            ("mmcif_auth_asym_id", identity.auth_asym_id.clone()),
            ("mmcif_auth_seq_id", identity.auth_seq_id.clone()),
            ("mmcif_model_num", Some(identity.model_num.to_string())),
            ("mmcif_alt_id", ligand.alternate_location.clone()),
            ("mmcif_atom_rows", Some(join(&source_atom_indices))),
            ("ccd_atom_ids", Some(ccd_atom_ids.join(" "))),
        ] {
            if let Some(value) = value {
                properties.insert(key.to_owned(), value);
            }
        }
        let metadata = MolMetadata {
            name: [
                Some(component.component_id.as_str()),
                identity.auth_asym_id.as_deref(),
                identity.auth_seq_id.as_deref(),
            ]
            .into_iter()
            .flatten()
            .collect::<Vec<_>>()
            .join("_"),
            ..MolMetadata::default()
        };
        let sdf =
            write_sdf_record_with_conformer_checked(&molecule, &metadata, &conformer, &properties)
                .map_err(|error| MmcifStructureError::Output(error.to_string()))?;
        Ok(MmcifLigandSdf {
            sdf,
            molecule,
            coordinates,
            source_atom_indices,
            ccd_atom_ids,
            omitted_hydrogen_ids,
            stereo_lost: ligand.stereo_lost,
            covalent_connection_ids: ligand.covalent_connection_ids,
        })
    }
}

fn join(values: &[usize]) -> String {
    values
        .iter()
        .map(usize::to_string)
        .collect::<Vec<_>>()
        .join(" ")
}

/// Dropped hydrogen atoms become implicit (organic subset) or explicit
/// counts on their heavy neighbor, as `chematic_chem::remove_hydrogens` does.
fn restore_hydrogen_counts(full: &Molecule, keep: &[AtomIdx], kept: &mut Molecule) {
    let retained: std::collections::HashSet<AtomIdx> = keep.iter().copied().collect();
    for (new, &old) in keep.iter().enumerate() {
        let removed = full
            .neighbors(old)
            .filter(|(neighbor, _)| !retained.contains(neighbor))
            .count();
        if removed == 0 {
            continue;
        }
        let new = AtomIdx(u32::try_from(new).expect("atom count fits u32"));
        let atom = full.atom(old);
        let count = if atom.element.is_organic_subset() {
            None
        } else {
            let removed = u8::try_from(removed).unwrap_or(u8::MAX);
            Some(atom.hydrogen_count.unwrap_or(0).saturating_add(removed))
        };
        kept.set_hydrogen_count(new, count);
    }
}
