use super::{MmcifStructure, MmcifStructureError};

/// Closest deposited atom pair between the selection and another residue.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct MmcifResidueContact {
    pub residue_index: usize,
    pub ligand_atom_index: usize,
    pub neighbor_atom_index: usize,
    pub distance_angstrom: f64,
}

impl MmcifStructure {
    /// Return one nearest pair per residue within the inclusive cutoff, in
    /// source residue order. The query uses one conformer of the selected
    /// residue. Neighbor alternatives are considered individually. Indices
    /// identify the actual deposited rows, including their alternate IDs.
    pub fn residue_contacts(
        &self,
        residue_index: usize,
        alt_id: Option<&str>,
        cutoff_angstrom: f64,
    ) -> Result<Vec<MmcifResidueContact>, MmcifStructureError> {
        validate_cutoff(cutoff_angstrom)?;
        let (residue, alt_id) = self.selection(residue_index, alt_id)?;
        let atoms = &self.document.parsed.atoms;
        let mut selected: Vec<_> = self.selected_indices(residue, alt_id).collect();
        selected.sort_unstable_by(|&a, &b| atoms[a].x.total_cmp(&atoms[b].x));
        let mut contacts = Vec::new();
        for (neighbor_index, neighbor) in self.document.residues.iter().enumerate() {
            if neighbor_index == residue_index
                || neighbor.identity.model_num != residue.identity.model_num
            {
                continue;
            }
            let mut nearest = None::<MmcifResidueContact>;
            for &index in &neighbor.atom_indices {
                let atom = &atoms[index];
                let start = selected.partition_point(|&a| atom.x - atoms[a].x > cutoff_angstrom);
                for &ligand_index in &selected[start..] {
                    let ligand_atom = &atoms[ligand_index];
                    let dx = ligand_atom.x - atom.x;
                    if dx > cutoff_angstrom {
                        break;
                    }
                    let distance = distance_between(
                        [ligand_atom.x, ligand_atom.y, ligand_atom.z],
                        [atom.x, atom.y, atom.z],
                    );
                    if distance <= cutoff_angstrom
                        && nearest.is_none_or(|other| {
                            (distance, ligand_index, index)
                                < (
                                    other.distance_angstrom,
                                    other.ligand_atom_index,
                                    other.neighbor_atom_index,
                                )
                        })
                    {
                        nearest = Some(MmcifResidueContact {
                            residue_index: neighbor_index,
                            ligand_atom_index: ligand_index,
                            neighbor_atom_index: index,
                            distance_angstrom: distance,
                        });
                    }
                }
            }
            contacts.extend(nearest);
        }
        Ok(contacts)
    }
}

pub(super) fn validate_cutoff(cutoff: f64) -> Result<(), MmcifStructureError> {
    if !cutoff.is_finite() || cutoff <= 0.0 {
        return Err(MmcifStructureError::InvalidCutoff);
    }
    Ok(())
}

pub(super) fn distance_between(a: [f64; 3], b: [f64; 3]) -> f64 {
    (a[0] - b[0]).hypot(a[1] - b[1]).hypot(a[2] - b[2])
}
