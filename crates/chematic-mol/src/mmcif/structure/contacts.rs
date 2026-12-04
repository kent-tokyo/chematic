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
        let mut y_min = f64::INFINITY;
        let mut y_max = f64::NEG_INFINITY;
        let mut z_min = f64::INFINITY;
        let mut z_max = f64::NEG_INFINITY;
        for &index in &selected {
            let atom = &atoms[index];
            y_min = y_min.min(atom.y);
            y_max = y_max.max(atom.y);
            z_min = z_min.min(atom.z);
            z_max = z_max.max(atom.z);
        }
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
                if y_min - atom.y > cutoff_angstrom
                    || atom.y - y_max > cutoff_angstrom
                    || z_min - atom.z > cutoff_angstrom
                    || atom.z - z_max > cutoff_angstrom
                {
                    continue;
                }
                let start = selected.partition_point(|&a| atom.x - atoms[a].x > cutoff_angstrom);
                for &ligand_index in &selected[start..] {
                    let ligand_atom = &atoms[ligand_index];
                    let dx = ligand_atom.x - atom.x;
                    if dx > cutoff_angstrom {
                        break;
                    }
                    if (ligand_atom.y - atom.y).abs() > cutoff_angstrom
                        || (ligand_atom.z - atom.z).abs() > cutoff_angstrom
                    {
                        continue;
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
