use std::collections::BTreeMap;

use super::{MmcifCoordinateSet, MmcifStructureError};
use crate::mmcif::structure::contacts::{distance_between, validate_cutoff};

/// The closest atom pair for one ordered residue pair.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct MmcifChainContact {
    pub left_residue_index: usize,
    pub right_residue_index: usize,
    pub left_atom_index: usize,
    pub right_atom_index: usize,
    pub left_label_seq_id: Option<i64>,
    pub right_label_seq_id: Option<i64>,
    pub distance_angstrom: f64,
}

impl MmcifCoordinateSet<'_> {
    /// Compare two distinct chain instances within one coordinate set. All
    /// deposited alternative locations participate. Ties use source row order.
    pub fn chain_contacts(
        &self,
        left_chain: usize,
        right_chain: usize,
        cutoff_angstrom: f64,
    ) -> Result<Vec<MmcifChainContact>, MmcifStructureError> {
        validate_cutoff(cutoff_angstrom)?;
        if left_chain == right_chain {
            return Err(MmcifStructureError::SameChain);
        }
        let left = self
            .chains
            .get(left_chain)
            .ok_or(MmcifStructureError::ChainInstanceIndex(left_chain))?;
        let right = self
            .chains
            .get(right_chain)
            .ok_or(MmcifStructureError::ChainInstanceIndex(right_chain))?;
        let mut sorted: Vec<_> = right.atoms.iter().collect();
        sorted.sort_unstable_by(|a, b| a.coordinates[0].total_cmp(&b.coordinates[0]));
        let mut nearest: BTreeMap<(usize, usize), MmcifChainContact> = BTreeMap::new();
        for left in &left.atoms {
            let [x, _, _] = left.coordinates;
            let start = sorted.partition_point(|atom| x - atom.coordinates[0] > cutoff_angstrom);
            for right in &sorted[start..] {
                if right.coordinates[0] - x > cutoff_angstrom {
                    break;
                }
                if (left.coordinates[1] - right.coordinates[1]).abs() > cutoff_angstrom
                    || (left.coordinates[2] - right.coordinates[2]).abs() > cutoff_angstrom
                {
                    continue;
                }
                let distance = distance_between(left.coordinates, right.coordinates);
                if distance > cutoff_angstrom {
                    continue;
                }
                let left_residue = self.document.atom_to_residue[left.atom_index];
                let right_residue = self.document.atom_to_residue[right.atom_index];
                let pair =
                    nearest
                        .entry((left_residue, right_residue))
                        .or_insert(MmcifChainContact {
                            left_residue_index: left_residue,
                            right_residue_index: right_residue,
                            left_atom_index: left.atom_index,
                            right_atom_index: right.atom_index,
                            left_label_seq_id: self.document.residues[left_residue]
                                .identity
                                .label_seq_id,
                            right_label_seq_id: self.document.residues[right_residue]
                                .identity
                                .label_seq_id,
                            distance_angstrom: distance,
                        });
                if (distance, left.atom_index, right.atom_index)
                    < (
                        pair.distance_angstrom,
                        pair.left_atom_index,
                        pair.right_atom_index,
                    )
                {
                    pair.distance_angstrom = distance;
                    pair.left_atom_index = left.atom_index;
                    pair.right_atom_index = right.atom_index;
                }
            }
        }
        Ok(nearest.into_values().collect())
    }
}
