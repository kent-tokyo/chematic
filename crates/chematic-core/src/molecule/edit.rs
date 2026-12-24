/// Old-to-new index tables returned by the metadata-preserving graph edits
/// ([`Molecule::retain_atoms`], [`Molecule::append_molecule`]).
///
/// `atoms[old]` / `bonds[old]` is the new index of a surviving old atom/bond,
/// or `None` when the edit removed it.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct EditIndexMap {
    pub atoms: Vec<Option<AtomIdx>>,
    pub bonds: Vec<Option<BondIdx>>,
}

impl EditIndexMap {
    /// Identity map for a graph of the given size.
    pub fn identity(atom_count: usize, bond_count: usize) -> Self {
        Self {
            atoms: (0..atom_count as u32).map(|i| Some(AtomIdx(i))).collect(),
            bonds: (0..bond_count as u32).map(|i| Some(BondIdx(i))).collect(),
        }
    }

    /// New index of old atom `old`, if it survived.
    pub fn atom(&self, old: AtomIdx) -> Option<AtomIdx> {
        self.atoms.get(old.0 as usize).copied().flatten()
    }

    /// New index of old bond `old`, if it survived.
    pub fn bond(&self, old: BondIdx) -> Option<BondIdx> {
        self.bonds.get(old.0 as usize).copied().flatten()
    }
}

impl Molecule {
    /// Copy keeping only the atoms in `atom_order` (in that order:
    /// `atom_order[new_index] = old_index`) and every bond whose two endpoints
    /// survive, except the bonds listed in `drop_bonds`.
    ///
    /// This is the single primitive behind permutation, multi-atom deletion,
    /// bond deletion and sub-graph extraction. Unlike RDKit's atom
    /// renumbering, it is lossless for everything that survives:
    ///
    /// - atom data, caller tags, R-group / generic labels and atom maps follow
    ///   their atom;
    /// - surviving bonds keep their relative order and their direction
    ///   markers, anchors, unspecified-stereo flags and SMILES ring-closure
    ///   keys;
    /// - enhanced stereo groups keep their surviving atom and bond members (a
    ///   group left with no member is dropped);
    /// - chiral neighbour frames are remapped; a frame entry whose neighbour
    ///   was removed is dropped, exactly as [`Molecule::with_atom_removed`]
    ///   does, and so is a direct neighbour whose connecting bond is in
    ///   `drop_bonds`.
    ///
    /// An identity call (all atoms in order, no dropped bond) returns a graph
    /// whose every observable field equals `self`. Derived caches start empty
    /// and no perception or sanitization runs. The call is failure-atomic:
    /// `self` is borrowed immutably, and an `Err` returns no partial result.
    pub fn retain_atoms(
        &self,
        atom_order: &[AtomIdx],
        drop_bonds: &[BondIdx],
    ) -> Result<(Molecule, EditIndexMap), RenumberError> {
        let n = self.atoms.len();
        let mut atom_map: Vec<Option<AtomIdx>> = vec![None; n];
        for (new, &old) in atom_order.iter().enumerate() {
            let slot = atom_map
                .get_mut(old.0 as usize)
                .ok_or(RenumberError::InvalidAtom(old))?;
            if slot.is_some() {
                return Err(RenumberError::DuplicateAtom(old));
            }
            *slot = Some(AtomIdx(new as u32));
        }
        let mut dropped = vec![false; self.bonds.len()];
        for &bond in drop_bonds {
            *dropped
                .get_mut(bond.0 as usize)
                .ok_or(RenumberError::InvalidMetadata {
                    field: "dropped bond",
                    index: bond.0,
                })? = true;
        }
        self.validate_renumber_bond_metadata()?;
        let mut bond_map: Vec<Option<BondIdx>> = vec![None; self.bonds.len()];
        let mut bonds = Vec::with_capacity(self.bonds.len());
        for (old, bond) in self.bonds.iter().enumerate() {
            if dropped[old] {
                continue;
            }
            let (Some(a1), Some(a2)) = (
                atom_map.get(bond.atom1.0 as usize).copied().flatten(),
                atom_map.get(bond.atom2.0 as usize).copied().flatten(),
            ) else {
                continue;
            };
            bond_map[old] = Some(BondIdx(bonds.len() as u32));
            bonds.push(BondEntry {
                atom1: a1,
                atom2: a2,
                order: bond.order,
            });
        }
        let map_atom = |old: u32| atom_map.get(old as usize).copied().flatten();
        let map_bond = |old: u32| bond_map.get(old as usize).copied().flatten();

        // Molecule::clone deliberately clears every derived perception cache.
        let mut out = self.clone();
        out.atoms = atom_order
            .iter()
            .map(|old| self.atoms[old.0 as usize].clone())
            .collect();
        out.atom_tags = if self.atom_tags.is_empty() {
            Vec::new()
        } else {
            atom_order
                .iter()
                .map(|old| self.atom_tags.get(old.0 as usize).copied().flatten())
                .collect()
        };
        out.adjacency = atom_order
            .iter()
            .map(|old| {
                self.adjacency[old.0 as usize]
                    .iter()
                    .filter_map(|(nb, b)| Some((map_atom(nb.0)?, map_bond(b.0)?)))
                    .collect()
            })
            .collect();
        out.bonds = bonds;
        out.r_groups = self
            .r_groups
            .iter()
            .filter_map(|(old, label)| Some((map_atom(*old)?.0, label.clone())))
            .collect();
        self.remap_retained_metadata(&mut out, &atom_map, &bond_map);
        Ok((
            out,
            EditIndexMap {
                atoms: atom_map,
                bonds: bond_map,
            },
        ))
    }

    /// Remap stereo groups, chiral frames and bond-keyed markers onto the
    /// atoms/bonds [`Self::retain_atoms`] kept.
    fn remap_retained_metadata(
        &self,
        out: &mut Molecule,
        atom_map: &[Option<AtomIdx>],
        bond_map: &[Option<BondIdx>],
    ) {
        let map_atom = |old: u32| atom_map.get(old as usize).copied().flatten();
        let map_bond = |old: u32| bond_map.get(old as usize).copied().flatten();
        out.stereo_groups = Vec::new();
        out.stereo_group_bonds = Vec::new();
        for (group, group_bonds) in self.stereo_groups.iter().zip(&self.stereo_group_bonds) {
            let atoms: Vec<AtomIdx> = group
                .atom_indices
                .iter()
                .filter_map(|a| map_atom(a.0))
                .collect();
            let group_bonds: Vec<BondIdx> =
                group_bonds.iter().filter_map(|b| map_bond(b.0)).collect();
            if atoms.is_empty() && group_bonds.is_empty() {
                continue;
            }
            out.stereo_groups.push(StereoGroup {
                kind: group.kind.clone(),
                atom_indices: atoms,
            });
            out.stereo_group_bonds.push(group_bonds);
        }
        out.stereo_neighbor_order = self
            .stereo_neighbor_order
            .iter()
            .filter_map(|(&center, frame)| {
                let new_center = map_atom(center)?;
                let frame = frame
                    .iter()
                    .filter_map(|&nb| {
                        if matches!(nb, STEREO_H_SENTINEL | STEREO_VACANT_SENTINEL) {
                            return Some(nb);
                        }
                        let new_nb = map_atom(nb)?;
                        // A direct neighbour stays only while its bond does.
                        // Allene frames also name non-adjacent atoms (the
                        // terminal atoms' ligands); those follow their atom.
                        let row = &self.adjacency[center as usize];
                        let was_bonded = row.iter().any(|(a, _)| a.0 == nb);
                        let still_bonded = row
                            .iter()
                            .any(|(a, b)| a.0 == nb && map_bond(b.0).is_some());
                        (!was_bonded || still_bonded).then_some(new_nb.0)
                    })
                    .collect();
                Some((new_center.0, frame))
            })
            .collect();
        out.bond_directions = self
            .bond_directions
            .iter()
            .filter_map(|(&b, &d)| Some((map_bond(b)?.0, d)))
            .collect();
        out.bond_direction_anchors = self
            .bond_direction_anchors
            .iter()
            .filter_map(|(&b, a)| Some((map_bond(b)?.0, map_atom(a.0)?)))
            .collect();
        out.unspecified_bond_stereo = self
            .unspecified_bond_stereo
            .iter()
            .filter_map(|&b| Some(map_bond(b)?.0))
            .collect();
        out.atropisomers = self
            .atropisomers
            .keys()
            .filter_map(|&b| {
                let atrop = &self.reseated_atropisomer(b, &|a| map_atom(a.0).is_none());
                let references = [
                    map_atom(atrop.references[0].0)?,
                    map_atom(atrop.references[1].0)?,
                ];
                let axis = self.bond(BondIdx(b));
                let connected = |end, reference| {
                    self.bond_between(end, reference)
                        .and_then(|(bond, _)| map_bond(bond.0))
                        .is_some()
                };
                let [r0, r1] = atrop.references;
                let originally_connected =
                    |end, reference| self.bond_between(end, reference).is_some();
                let was_valid = originally_connected(axis.atom1, r0)
                    && originally_connected(axis.atom2, r1)
                    || originally_connected(axis.atom1, r1) && originally_connected(axis.atom2, r0);
                let is_valid = connected(axis.atom1, r0) && connected(axis.atom2, r1)
                    || connected(axis.atom1, r1) && connected(axis.atom2, r0);
                if was_valid && !is_valid {
                    return None;
                }
                Some((
                    map_bond(b)?.0,
                    crate::bond::Atropisomer {
                        references,
                        ..*atrop
                    },
                ))
            })
            .collect();
        out.smiles_ring_closure_keys = self
            .smiles_ring_closure_keys
            .iter()
            .filter_map(|(&b, &key)| Some((map_bond(b)?.0, key)))
            .collect();
    }

    /// Disjoint union: `self`'s atoms and bonds keep their indices and
    /// `other`'s follow, shifted by `self.atom_count()` / `self.bond_count()`.
    ///
    /// All of `other`'s graph metadata (tags, wildcard labels, stereo groups,
    /// chiral frames, bond direction markers and unspecified-stereo flags) is
    /// shifted with it. `self`'s SMILES ring-closure keys are kept; `other`'s
    /// are not, because they describe the parse order of a different string
    /// and would make [`Molecule::rdkit_bond_order`] interleave the two
    /// inputs. Returns the map of `other`'s old indices to their new ones.
    pub fn append_molecule(&self, other: &Molecule) -> (Molecule, EditIndexMap) {
        let atom_offset = self.atoms.len() as u32;
        let bond_offset = self.bonds.len() as u32;
        let shift_atom = |a: AtomIdx| AtomIdx(a.0 + atom_offset);
        let shift_bond = |b: BondIdx| BondIdx(b.0 + bond_offset);
        let mut out = self.clone();
        out.atoms.extend(other.atoms.iter().cloned());
        if !self.atom_tags.is_empty() || !other.atom_tags.is_empty() {
            out.atom_tags.resize(self.atoms.len(), None);
            out.atom_tags
                .extend((0..other.atoms.len()).map(|i| other.atom_tags.get(i).copied().flatten()));
        }
        out.bonds.extend(other.bonds.iter().map(|b| BondEntry {
            atom1: shift_atom(b.atom1),
            atom2: shift_atom(b.atom2),
            order: b.order,
        }));
        out.adjacency.extend(other.adjacency.iter().map(|row| {
            row.iter()
                .map(|(a, b)| (shift_atom(*a), shift_bond(*b)))
                .collect()
        }));
        out.r_groups
            .extend(other.r_groups.iter().map(|(a, l)| (a + atom_offset, l.clone())));
        for (group, bonds) in other.stereo_groups.iter().zip(&other.stereo_group_bonds) {
            out.stereo_groups.push(StereoGroup {
                kind: group.kind.clone(),
                atom_indices: group.atom_indices.iter().map(|a| shift_atom(*a)).collect(),
            });
            out.stereo_group_bonds
                .push(bonds.iter().map(|b| shift_bond(*b)).collect());
        }
        out.stereo_neighbor_order
            .extend(other.stereo_neighbor_order.iter().map(|(c, frame)| {
                let frame = frame
                    .iter()
                    .map(|&nb| {
                        if matches!(nb, STEREO_H_SENTINEL | STEREO_VACANT_SENTINEL) {
                            nb
                        } else {
                            nb + atom_offset
                        }
                    })
                    .collect();
                (c + atom_offset, frame)
            }));
        out.bond_directions.extend(
            other
                .bond_directions
                .iter()
                .map(|(b, d)| (b + bond_offset, *d)),
        );
        out.bond_direction_anchors.extend(
            other
                .bond_direction_anchors
                .iter()
                .map(|(b, a)| (b + bond_offset, shift_atom(*a))),
        );
        out.unspecified_bond_stereo.extend(
            other
                .unspecified_bond_stereo
                .iter()
                .map(|b| b + bond_offset),
        );
        out.atropisomers
            .extend(other.atropisomers.iter().map(|(b, atrop)| {
                (
                    b + bond_offset,
                    crate::bond::Atropisomer {
                        references: atrop.references.map(shift_atom),
                        ..*atrop
                    },
                )
            }));
        let map = EditIndexMap {
            atoms: (0..other.atoms.len() as u32)
                .map(|i| Some(AtomIdx(i + atom_offset)))
                .collect(),
            bonds: (0..other.bonds.len() as u32)
                .map(|i| Some(BondIdx(i + bond_offset)))
                .collect(),
        };
        (out, map)
    }

    /// Copy with atom `idx`'s data replaced by `atom`, keeping its index, its
    /// bonds, its caller tag and all graph metadata.
    ///
    /// The chiral neighbour frame is kept when the replacement still carries
    /// a chirality tag and dropped otherwise. A wildcard label is dropped when
    /// the replacement is not a wildcard atom.
    pub fn with_atom_replaced(&self, idx: AtomIdx, atom: Atom) -> Result<Molecule, RenumberError> {
        if idx.0 as usize >= self.atoms.len() {
            return Err(RenumberError::InvalidAtom(idx));
        }
        let mut out = self.clone();
        if atom.chirality == crate::atom::Chirality::None {
            out.stereo_neighbor_order.remove(&idx.0);
        }
        if !atom.wildcard {
            out.r_groups.remove(&idx.0);
        }
        out.atoms[idx.0 as usize] = atom;
        Ok(out)
    }
}

#[cfg(test)]
mod dropped_atropisomer_reference_tests {
    use super::*;
    use crate::bond::Atropisomer;

    #[test]
    fn dropping_reference_bond_does_not_leave_stale_atropisomer() {
        let mut builder = MoleculeBuilder::new();
        for _ in 0..6 {
            builder.add_atom(Atom::new(Element::C));
        }
        for (a, b) in [(0, 1), (0, 2), (0, 3), (1, 4), (1, 5)] {
            builder
                .add_bond(AtomIdx(a), AtomIdx(b), BondOrder::Single)
                .unwrap();
        }
        builder.set_atropisomer(
            BondIdx(0),
            Atropisomer {
                references: [AtomIdx(2), AtomIdx(4)],
                clockwise: true,
            },
        );
        let original = builder.build();
        let order: Vec<_> = (0..6).map(AtomIdx).collect();
        let (edited, _) = original.retain_atoms(&order, &[BondIdx(1)]).unwrap();
        assert_eq!(edited.atropisomer(BondIdx(0)), None);
        assert!(original.atropisomer(BondIdx(0)).is_some());
        let (unchanged, _) = original.retain_atoms(&order, &[]).unwrap();
        assert_eq!(
            unchanged.atropisomer(BondIdx(0)),
            original.atropisomer(BondIdx(0))
        );
    }
}
