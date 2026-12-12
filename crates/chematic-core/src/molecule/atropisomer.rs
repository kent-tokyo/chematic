impl Molecule {
    /// The atropisomer (axial) configuration recorded on bond `idx`.
    pub fn atropisomer(&self, idx: BondIdx) -> Option<crate::bond::Atropisomer> {
        self.atropisomers.get(&idx.0).copied()
    }

    /// Every bond with an atropisomer configuration, in bond order.
    pub fn atropisomers(&self) -> Vec<(BondIdx, crate::bond::Atropisomer)> {
        let mut out: Vec<_> = self
            .atropisomers
            .iter()
            .map(|(&b, &atrop)| (BondIdx(b), atrop))
            .collect();
        out.sort_by_key(|(b, _)| b.0);
        out
    }

    /// Whether any bond carries an atropisomer configuration.
    pub fn has_atropisomers(&self) -> bool {
        !self.atropisomers.is_empty()
    }

    /// Record the atropisomer configuration of bond `idx`.
    pub fn set_atropisomer(&mut self, idx: BondIdx, atropisomer: crate::bond::Atropisomer) {
        self.invalidate_derived();
        self.atropisomers.insert(idx.0, atropisomer);
    }

    /// Remove the atropisomer configuration of bond `idx`.
    pub fn clear_atropisomer(&mut self, idx: BondIdx) {
        self.invalidate_derived();
        self.atropisomers.remove(&idx.0);
    }
}

impl Molecule {
    /// Bond `idx`'s atropisomer as RDKit stores it: `Some(true)` for
    /// `STEREOATROPCW`, `Some(false)` for `STEREOATROPCCW`, the sense taken
    /// from the lower-numbered other neighbour of each end.
    pub fn atropisomer_rdkit_clockwise(&self, idx: BondIdx) -> Option<bool> {
        let atrop = self.atropisomer(idx)?;
        let bond = self.bond_opt(idx)?;
        let [r0, r1] = atrop.references;
        if r0 == r1 {
            return None;
        }
        let adjacent =
            |end, reference| self.neighbors(end).any(|(n, b)| n == reference && b != idx);
        let ends = if adjacent(bond.atom1, r0) && adjacent(bond.atom2, r1) {
            [bond.atom1, bond.atom2]
        } else if adjacent(bond.atom2, r0) && adjacent(bond.atom1, r1) {
            [bond.atom2, bond.atom1]
        } else {
            return None;
        };
        let mut clockwise = atrop.clockwise;
        for (reference, end) in atrop.references.into_iter().zip(ends) {
            let lowest = self
                .neighbors(end)
                .filter(|&(_, b)| b != idx)
                .map(|(n, _)| n)
                .min_by_key(|n| n.0)?;
            if lowest != reference {
                clockwise = !clockwise;
            }
        }
        Some(clockwise)
    }
}

impl Molecule {
    /// Bond `key`'s atropisomer with each reference that `removed` drops
    /// moved to the other neighbour on its end (flipping the sense), so
    /// removing a hydrogen keeps the configuration. A reference with no
    /// surviving alternative stays, and the removal then drops the entry.
    fn reseated_atropisomer(
        &self,
        key: u32,
        removed: &dyn Fn(AtomIdx) -> bool,
    ) -> crate::bond::Atropisomer {
        let mut atrop = self.atropisomers[&key];
        let ends = [
            self.bonds[key as usize].atom1,
            self.bonds[key as usize].atom2,
        ];
        for slot in 0..2 {
            let reference = atrop.references[slot];
            if !removed(reference) {
                continue;
            }
            let replacement = ends
                .iter()
                .map(|&end| {
                    self.neighbors(end)
                        .filter(|&(_, b)| b.0 != key)
                        .map(|(n, _)| n)
                        .collect::<Vec<_>>()
                })
                .find(|others| others.contains(&reference))
                .and_then(|others| others.into_iter().find(|&n| n != reference && !removed(n)));
            if let Some(other) = replacement {
                atrop = atrop.with_reference_swapped(slot, other);
            }
        }
        atrop
    }

    /// [`Self::reseated_atropisomer`] for every bond, before atoms go.
    fn reseat_atropisomer_references(&mut self, removed: &dyn Fn(AtomIdx) -> bool) {
        let keys: Vec<u32> = self.atropisomers.keys().copied().collect();
        for key in keys {
            let atrop = self.reseated_atropisomer(key, removed);
            self.atropisomers.insert(key, atrop);
        }
    }
}

impl Molecule {
    /// [`Molecule::with_atom_removed`]'s copy of the atropisomers into the
    /// rebuilt molecule, references reseated off the removed atom.
    fn copy_atropisomers_after_removal(
        &self,
        builder: &mut MoleculeBuilder,
        removed: AtomIdx,
        remap: &[Option<AtomIdx>],
        bond_remap: &[Option<BondIdx>],
    ) {
        let map = |a: AtomIdx| remap.get(a.0 as usize).copied().flatten();
        for &old_bidx in self.atropisomers.keys() {
            let atrop = self.reseated_atropisomer(old_bidx, &|a| a == removed);
            if let (Some(Some(new_bidx)), Some(r0), Some(r1)) = (
                bond_remap.get(old_bidx as usize),
                map(atrop.references[0]),
                map(atrop.references[1]),
            ) {
                builder.set_atropisomer(
                    *new_bidx,
                    crate::bond::Atropisomer {
                        references: [r0, r1],
                        ..atrop
                    },
                );
            }
        }
    }
}

#[cfg(test)]
mod invalid_atropisomer_reference_tests {
    use super::*;
    use crate::bond::Atropisomer;

    #[test]
    fn rdkit_sense_requires_a_bond_and_one_reference_per_end() {
        let mut builder = MoleculeBuilder::new();
        for _ in 0..5 {
            builder.add_atom(Atom::new(Element::C));
        }
        for (a, b) in [(0, 1), (0, 2), (0, 3), (1, 4)] {
            builder
                .add_bond(AtomIdx(a), AtomIdx(b), BondOrder::Single)
                .unwrap();
        }
        let mut molecule = builder.build();
        let atrop = |a, b| Atropisomer {
            references: [AtomIdx(a), AtomIdx(b)],
            clockwise: true,
        };
        molecule.set_atropisomer(BondIdx(0), atrop(2, 4));
        assert!(molecule.atropisomer_rdkit_clockwise(BondIdx(0)).is_some());
        molecule.set_atropisomer(BondIdx(0), atrop(2, 3));
        assert_eq!(molecule.atropisomer_rdkit_clockwise(BondIdx(0)), None);
        molecule.set_atropisomer(BondIdx(99), atrop(2, 4));
        assert_eq!(molecule.atropisomer_rdkit_clockwise(BondIdx(99)), None);
    }
}
