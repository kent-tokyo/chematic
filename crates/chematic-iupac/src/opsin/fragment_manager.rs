//! `FragmentManager`: joining, copying and editing the managed fragments of a
//! [`Molecule`], and cloning parts of the parse tree with their fragments.

use std::collections::HashMap;

use super::Error;
use super::chem::{AtomId, BondId, FragId, Molecule, OutAtom};
use super::fragment_tools::count_primes;
use super::tree::NodeId;

type Result<T> = std::result::Result<T, Error>;

fn unregistered() -> Error {
    Error::new("Fragment not registered with this FragmentManager!")
}

impl Molecule {
    /// Move the atoms, bonds, out atoms and functional atoms of `from` to `to`.
    fn absorb(&mut self, from: FragId, to: FragId) {
        for atom in self.frag(from).atoms.clone() {
            self.add_to_fragment(atom, to);
        }
        let bonds = self.frag(from).bonds.clone();
        let out_atoms: Vec<OutAtom> = self.frag(from).out_atoms.clone();
        let functional = self.frag(from).functional_atoms.clone();
        let target = self.frag_mut(to);
        for bond in bonds {
            if !target.bonds.contains(&bond) {
                target.bonds.push(bond);
            }
        }
        target.out_atoms.extend(out_atoms);
        target.functional_atoms.extend(functional);
    }

    /// Merge the managed fragment `child` into `parent`.
    pub(crate) fn incorporate(&mut self, child: FragId, parent: FragId) -> Result<()> {
        let inter = self
            .frag(child)
            .inter_bonds
            .clone()
            .ok_or_else(unregistered)?;
        self.absorb(child, parent);
        for bond in inter {
            let b = self.bond(bond);
            let (from, to) = (self.atom(b.from).frag, self.atom(b.to).frag);
            if from == parent && to == parent {
                let target = self.frag_mut(parent);
                if !target.bonds.contains(&bond) {
                    target.bonds.push(bond);
                }
                if let Some(list) = target.inter_bonds.as_mut() {
                    list.retain(|&x| x != bond);
                }
            } else {
                self.add_inter_bond(bond);
            }
        }
        self.unmanage(child);
        Ok(())
    }

    /// Merge `child` into `parent` and bond the two atoms.
    pub(crate) fn incorporate_bonded(
        &mut self,
        child: FragId,
        from: AtomId,
        parent: FragId,
        to: AtomId,
        order: i32,
    ) -> Result<()> {
        if self.atom(from).frag != child {
            return Err(Error::new("fromAtom was not associated with childFrag!"));
        }
        if self.atom(to).frag != parent {
            return Err(Error::new("toAtom was not associated with parentFrag!"));
        }
        self.incorporate(child, parent)?;
        self.create_bond(from, to, order)?;
        Ok(())
    }

    fn unmanage(&mut self, frag: FragId) {
        self.frag_mut(frag).inter_bonds = None;
        self.managed.retain(|&f| f != frag);
    }

    pub(crate) fn remove_fragment(&mut self, frag: FragId) -> Result<()> {
        let inter = self
            .frag(frag)
            .inter_bonds
            .clone()
            .ok_or_else(unregistered)?;
        for bond in inter {
            let b = self.bond(bond);
            let (from, to) = (self.atom(b.from).frag, self.atom(b.to).frag);
            let other = if from == frag { to } else { from };
            if let Some(list) = self.frag_mut(other).inter_bonds.as_mut() {
                list.retain(|&x| x != bond);
            }
        }
        self.unmanage(frag);
        Ok(())
    }

    /// One fragment holding everything that is managed.
    pub(crate) fn unified_fragment(&mut self) -> FragId {
        let token = self.detached_token("", "");
        let unified = self.new_fragment(token);
        for frag in self.managed.clone() {
            let inter = self.frag(frag).inter_bonds.clone().unwrap_or_default();
            // The unified fragment does not take ownership of the atoms.
            let owners: Vec<_> = self
                .frag(frag)
                .atoms
                .iter()
                .map(|&a| (a, self.atom(a).frag))
                .collect();
            self.absorb(frag, unified);
            for (atom, owner) in owners {
                self.atom_mut(atom).frag = owner;
            }
            let target = self.frag_mut(unified);
            for bond in inter {
                if !target.bonds.contains(&bond) {
                    target.bonds.push(bond);
                }
            }
        }
        self.manage(unified);
        unified
    }

    /// The only atom of a SMILES, outside any managed fragment.
    pub(crate) fn heteroatom(&mut self, smiles: &str) -> Result<AtomId> {
        let token = self.detached_token("", "");
        let frag = self.build_unmanaged(smiles, token, "none")?;
        match self.frag(frag).atoms.as_slice() {
            [atom] => Ok(*atom),
            _ => Err(Error::new("Heteroatom smiles did not describe one atom")),
        }
    }

    pub(crate) fn replace_atom_with_smiles(&mut self, atom: AtomId, smiles: &str) -> Result<()> {
        let replacement = self.heteroatom(smiles)?;
        self.replace_atom(atom, replacement, false)
    }

    /// Give `atom` the element and charge of `replacement`.
    pub(crate) fn replace_atom(
        &mut self,
        atom: AtomId,
        replacement: AtomId,
        assign_locant: bool,
    ) -> Result<()> {
        let (element, charge, protons) = {
            let r = self.atom(replacement);
            (r.element, r.charge, r.protons)
        };
        if charge != 0 {
            let a = self.atom_mut(atom);
            if a.charge == 0 {
                a.charge += charge;
                a.protons += protons;
            } else if a.charge == charge {
                a.protons = protons;
            } else {
                return Err(Error::new(
                    "Charge conflict between replacement term and atom to be replaced",
                ));
            }
        }
        self.atom_mut(atom).element = element;
        self.remove_element_symbol_locants(atom);
        if assign_locant {
            let symbol = self.symbol(atom);
            let frag = self.atom(atom).frag;
            let mut locant = symbol.to_string();
            while self.atom_by_locant(frag, &locant).is_some() && locant.len() < 1000 {
                locant.push('\'');
            }
            self.add_locant(atom, locant);
        }
        Ok(())
    }

    /// Replace `atom` by another atom, keeping locants, bonds and stereo.
    pub(crate) fn replace_with_existing_atom(
        &mut self,
        atom: AtomId,
        replacement: AtomId,
    ) -> Result<()> {
        self.remove_element_symbol_locants(atom);
        for locant in self.atom(atom).locants().to_vec() {
            self.remove_locant(atom, &locant);
            self.add_locant(replacement, locant);
        }
        let swap = |refs: &mut [Option<AtomId>; 4]| {
            if let Some(r) = refs.iter_mut().find(|r| **r == Some(atom)) {
                *r = Some(replacement);
            }
        };
        for bond in self.atom(atom).bonds.clone() {
            let other = self.bond(bond).other(atom);
            if let Some(parity) = self.atom_mut(other).parity.as_mut() {
                swap(&mut parity.refs);
            }
            if self.bond(bond).has_cis_trans()
                && let Some(stereo) = self.bond_mut(bond).stereo.as_mut()
                && let Some(r) = stereo.refs.iter_mut().find(|r| **r == atom)
            {
                *r = replacement;
            }
            let order = self.bond(bond).order;
            self.create_bond(replacement, other, order)?;
        }
        self.remove_atom_and_bonds(atom);
        Ok(())
    }

    /// A managed copy of `original`, with `primes` added to its locants.
    pub(crate) fn copy_fragment(&mut self, original: FragId, primes: usize) -> Result<FragId> {
        let kind = self.frag_type(original).to_string();
        let subtype = self.frag_subtype(original).to_string();
        let token = self.detached_token(&kind, &subtype);
        let copy = self.new_fragment(token);
        let atoms = self.frag(original).atoms.clone();
        let mut new_of = HashMap::new();
        for &atom in &atoms {
            let mut locants = self.atom(atom).locants().to_vec();
            if primes != 0 {
                self.add_primes(original, &mut locants, primes)?;
            }
            let new = self.create_atom(self.atom(atom).element, copy)?;
            for locant in locants {
                self.add_locant(new, locant);
            }
            self.copy_atom_properties(atom, new);
            new_of.insert(atom, new);
        }
        let map = |id: AtomId| -> Result<AtomId> {
            if !id.is_real() {
                return Ok(id);
            }
            new_of
                .get(&id)
                .copied()
                .ok_or_else(|| Error::new("Reference to an atom outside the fragment"))
        };
        self.copy_atom_references(&atoms, &map)?;
        for out in self.frag(original).out_atoms.clone() {
            let locant = out.locant.map(|l| format!("{l}{}", "'".repeat(primes)));
            self.add_out_atom(copy, map(out.atom)?, out.valency, out.explicit);
            if let Some(added) = self.frag_mut(copy).out_atoms.last_mut() {
                added.locant = locant;
            }
        }
        for atom in self.frag(original).functional_atoms.clone() {
            let atom = map(atom)?;
            self.frag_mut(copy).functional_atoms.push(atom);
        }
        if let Some(atom) = self.frag(original).default_in_atom {
            self.frag_mut(copy).default_in_atom = Some(map(atom)?);
        }
        self.copy_bonds(original, &map)?;
        for atom in self.frag(original).indicated_hydrogen.clone() {
            let atom = map(atom)?;
            self.frag_mut(copy).indicated_hydrogen.push(atom);
        }
        self.manage(copy);
        Ok(copy)
    }
    /// Adds `primes` sets of primes to each locant.
    fn add_primes(&self, original: FragId, locants: &mut [String], primes: usize) -> Result<()> {
        for locant in locants {
            let current = count_primes(locant);
            let base = locant[..locant.len() - current].to_string();
            let mut highest = current;
            while highest < 1000
                && self
                    .atom_by_locant(original, &format!("{base}{}", "'".repeat(highest + 1)))
                    .is_some()
            {
                highest += 1;
            }
            let total = (highest + 1).saturating_mul(primes) + current;
            if total > 10_000 {
                return Err(Error::new("Too many primes"));
            }
            *locant = format!("{base}{}", "'".repeat(total));
        }
        Ok(())
    }
    fn copy_atom_properties(&mut self, atom: AtomId, new: AtomId) {
        let source = self.atom(atom).clone();
        let target = self.atom_mut(new);
        target.charge = source.charge;
        target.isotope = source.isotope;
        target.spare_valency = source.spare_valency;
        target.protons = source.protons;
        target.lambda = source.lambda;
        target.in_cycle = source.in_cycle;
        target.kind = source.kind;
        target.minimum_valency = source.minimum_valency;
        target.implicit_hydrogen_allowed = source.implicit_hydrogen_allowed;
        target.smiles_hydrogen_count = source.smiles_hydrogen_count;
        target.oxidation_number = source.oxidation_number;
        target.is_aldehyde = source.is_aldehyde;
        target.is_anomeric = source.is_anomeric;
        target.atom_class = source.atom_class;
        target.homology_group = source.homology_group;
    }
    fn copy_atom_references(
        &mut self,
        atoms: &[AtomId],
        map: &impl Fn(AtomId) -> Result<AtomId>,
    ) -> Result<()> {
        for &atom in atoms {
            let new = map(atom)?;
            if let Some(mut parity) = self.atom(atom).parity {
                for r in &mut parity.refs {
                    *r = r.map(map).transpose()?;
                }
                self.atom_mut(new).parity = Some(parity);
            }
            if let Some(group) = self.atom(atom).ambiguous_elements.clone() {
                let group = group.into_iter().map(map).collect::<Result<_>>()?;
                self.atom_mut(new).ambiguous_elements = Some(group);
            }
            if let Some(group) = self.atom(atom).position_variation.clone() {
                let group = group.into_iter().map(map).collect::<Result<_>>()?;
                self.atom_mut(new).position_variation = Some(group);
            }
        }
        Ok(())
    }
    fn copy_bonds(
        &mut self,
        original: FragId,
        map: &impl Fn(AtomId) -> Result<AtomId>,
    ) -> Result<()> {
        for bond in self.frag(original).bonds.clone() {
            let source = self.bond(bond).clone();
            let new: BondId = self.create_bond(map(source.from)?, map(source.to)?, source.order)?;
            self.bond_mut(new).slash = source.slash;
            if source.has_cis_trans()
                && let Some(mut stereo) = source.stereo
            {
                for r in &mut stereo.refs {
                    *r = map(*r)?;
                }
                self.bond_mut(new).stereo = Some(stereo);
            }
        }
        Ok(())
    }

    /// A deep copy of `element`, detached, with copies of the fragments of its
    /// groups and suffixes and of the bonds between them.
    pub(crate) fn clone_element(&mut self, element: NodeId, primes: usize) -> Result<NodeId> {
        let clone = self.tree.deep_copy(element);
        let originals = self.tree.descendants_named(element, "group");
        let clones = self.tree.descendants_named(clone, "group");
        let mut new_of: HashMap<FragId, FragId> = HashMap::new();
        let mut order = Vec::new();
        for (&original, &copy) in originals.iter().zip(&clones) {
            let frag = self.group_frag(original)?;
            let new = self.copy_fragment(frag, primes)?;
            new_of.insert(frag, new);
            order.push(frag);
            self.frag_mut(new).token = copy;
            self.group_frags.insert(copy, new);
            let mut suffixes = Vec::new();
            for suffix in self
                .suffix_frags
                .get(&original)
                .cloned()
                .unwrap_or_default()
            {
                suffixes.push(self.copy_fragment(suffix, 0)?);
            }
            self.suffix_frags.insert(copy, suffixes);
        }
        let mut bonds: Vec<BondId> = Vec::new();
        for frag in order {
            for &bond in self.frag(frag).inter_bonds.iter().flatten() {
                if !bonds.contains(&bond) {
                    bonds.push(bond);
                }
            }
        }
        for bond in bonds {
            let (from, to, order) = {
                let b = self.bond(bond);
                (b.from, b.to, b.order)
            };
            let counterpart = |mol: &Molecule, atom: AtomId| -> Result<AtomId> {
                let frag = mol.atom(atom).frag;
                let outside = || Error::new("A cloned element had a bond that left the clone");
                let new = *new_of.get(&frag).ok_or_else(outside)?;
                mol.frag(frag)
                    .atoms
                    .iter()
                    .position(|&a| a == atom)
                    .and_then(|at| mol.frag(new).atoms.get(at).copied())
                    .ok_or_else(outside)
            };
            let from = counterpart(self, from)?;
            let to = counterpart(self, to)?;
            self.create_bond(from, to, order)?;
        }
        Ok(clone)
    }

    pub(crate) fn group_frag(&self, group: NodeId) -> Result<FragId> {
        self.group_frags
            .get(&group)
            .copied()
            .ok_or_else(|| Error::new("Group without a fragment"))
    }
}
