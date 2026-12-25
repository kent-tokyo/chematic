//! What a word still offers to the rest of the name (`BuildResults`).

use super::super::Error;
use super::super::chem::{AtomId, FragId, Molecule, OutAtom};
use super::super::processor::nav::next_group;
use super::super::tree::NodeId;
use super::Result;

#[derive(Debug, Default, Clone)]
pub(crate) struct BuildResults {
    /// The fragment holding each out atom, and the atom's id in it.
    out_atoms: Vec<(FragId, u32)>,
    functional_atoms: Vec<(FragId, AtomId)>,
    fragments: Vec<FragId>,
}

fn gone() -> Error {
    Error::new("OutAtom no longer exists")
}

impl BuildResults {
    pub(crate) fn new(mol: &Molecule, element: NodeId) -> Result<Self> {
        let mut built = BuildResults::default();
        for group in mol.tree.descendants_named(element, "group") {
            let frag = mol.group_frag(group)?;
            built.fragments.push(frag);
            built
                .out_atoms
                .extend(mol.frag(frag).out_atoms.iter().map(|o| (frag, o.id)));
            let functional = &mol.frag(frag).functional_atoms;
            if functional.is_empty() {
                continue;
            }
            let in_root = mol
                .tree
                .parent(group)
                .is_some_and(|p| mol.tree.name(p) == "root");
            if in_root || next_group(&mol.tree, group).is_none() {
                built
                    .functional_atoms
                    .extend(functional.iter().map(|&a| (frag, a)));
            }
        }
        Ok(built)
    }

    pub(crate) fn fragments(&self) -> &[FragId] {
        &self.fragments
    }

    pub(crate) fn charge(&self, mol: &Molecule) -> i32 {
        self.fragments.iter().map(|&f| mol.charge(f)).sum()
    }

    pub(crate) fn fragment_count(&self) -> usize {
        self.fragments.len()
    }

    pub(crate) fn out_atom_count(&self) -> usize {
        self.out_atoms.len()
    }

    pub(crate) fn functional_atom_count(&self) -> usize {
        self.functional_atoms.len()
    }

    /// The fragment of the `i`th out atom and its index there.
    pub(crate) fn locate(&self, mol: &Molecule, i: usize) -> Result<(FragId, usize)> {
        let &(frag, id) = self.out_atoms.get(i).ok_or_else(gone)?;
        let find = |f: FragId| mol.frag(f).out_atoms.iter().position(|o| o.id == id);
        if mol.managed.contains(&frag)
            && let Some(at) = find(frag)
        {
            return Ok((frag, at));
        }
        // The fragment may since have been merged into another.
        for &other in &mol.managed {
            if let Some(at) = find(other) {
                return Ok((other, at));
            }
        }
        Err(gone())
    }

    pub(crate) fn out_atom(&self, mol: &Molecule, i: usize) -> Result<OutAtom> {
        let (frag, at) = self.locate(mol, i)?;
        Ok(mol.frag(frag).out_atoms[at].clone())
    }

    pub(crate) fn remove_out_atom(&mut self, mol: &mut Molecule, i: usize) -> Result<()> {
        let (frag, at) = self.locate(mol, i)?;
        mol.remove_out_atom(frag, at);
        self.out_atoms.remove(i);
        Ok(())
    }

    pub(crate) fn functional_atom(&self, i: usize) -> Result<AtomId> {
        self.functional_atoms
            .get(i)
            .map(|&(_, a)| a)
            .ok_or_else(|| Error::new("No functional atom left"))
    }

    pub(crate) fn remove_functional_atom(&mut self, mol: &mut Molecule, i: usize) -> Result<()> {
        let atom = self.functional_atom(i)?;
        let frag = mol.atom(atom).frag;
        let list = &mut mol.frag_mut(frag).functional_atoms;
        if let Some(at) = list.iter().position(|&a| a == atom) {
            list.remove(at);
        }
        self.functional_atoms.remove(i);
        Ok(())
    }

    pub(crate) fn merge(&mut self, other: BuildResults) {
        self.out_atoms.extend(other.out_atoms);
        self.functional_atoms.extend(other.functional_atoms);
        for frag in other.fragments {
            if !self.fragments.contains(&frag) {
                self.fragments.push(frag);
            }
        }
    }
}
