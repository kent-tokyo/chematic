//! Substitutive operations: one hydrogen of the parent gives way to the
//! substituent.

use super::super::Error;
use super::super::build_state::BuildState;
use super::super::chem::{AtomId, FragId};
use super::super::fragment_tools::is_chalcogen;
use super::super::tree::NodeId;
use super::{Result, missing};

const OXYGEN: u8 = 8;

impl BuildState {
    pub(crate) fn substitutable_hydrogen_count(&self, atom: AtomId) -> i32 {
        let a = self.mol.atom(atom);
        if !a.implicit_hydrogen_allowed {
            return 0;
        }
        let used = self.mol.incoming_valency(atom) + a.out_valency;
        (self.mol.valency(atom, true) - used).max(0)
    }

    fn sub_type(&self, group: NodeId) -> Option<&str> {
        self.mol.tree.attr(group, "subType")
    }

    fn is_alkane_like(&self, frag: FragId) -> bool {
        matches!(self.mol.frag_subtype(frag), "alkaneStem" | "heteroStem")
    }

    /// Merge several out atoms on one atom into one of the total valency.
    fn combine_out_atoms(&mut self, frag: FragId, group: NodeId) -> Result<()> {
        let count = self.mol.frag(frag).out_atoms.len();
        if count <= 1
            || self.sub_type(group) == Some("epoxylike")
            || matches!(
                self.mol.tree.value(group).as_str(),
                "oxy" | "thio" | "seleno" | "telluro" // always bivalent
            )
        {
            return Ok(());
        }
        let first = self.mol.frag(frag).out_atoms[0].atom;
        let mut valency = 0;
        for i in (0..count).rev() {
            let out = &self.mol.frag(frag).out_atoms[i];
            if out.atom != first {
                return Err(Error::new(format!(
                    "Substitutive bond formation failure: Fragment expected to have one OutAtom but had: {count}"
                )));
            }
            valency += out.valency;
            self.mol.remove_out_atom(frag, i);
        }
        self.mol.add_out_atom(frag, first, valency, true);
        Ok(())
    }

    pub(crate) fn locanted_substitution(&mut self, element: NodeId) -> Result<()> {
        let group = self.attaching_group(element)?;
        if self.resolved(group) {
            return Ok(());
        }
        let frag = self.mol.group_frag(group)?;
        let Some(locant) = self.mol.tree.attr(element, "locant").map(str::to_string) else {
            return Ok(());
        };
        if self.mol.frag(frag).out_atoms.is_empty() {
            return Ok(());
        }
        self.combine_out_atoms(frag, group)?;
        if self.has_attr(element, "multiplier") {
            return self.multiply_out_and_substitute(element);
        }
        let mut target = self.substitution_target(element, &locant)?.ok_or_else(|| {
            Error::new(format!(
                "Cannot find in scope fragment with atom with locant {locant}."
            ))
        })?;
        let parent = self.frag_of(target);
        self.mark_resolved(group);
        let to_group = self.mol.frag(parent).token;
        let out_valency = self
            .mol
            .frag(frag)
            .out_atoms
            .first()
            .ok_or_else(missing)?
            .valency;
        if self.has_attr(to_group, "acceptsAdditiveBonds")
            && !self.mol.frag(parent).out_atoms.is_empty()
            && self.has_attr(to_group, "isAMultiRadical")
            && self.mol.atom(target).out_valency > 0
            && out_valency == 1
            && self.mol.first_atom(parent)? == target
        {
            return self.join_additively(frag, parent);
        }
        if self.sub_type(group) == Some("phospho")
            && out_valency == 1
            && self.mol.atom(target).element != OXYGEN
        {
            let hydroxy = self.mol.neighbours(target).into_iter().find(|&n| {
                let a = self.mol.atom(n);
                a.element == OXYGEN
                    && a.bonds.len() == 1
                    && self.mol.bond(a.bonds[0]).order == 1
                    && a.out_valency == 0
                    && a.charge == 0
            });
            target = hydroxy.unwrap_or(target);
        }
        self.join_substitutively(frag, target)
    }

    pub(crate) fn unlocanted_substitution(&mut self, element: NodeId) -> Result<()> {
        let group = self.attaching_group(element)?;
        if self.resolved(group) {
            return Ok(());
        }
        let frag = self.mol.group_frag(group)?;
        if self.mol.frag(frag).out_atoms.is_empty() {
            return Ok(());
        }
        if self.has_attr(element, "locant") {
            return Err(Error::new(
                "Substituent has an unused outAtom and has a locant",
            ));
        }
        self.combine_out_atoms(frag, group)?;
        if self.has_attr(element, "multiplier") {
            return self.multiply_out_and_substitute(element);
        }
        if self.sub_type(group) == Some("perhalogeno") {
            self.perhalogeno_substitution(frag, element)?;
        } else {
            let atoms = self.atoms_to_join(element, group, frag, 1)?;
            if self.mol.is_substitution_ambiguous(&atoms, 1) {
                self.ambiguous_connection(group, atoms[0]);
            }
            self.join_substitutively(frag, atoms[0])?;
        }
        self.mark_resolved(group);
        Ok(())
    }

    fn ambiguous_connection(&mut self, group: NodeId, to: AtomId) {
        let from = self.mol.tree.value(group);
        let parent = self.group_name(self.frag_of(to));
        self.ambiguous(format!("Connection of {from} to {parent}"));
    }

    /// Atoms of the parent that `count` copies of `group` could go on.
    fn atoms_to_join(
        &mut self,
        element: NodeId,
        group: NodeId,
        frag: FragId,
        count: usize,
    ) -> Result<Vec<AtomId>> {
        let order = self
            .mol
            .frag(frag)
            .out_atoms
            .first()
            .ok_or_else(missing)?
            .valency;
        if self.sub_type(group) == Some("phospho")
            && order == 1
            && let Some(&parent) = self.alternative_fragments(element)?.first()
        {
            let hydroxy = self.mol.hydroxy_groups(parent)?;
            if hydroxy.len() >= count {
                return Ok(hydroxy);
            }
        }
        self.atoms_in_scope_for_substitution(element, count, order)
            .ok_or_else(|| {
                Error::new(
                    "Unlocanted substitution failed: unable to find suitable atom to bond to",
                )
            })
    }

    fn atoms_in_scope_for_substitution(
        &self,
        element: NodeId,
        count: usize,
        order: i32,
    ) -> Option<Vec<AtomId>> {
        let (likely, unlikely) = self.alternative_groups(element);
        [&likely, &unlikely].into_iter().find_map(|groups| {
            [true, false]
                .into_iter()
                .find_map(|preserve| self.atoms_among(groups, count, order, preserve))
        })
    }

    fn atoms_among(
        &self,
        parents: &[NodeId],
        count: usize,
        order: i32,
        preserve_valency: bool,
    ) -> Option<Vec<AtomId>> {
        let tree = &self.mol.tree;
        let in_root = |g: NodeId| tree.parent(g).is_some_and(|p| tree.name(p) == "root");
        let mut root_handled = false;
        for (i, &parent) in parents.iter().enumerate() {
            let &frag = self.mol.group_frags.get(&parent)?;
            let fragment = self.mol.frag(frag);
            let mut atoms = fragment.atoms.clone();
            // All root groups count as one.
            if in_root(parent) {
                if root_handled {
                    continue;
                }
                root_handled = true;
                for &other in &parents[i + 1..] {
                    if in_root(other) {
                        atoms.extend(&self.mol.frag(*self.mol.group_frags.get(&other)?).atoms);
                    }
                }
            }
            let found = self.mol.atoms_for_substitution(
                &atoms,
                fragment.default_in_atom,
                count,
                order,
                true,
                preserve_valency,
            );
            if found.is_some() {
                return found;
            }
        }
        None
    }

    fn perhalogeno_substitution(&mut self, halogen: FragId, element: NodeId) -> Result<()> {
        let mut targets = Vec::new();
        for frag in self.alternative_fragments(element)? {
            self.mol.convert_spare_valencies(frag)?;
            for &atom in &self.mol.frag(frag).atoms {
                let free = self.substitutable_hydrogen_count(atom);
                if free > 0 && self.mol.is_characteristic_atom(atom) {
                    continue;
                }
                targets.extend(std::iter::repeat_n(atom, free as usize));
            }
        }
        if targets.is_empty() {
            return Err(Error::new("Failed to find any substitutable hydrogen"));
        }
        let mut halogens = vec![halogen];
        for _ in 1..targets.len() {
            halogens.push(self.mol.copy_fragment(halogen, 0)?);
        }
        for (&copy, &target) in halogens.iter().zip(&targets) {
            let from = self
                .mol
                .frag(copy)
                .out_atoms
                .first()
                .ok_or_else(missing)?
                .atom;
            self.mol.remove_out_atom(copy, 0);
            self.mol.create_bond(from, target, 1)?;
        }
        for &copy in &halogens[1..] {
            self.mol.incorporate(copy, halogen)?;
        }
        Ok(())
    }

    /// Prime the locants of stereochemistry inside a copy.
    pub(super) fn prime_stereo_locants(&mut self, element: NodeId, primes: usize) {
        for stereo in self.mol.tree.descendants_named(element, "stereoChemistry") {
            if let Some(locant) = self.mol.tree.attr(stereo, "locant") {
                let primed = format!("{locant}{}", "'".repeat(primes));
                self.mol.tree.set_attr(stereo, "locant", primed);
            }
        }
    }

    /// Detach what is written before the multiplier, and the multiplier.
    pub(super) fn strip_multiplier(&mut self, element: NodeId) -> Result<Vec<NodeId>> {
        let tree = &mut self.mol.tree;
        let multiplier = tree
            .first_child_named(element, "multiplier")
            .ok_or_else(|| Error::new("Multiplier not found where multiplier expected"))?;
        let held: Vec<NodeId> = tree
            .children(element)
            .iter()
            .copied()
            .take_while(|&c| c != multiplier)
            .collect();
        for &el in &held {
            tree.detach(el);
        }
        tree.detach(multiplier);
        Ok(held)
    }

    pub(super) fn restore(&mut self, element: NodeId, held: Vec<NodeId>) {
        for (i, el) in held.into_iter().enumerate() {
            self.mol.tree.insert_child(element, i, el);
        }
    }

    pub(super) fn take_multiplier(&mut self, element: NodeId) -> Result<usize> {
        let count = self
            .mol
            .tree
            .attr(element, "multiplier")
            .and_then(|m| m.parse().ok())
            .filter(|&m| (1..=1000).contains(&m))
            .ok_or_else(|| Error::new("Invalid multiplier"))?;
        self.mol.tree.remove_attr(element, "multiplier");
        Ok(count)
    }

    fn multiply_out_and_substitute(&mut self, element: NodeId) -> Result<()> {
        let count = self.take_multiplier(element)?;
        let locants: Option<Vec<String>> = self
            .mol
            .tree
            .attr(element, "locant")
            .map(|l| l.split(',').map(str::to_string).collect());
        if locants.as_ref().is_some_and(|l| l.len() < count) {
            return Err(Error::new("Too few locants for the multiplier"));
        }
        let parent = self.mol.tree.parent(element).ok_or_else(missing)?;
        let index = self
            .mol
            .tree
            .children(parent)
            .iter()
            .position(|&c| c == element)
            .ok_or_else(missing)?;
        self.mol.tree.detach(element);
        let held = self.strip_multiplier(element)?;
        let mut copies = Vec::new();
        for i in (0..count).rev() {
            let current = if i == 0 {
                element
            } else {
                let clone = self.mol.clone_element(element, i)?;
                self.prime_stereo_locants(clone, i);
                clone
            };
            copies.push(current);
            if let Some(locants) = &locants {
                self.mol.tree.insert_child(parent, index, current);
                self.mol.tree.set_attr(current, "locant", &locants[i]);
                self.locanted_substitution(current)?;
                self.mol.tree.detach(current);
            }
        }
        if locants.is_none() {
            self.mol.tree.insert_child(parent, index, copies[0]);
            self.substitute_copies(&copies)?;
            self.mol.tree.detach(copies[0]);
        }
        for &copy in &copies {
            self.mol.tree.insert_child(parent, index, copy);
        }
        self.restore(element, held);
        Ok(())
    }

    fn substitute_copies(&mut self, copies: &[NodeId]) -> Result<()> {
        let count = copies.len();
        let first = copies[0];
        let group = self.attaching_group(first)?;
        let frag = self.mol.group_frag(group)?;
        if self.mol.frag(frag).out_atoms.is_empty() {
            return Ok(());
        }
        if self.has_attr(first, "locant") {
            return Err(Error::new(
                "Substituent has an unused outAtom and has a locant",
            ));
        }
        if self.sub_type(group) == Some("perhalogeno") {
            return Err(Error::new(format!(
                "{} cannot be multiplied",
                self.mol.tree.value(group)
            )));
        }
        self.combine_out_atoms(frag, group)?;
        let mut atoms = self.atoms_to_join(first, group, frag, count)?;
        if self.mol.is_substitution_ambiguous(&atoms, count) {
            self.ambiguous_connection(group, atoms[0]);
            if let Some(preferred) = self.mol.plausible_substitution(&atoms, count) {
                atoms = preferred;
            }
        }
        self.join_substitutively(frag, atoms[0])?;
        self.mark_resolved(group);
        for (i, &copy) in copies.iter().enumerate().skip(1) {
            let group = self.attaching_group(copy)?;
            let frag = self.mol.group_frag(group)?;
            self.combine_out_atoms(frag, group)?;
            let &atom = atoms.get(i).ok_or_else(missing)?;
            self.join_substitutively(frag, atom)?;
            self.mark_resolved(group);
        }
        Ok(())
    }

    pub(crate) fn join_substitutively(&mut self, frag: FragId, to: AtomId) -> Result<()> {
        let token = self.mol.frag(frag).token;
        if self.sub_type(token) == Some("epoxylike") {
            self.form_epoxide(frag, to)?;
            return Ok(());
        }
        let count = self.mol.frag(frag).out_atoms.len();
        if count != 1 {
            return Err(Error::new(format!(
                "Substitutive bond formation failure: Fragment expected to have one OutAtom but had {count}"
            )));
        }
        // Methylene and imino double bond to what they substitute.
        if self.has_attr(token, "iminoLike") && self.mol.frag(frag).out_atoms[0].valency == 1 {
            self.mol.set_out_valency(frag, 0, 2);
        }
        let out = self.mol.frag(frag).out_atoms[0].clone();
        let mut from = out.atom;
        if !out.explicit {
            let atoms = self.mol.frag(frag).atoms.clone();
            let possible = self
                .mol
                .atoms_for_substitution(&atoms, Some(from), 1, out.valency, false, false)
                .ok_or_else(|| {
                    Error::new("Failed to assign all unlocanted radicals to actual atoms")
                })?;
            if !(self.is_alkane_like(frag) && possible[0] == self.mol.first_atom(frag)?)
                && self.mol.is_substitution_ambiguous(&possible, 1)
            {
                let name = self.group_name(frag);
                self.ambiguous(format!("Positioning of radical on: {name}"));
            }
            from = possible[0];
        }
        self.mol.remove_out_atom(frag, 0);
        if is_chalcogen(self.mol.atom(to).element) {
            let parent = self.frag_of(to);
            self.mol
                .frag_mut(parent)
                .functional_atoms
                .retain(|&a| a != to);
        }
        self.mol.create_bond(from, to, out.valency)?;
        Ok(())
    }

    /// Bridge two atoms of the fragment `to` belongs to.
    pub(crate) fn form_epoxide(&mut self, bridge: FragId, to: AtomId) -> Result<[AtomId; 2]> {
        let parent = self.frag_of(to);
        let atoms = self.mol.frag(parent).atoms.clone();
        if atoms.len() == 1 {
            return Err(Error::new(
                "Epoxides must be formed between two different atoms",
            ));
        }
        let outs = self.mol.frag(bridge).out_atoms.clone();
        let [one, two, ..] = &outs[..] else {
            return Err(Error::new("A bridge needs two OutAtoms"));
        };
        let first = match &one.locant {
            Some(l) => self.mol.require_locant(parent, l)?,
            None => to,
        };
        self.mol.remove_out_atom(bridge, 0);
        self.mol.create_bond(one.atom, first, one.valency)?;
        let second = if let Some(l) = &two.locant {
            self.mol.require_locant(parent, l)?
        } else {
            let at = atoms.iter().position(|&a| a == first).ok_or_else(missing)?;
            let preferred = atoms
                .get(at + 1)
                .copied()
                .unwrap_or(atoms[at - usize::from(at > 0)]);
            let mut possible = self
                .mol
                .atoms_for_substitution(&atoms, Some(preferred), 1, 1, true, false)
                .unwrap_or_default();
            possible.retain(|&a| a != first);
            if possible.is_empty() {
                return Err(Error::new("Unable to find suitable atom to form bridge"));
            }
            if self.mol.is_substitution_ambiguous(&possible, 1) {
                let name = self.group_name(parent);
                self.ambiguous(format!("Addition of bridge to: {name}"));
            }
            possible[0]
        };
        self.mol.remove_out_atom(bridge, 0);
        if one.atom == two.atom && first == second {
            return Err(Error::new(
                "Epoxides must be formed between two different atoms",
            ));
        }
        let mut valency = two.valency;
        if self.mol.atom(two.atom).spare_valency && !self.mol.atom(second).spare_valency {
            valency = 2;
        }
        self.mol.create_bond(two.atom, second, valency)?;
        self.mol.assign_cycles(bridge)?;
        Ok([first, second])
    }
}
