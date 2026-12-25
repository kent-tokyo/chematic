//! Multiplicative nomenclature: `4,4'-methylenedibenzoic acid`.

use super::super::Error;
use super::super::build_state::BuildState;
use super::super::chem::{AtomId, FragId, OutAtom};
use super::super::tree::NodeId;
use super::{BuildResults, Result, missing, parts};

/// The `inLocants` of a multiplied element, one per copy.
fn in_locant_list(attr: Option<&str>, count: usize) -> Result<Option<Vec<String>>> {
    Ok(match attr {
        None => None,
        Some("default") => Some(vec!["default".to_string(); count]),
        Some(list) => {
            let list: Vec<String> = list.split(',').map(str::to_string).collect();
            if list.len() != count {
                return Err(Error::new(
                    "Mismatch between multiplier and number of inLocants",
                ));
            }
            Some(list)
        }
    })
}

/// The copy of a multiplied element being joined to its parent.
struct MultipliedEnd {
    element: NodeId,
    group: NodeId,
    frag: FragId,
    copy: usize,
}

impl BuildState {
    pub(super) fn multiplicative_operations(
        &mut self,
        group: NodeId,
        multiplied: NodeId,
    ) -> Result<()> {
        let holder = self.mol.tree.parent(group).ok_or_else(missing)?;
        let radicals = BuildResults::new(&self.mol, holder)?;
        self.multiply_onto(radicals, multiplied)
    }

    fn first_multivalent_group(&self, bracket: NodeId) -> Result<Option<NodeId>> {
        for group in self.mol.tree.descendants_named(bracket, "group") {
            if self.is_usable_multiradical(group)? {
                return Ok(Some(group));
            }
        }
        Ok(None)
    }

    /// The group of a multiplied element that takes the bond.
    fn multiplied_group(&self, element: NodeId, locants: Option<&[String]>) -> Result<NodeId> {
        let tree = &self.mol.tree;
        if tree.name(element) != "bracket" {
            return tree.first_child_named(element, "group").ok_or_else(missing);
        }
        if let Some(group) = self.first_multivalent_group(element)? {
            return Ok(group);
        }
        // The root has no multivalent group.
        let groups = tree.descendants_named(element, "group");
        let locants = locants
            .ok_or_else(|| Error::new("in locants must be specified for a multiplied root"))?;
        if locants.first().is_some_and(|l| l == "default") {
            return groups.last().copied().ok_or_else(missing);
        }
        for &group in groups.iter().rev() {
            let frag = self.mol.group_frag(group)?;
            if locants
                .iter()
                .any(|l| self.mol.atom_by_locant(frag, l).is_some())
            {
                return Ok(group);
            }
        }
        Err(Error::new(format!(
            "Locants for inAtoms on the root could not be assigned: {locants:?}"
        )))
    }

    fn atoms_for_root_connection(
        &self,
        group: NodeId,
        frag: FragId,
        order: i32,
        primes: usize,
    ) -> Result<Vec<AtomId>> {
        let tree = &self.mol.tree;
        if tree.attr(group, "usableAsAJoiner") == Some("yes")
            && self.mol.frag(frag).default_in_atom.is_none()
            && tree
                .previous_token(group)
                .is_some_and(|p| tree.name(p) == "multiplier")
            && let Some(locant) = self.end_of_chain_locant(frag, primes)
        {
            let preferred = self.mol.require_locant(frag, &locant)?;
            return Ok(self
                .mol
                .atoms_for_substitution(
                    &self.mol.frag(frag).atoms,
                    Some(preferred),
                    1,
                    order,
                    true,
                    false,
                )
                .unwrap_or_default());
        }
        Ok(self.mol.substitutable_atoms(frag, order))
    }

    fn end_of_chain_locant(&self, frag: FragId, primes: usize) -> Option<String> {
        let primes = "'".repeat(primes);
        let at = |n: usize| self.mol.atom_by_locant(frag, &format!("{n}{primes}"));
        let mut length = 0;
        let mut previous = None;
        while let Some(next) = at(length + 1) {
            if previous.is_some_and(|p| self.mol.bond_between(p, next).is_none()) {
                break;
            }
            length += 1;
            previous = Some(next);
        }
        (length > 1).then(|| format!("{length}{primes}"))
    }

    fn multiply_onto(&mut self, radicals: BuildResults, multiplied: NodeId) -> Result<()> {
        let count: usize = self
            .mol
            .tree
            .attr(multiplied, "multiplier")
            .and_then(|m| m.parse().ok())
            .ok_or_else(missing)?;
        if count != radicals.out_atom_count() {
            return Err(Error::new(format!(
                "Multiplication bond formation failure: number of outAtoms disagree with multiplier (multiplier: {count}, outAtom count: {})",
                radicals.out_atom_count()
            )));
        }
        self.mol.tree.remove_attr(multiplied, "multiplier");
        let in_attr = self
            .mol
            .tree
            .attr(multiplied, "inLocants")
            .map(str::to_string);
        let mut in_locants = in_locant_list(in_attr.as_deref(), count)?;
        let mut clones = Vec::new();
        let mut terminals = BuildResults::default();
        for i in (0..count).rev() {
            let element = if i == 0 {
                multiplied
            } else {
                let clone = self.mol.clone_element(multiplied, i)?;
                self.prime_stereo_locants(clone, i);
                clones.push(clone);
                clone
            };
            let group = self.multiplied_group(element, in_locants.as_deref())?;
            let frag = self.mol.group_frag(group)?;
            let (radical_frag, at) = radicals.locate(&self.mol, i)?;
            let token = self.mol.frag(radical_frag).token;
            if !self.resolved(token) {
                // Unlocanted unsaturation can move radicals, as in diazenyl.
                let holder = self.mol.tree.parent(token).ok_or_else(missing)?;
                self.resolve_unlocanted_features(holder)?;
                self.mark_resolved(token);
            }
            let out = radicals.out_atom(&self.mol, i)?;
            let bonded = match &mut in_locants {
                Some(locants) => {
                    let given = in_attr.as_deref() != Some("default");
                    let to = MultipliedEnd {
                        element,
                        group,
                        frag,
                        copy: i,
                    };
                    self.bond_to_in_locant(&to, (radical_frag, at), &out, locants, given)?
                }
                None => false,
            };
            if !bonded {
                self.join_additively(radical_frag, frag)?;
            }
            if self.mol.tree.name(element) == "bracket" {
                // Radicals used by unlocanted substitution can be used now.
                self.resolve_unlocanted(element)?;
            }
            if in_locants.is_none() {
                terminals.merge(BuildResults::new(&self.mol, element)?);
            }
        }
        if terminals.fragment_count() == 1 {
            return Err(Error::new(
                "Multiplicative nomenclature cannot yield only one temporary terminal fragment",
            ));
        }
        if terminals.fragment_count() >= 2 {
            self.continue_multiplication(terminals, multiplied)?;
        }
        // Inserted late so that the copies do not substitute onto each other.
        for clone in clones {
            self.mol.tree.insert_after(multiplied, clone);
        }
        Ok(())
    }

    /// Bond a copy to one of the parent's `inLocants`; false if it is to be
    /// joined additively instead.
    fn bond_to_in_locant(
        &mut self,
        to_end: &MultipliedEnd,
        radical: (FragId, usize),
        out: &OutAtom,
        locants: &mut Vec<String>,
        locants_given: bool,
    ) -> Result<bool> {
        let &MultipliedEnd {
            element,
            group,
            frag,
            copy,
        } = to_end;
        let (radical_frag, at) = radical;
        let right_most = if self.mol.tree.name(element) == "bracket" {
            self.right_most_group(element)?
        } else {
            self.mol
                .tree
                .first_child_named(element, "group")
                .ok_or_else(missing)?
        };
        // Not used again within this word.
        self.mark_resolved(right_most);
        if self.has_attr(group, "isAMultiRadical") {
            if locants_given {
                return Err(Error::new(
                    "inLocants should not be specified for a multiradical parent",
                ));
            }
            Ok(false)
        } else {
            let to = self.pick_in_atom(locants, group, frag, out.valency, copy)?;
            let mut from = out.atom;
            if !out.explicit {
                let holder = self.frag_of(from);
                from = self.atom_for_unlocanted_radical(holder, from, out.valency)?;
            }
            self.mol.remove_out_atom(radical_frag, at);
            self.mol.create_bond(from, to, out.valency)?;
            Ok(true)
        }
    }

    fn pick_in_atom(
        &mut self,
        locants: &mut Vec<String>,
        group: NodeId,
        frag: FragId,
        valency: i32,
        copy: usize,
    ) -> Result<AtomId> {
        let mut to = None;
        for j in (0..locants.len()).rev() {
            if locants[j] == "default" {
                let possible = self.atoms_for_root_connection(group, frag, valency, copy)?;
                let &first = possible.first().ok_or_else(|| {
                    Error::new("No suitable atom found for multiplicative operation")
                })?;
                if self.mol.is_substitution_ambiguous(&possible, 1) {
                    let name = self.mol.tree.value(group);
                    self.ambiguous(format!("Connection to multiplied group: {name}"));
                }
                to = Some(first);
                locants.remove(j);
                break;
            }
            if let Some(atom) = self.mol.atom_by_locant(frag, &locants[j]) {
                to = Some(atom);
                locants.remove(j);
                break;
            }
        }
        to.ok_or_else(|| Error::new("Locants for inAtoms on the root could not be assigned"))
    }

    fn next_parts(&self, element: NodeId) -> Vec<NodeId> {
        let tree = &self.mol.tree;
        let Some(parent) = tree.parent(element) else {
            return Vec::new();
        };
        let children = tree.children(parent);
        let at = children.iter().position(|&c| c == element);
        parts(tree, parent)
            .into_iter()
            .filter(|&p| children.iter().position(|&c| c == p) > at)
            .collect()
    }

    fn continue_multiplication(
        &mut self,
        terminals: BuildResults,
        multiplied: NodeId,
    ) -> Result<()> {
        let mut siblings = self.next_parts(multiplied);
        if siblings.is_empty() {
            let parent = self
                .mol
                .tree
                .parent(multiplied)
                .filter(|&p| self.mol.tree.name(p) == "bracket")
                .ok_or_else(|| {
                    Error::new("Could not find element to continue multiplicative nomenclature")
                })?;
            siblings = self.next_parts(parent);
        }
        let &next = siblings
            .first()
            .filter(|&&s| self.has_attr(s, "multiplier"))
            .ok_or_else(|| Error::new("Multiplier not found where multiplier was expected"))?;
        self.multiply_onto(terminals, next)
    }
}
