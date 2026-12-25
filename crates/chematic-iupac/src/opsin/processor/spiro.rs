//! `ComponentProcessor.processPolyCyclicSpiroNomenclature`.

use std::collections::HashSet;

use crate::opsin::Error;
use crate::opsin::build_state::{BuildState, WarningKind};
use crate::opsin::builder::{Result, missing};
use crate::opsin::chem::{AtomId, FragId};
use crate::opsin::tree::NodeId;

const CARBON: u8 = 6;

fn nested() -> Error {
    Error::new("Nested polyspiro systems are not supported")
}

impl BuildState {
    pub(crate) fn process_spiro(&mut self, element: NodeId) -> Result<()> {
        let spiros = self.mol.tree.children_named(element, "polyCyclicSpiro");
        let Some(&descriptor) = spiros.first() else {
            return Ok(());
        };
        let value = self.mol.tree.attr(descriptor, "value").map(str::to_string);
        let single = spiros.len() == 1;
        match value.as_deref() {
            Some("spiroOldMethod") => self.spiro_old_method(&spiros)?,
            Some("spiro" | "spirobi" | "spiroter" | "dispiroter") if !single => {
                return Err(nested());
            }
            Some("spiro") => self.spiro_of_different_rings(descriptor)?,
            Some("spirobi") => self.spiro_of_copies(descriptor, 2)?,
            Some("spiroter") => self.spiro_of_copies(descriptor, 3)?,
            Some("dispiroter") => self.dispiroter(descriptor)?,
            _ => return Err(Error::new("Unsupported spiro system encountered")),
        }
        self.mol.tree.detach(descriptor);
        Ok(())
    }

    fn siblings_up_to(&self, start: NodeId, name: &str) -> Vec<NodeId> {
        let tree = &self.mol.tree;
        let mut found = Vec::new();
        let mut current = start;
        while let Some(next) = tree.next_sibling(current) {
            if tree.name(next) == name {
                break;
            }
            found.push(next);
            current = next;
        }
        found
    }

    /// Take "[2H]" out of a spiro locant, returning the locant of the added
    /// hydrogen and what remains.
    fn added_hydrogen(locant: &str, primes_to_strip: usize) -> Option<(String, String)> {
        let bytes = locant.as_bytes();
        let close = locant
            .find(['H'])
            .filter(|&h| matches!(bytes.get(h + 1), Some(b']' | b')' | b'}')))?;
        let open = locant[..close].rfind(['[', '(', '{'])?;
        let mut hydrogen = locant[open + 1..close].to_string();
        let primes = hydrogen.len() - hydrogen.trim_end_matches('\'').len();
        if primes > 0 && primes == primes_to_strip {
            hydrogen.truncate(hydrogen.len() - primes);
        }
        Some((
            hydrogen,
            format!("{}{}", &locant[..open], &locant[close + 2..]),
        ))
    }

    fn spiro_of_different_rings(&mut self, descriptor: NodeId) -> Result<()> {
        let tree = &self.mol.tree;
        let parent = tree.parent(descriptor).ok_or_else(missing)?;
        let open = tree
            .next_sibling(descriptor)
            .filter(|&e| tree.name(e) == "structuralOpenBracket")
            .ok_or_else(|| Error::new("Open bracket not found where open bracket expected"))?;
        let inside = self.siblings_up_to(open, "structuralCloseBracket");
        let close = inside
            .last()
            .and_then(|&last| self.mol.tree.next_sibling(last))
            .filter(|&e| self.mol.tree.name(e) == "structuralCloseBracket")
            .ok_or_else(|| Error::new("Close bracket not found where one was expected"))?;
        let mut groups: Vec<NodeId> = Vec::new();
        for element in inside {
            match self.mol.tree.name(element) {
                "group" => groups.push(element),
                "spiroLocant" => self.split_added_hydrogen(element, groups.len())?,
                _ => {}
            }
        }
        let count = groups.len();
        if count < 2 {
            return Err(Error::new(
                "At least two groups were expected in polycyclic spiro system",
            ));
        }
        let no_locant = || Error::new("Unable to find spiroLocant for polycyclic spiro system");
        let tree = &self.mol.tree;
        let first_locant = tree
            .next_sibling_named(groups[0], "spiroLocant")
            .ok_or_else(no_locant)?;
        let between = |tree: &crate::opsin::tree::Tree, from: NodeId, to: NodeId| {
            let children = tree.children(parent);
            let start = children.iter().position(|&c| c == from);
            let end = children.iter().position(|&c| c == to);
            match (start, end) {
                (Some(start), Some(end)) if start < end => children[start + 1..end].to_vec(),
                _ => Vec::new(),
            }
        };
        let first_elements = between(&self.mol.tree, open, first_locant);
        self.resolve_onto_group(&first_elements)?;
        let mut spiro_atoms = HashSet::new();
        for i in 1..count {
            let next_group = groups[i];
            let tree = &self.mol.tree;
            let locant = tree
                .next_sibling_named(groups[i - 1], "spiroLocant")
                .ok_or_else(no_locant)?;
            let text = tree.value(locant);
            let mut parts = text.split(',').map(fix_locant_capitalisation);
            let (Some(on_previous), Some(on_next)) = (parts.next(), parts.next()) else {
                return Err(Error::new("Incorrect number of spiro locants"));
            };
            let end_name = if i + 1 < count {
                "spiroLocant"
            } else {
                "structuralCloseBracket"
            };
            let end = tree
                .next_sibling_named(next_group, end_name)
                .ok_or_else(no_locant)?;
            let elements = between(&self.mol.tree, locant, end);
            self.resolve_onto_group(&elements)?;
            self.mol.tree.detach(locant);
            let replaced = self.fuse_spiro_atom(groups.as_slice(), i, &on_previous, on_next)?;
            spiro_atoms.insert(replaced);
        }
        self.finish_spiro(descriptor, &groups, spiro_atoms.len(), [open, close])
    }
    /// Makes the spiro atom of ring `i` and one of the rings before it.
    fn fuse_spiro_atom(
        &mut self,
        groups: &[NodeId],
        i: usize,
        on_previous: &str,
        on_next: String,
    ) -> Result<AtomId> {
        let next_group = groups[i];
        let next_frag = self.mol.group_frag(next_group)?;
        let atoms = self.mol.frag(next_frag).atoms.clone();
        self.mol.relabel_numeric_locants(&atoms, &"'".repeat(i));
        let on_next = if on_next.ends_with('\'') {
            on_next
        } else {
            format!("{on_next}'")
        };
        let next_atom = self.mol.require_locant(next_frag, &on_next)?;
        let mut replaced = None;
        for &group in &groups[..i] {
            let frag = self.mol.group_frag(group)?;
            replaced = self.mol.atom_by_locant(frag, on_previous);
            if replaced.is_some() {
                break;
            }
        }
        let replaced = replaced.ok_or_else(|| {
            Error::new(format!(
                "Could not find the atom with locant {on_previous} for use in \
                 polycyclic spiro system"
            ))
        })?;
        let (old, new) = (self.mol.element(replaced), self.mol.element(next_atom));
        if old != new {
            if old != CARBON && new == CARBON {
                self.mol.atom_mut(next_atom).element = old;
            } else if old != CARBON {
                return Err(Error::new(
                    "Disagreement between which element the spiro atom should be",
                ));
            }
        }
        if self.mol.atom(replaced).spare_valency {
            self.mol.atom_mut(next_atom).spare_valency = true;
        }
        self.mol.replace_with_existing_atom(replaced, next_atom)?;
        Ok(replaced)
    }
    /// Merges the rings into the last one and tidies the tree.
    fn finish_spiro(
        &mut self,
        descriptor: NodeId,
        groups: &[NodeId],
        spiro_atoms: usize,
        [open, close]: [NodeId; 2],
    ) -> Result<()> {
        let count = groups.len();
        let tree = &self.mol.tree;
        if spiro_atoms > 1
            && let Some(multiplier) = tree.previous_sibling(descriptor)
            && tree.name(multiplier) == "multiplier"
            && tree.attr(multiplier, "value").and_then(|v| v.parse().ok()) == Some(spiro_atoms)
        {
            self.mol.tree.detach(multiplier);
        }
        let root = groups[count - 1];
        let root_frag = self.mol.group_frag(root)?;
        let mut name = self.mol.tree.value(root);
        for &group in &groups[..count - 1] {
            let frag = self.mol.group_frag(group)?;
            self.mol.incorporate(frag, root_frag)?;
            name = self.mol.tree.value(group) + &name;
            self.mol.tree.detach(group);
        }
        let name = self.mol.tree.value(descriptor) + &name;
        self.mol.tree.set_value(root, name);
        self.mol.tree.detach(open);
        self.mol.tree.detach(close);
        Ok(())
    }

    fn split_added_hydrogen(&mut self, locant: NodeId, groups: usize) -> Result<()> {
        let text = self.mol.tree.value(locant);
        let text = text.strip_suffix('-').unwrap_or(&text);
        let parts: Vec<&str> = text.split(',').collect();
        let [one, two] = parts[..] else {
            return Err(Error::new(
                "Incorrect number of locants found before component of polycyclic spiro system",
            ));
        };
        let mut parts = [one.to_string(), two.to_string()];
        let mut changed = false;
        for (i, part) in parts.iter_mut().enumerate() {
            // Hydrogen is added before spiro fusion, while the ring has no primes.
            let primes = if i == 0 {
                groups.saturating_sub(1)
            } else {
                groups
            };
            if let Some((hydrogen, rest)) = Self::added_hydrogen(part, primes) {
                let added = self.mol.tree.create("addedHydrogen", "");
                self.mol.tree.set_attr(added, "locant", hydrogen);
                if i == 0 {
                    self.mol.tree.insert_before(locant, added);
                } else {
                    self.mol.tree.insert_after(locant, added);
                }
                *part = rest;
                changed = true;
            }
        }
        if changed {
            self.mol
                .tree
                .set_attr(locant, "type", "addedHydrogenLocant");
        }
        self.mol.tree.set_value(locant, parts.join(","));
        Ok(())
    }

    /// An atom for a spiro fusion when the name gives no locant.
    fn spiro_atom(&mut self, group: NodeId, frag: FragId) -> Result<AtomId> {
        let atoms = self.mol.substitutable_atoms(frag, 2);
        let &first = atoms
            .first()
            .ok_or_else(|| Error::new("No suitable atom found for spiro fusion"))?;
        if self.mol.is_substitution_ambiguous(&atoms, 1) {
            let name = self.mol.tree.value(group);
            self.warn(
                WarningKind::AppearsAmbiguous,
                format!("Choice of atom for spiro fusion on: {name}"),
            );
        }
        Ok(first)
    }

    /// Take a lone locant beside a spiro descriptor.
    fn single_locant(&mut self, element: Option<NodeId>) -> Result<Option<String>> {
        let tree = &self.mol.tree;
        let Some(element) = element.filter(|&e| tree.name(e) == "locant") else {
            return Ok(None);
        };
        let text = tree.value(element);
        if text.contains(',') {
            return Err(Error::new(
                "Malformed locant beside polycyclic spiro descriptor",
            ));
        }
        self.mol.tree.detach(element);
        Ok(Some(text))
    }

    fn spiro_old_method(&mut self, descriptors: &[NodeId]) -> Result<()> {
        let tree = &self.mol.tree;
        let parent = tree.parent(descriptors[0]).ok_or_else(missing)?;
        let first = *tree.children(parent).first().ok_or_else(missing)?;
        let mut elements = vec![first];
        elements.extend(self.siblings_up_to(first, "polyCyclicSpiro"));
        self.resolve_onto_group(&elements)?;
        for (i, &spiro) in descriptors.iter().enumerate() {
            let tree = &self.mol.tree;
            let previous = tree
                .previous_sibling_named(spiro, "group")
                .ok_or_else(|| Error::new("Unable to locate group before spiro descriptor"))?;
            let next = tree
                .next_sibling_named(spiro, "group")
                .ok_or_else(|| Error::new("Unable to locate group after spiro descriptor"))?;
            let previous_frag = self.mol.group_frag(previous)?;
            let next_frag = self.mol.group_frag(next)?;
            let atoms = self.mol.frag(next_frag).atoms.clone();
            self.mol.relabel_numeric_locants(&atoms, &"'".repeat(i + 1));
            let elements = self.siblings_up_to(spiro, "polyCyclicSpiro");
            self.resolve_onto_group(&elements)?;
            let before = self.mol.tree.previous_sibling(spiro);
            let replaced = match self.single_locant(before)? {
                Some(locant) => self.mol.require_locant(previous_frag, &locant)?,
                None => self.spiro_atom(previous, previous_frag)?,
            };
            let after = self.mol.tree.next_sibling(spiro);
            let kept = match self.single_locant(after)? {
                Some(locant) => self.mol.require_locant(next_frag, &locant)?,
                None => self.spiro_atom(next, next_frag)?,
            };
            let (spare, charge, protons) = {
                let a = self.mol.atom(replaced);
                (a.spare_valency, a.charge, a.protons)
            };
            self.mol.replace_with_existing_atom(replaced, kept)?;
            let atom = self.mol.atom_mut(kept);
            atom.spare_valency |= spare;
            if charge != 0 && atom.charge == 0 {
                atom.charge = charge;
                atom.protons = protons;
            }
            self.mol.incorporate(previous_frag, next_frag)?;
            let tree = &self.mol.tree;
            let name = tree.value(previous) + &tree.value(spiro) + &tree.value(next);
            self.mol.tree.set_value(next, name);
            self.mol.tree.detach(previous);
        }
        Ok(())
    }

    /// Replace `replaced` by `kept`, which takes over its unsaturation.
    fn fuse_at(&mut self, replaced: AtomId, kept: AtomId) -> Result<()> {
        let spare = self.mol.atom(replaced).spare_valency;
        self.mol.replace_with_existing_atom(replaced, kept)?;
        self.mol.atom_mut(kept).spare_valency |= spare;
        Ok(())
    }

    fn spiro_of_copies(&mut self, descriptor: NodeId, components: usize) -> Result<()> {
        let tree = &self.mol.tree;
        let locant = tree
            .previous_sibling(descriptor)
            .filter(|&e| tree.name(e) == "locant");
        let text = match locant {
            Some(locant) => {
                let text = tree.value(locant);
                self.mol.tree.detach(locant);
                text
            }
            None if components == 2 => "1,1'".to_string(),
            None => {
                return Err(Error::new(
                    "Unable to find locant indicating atoms to form polycyclic spiro system!",
                ));
            }
        };
        let locants: Vec<&str> = text.split(',').collect();
        if locants.len() != components {
            return Err(Error::new(
                "Mismatch between spiro descriptor and number of locants provided",
            ));
        }
        let group = self
            .mol
            .tree
            .next_sibling_named(descriptor, "group")
            .ok_or_else(|| Error::new("Cannot find group for spirobi/ter descriptor"))?;
        self.resolve_single_component(descriptor)?;
        let frag = self.mol.group_frag(group)?;
        let mut copies = Vec::with_capacity(components - 1);
        for i in 1..components {
            copies.push(self.mol.copy_fragment(frag, i)?);
        }
        let original = self.mol.require_locant(frag, locants[0])?;
        for (&copy, locant) in copies.iter().zip(&locants[1..]) {
            let replaced = match self.mol.require_locant(copy, locant) {
                Ok(atom) => atom,
                Err(error) if components == 2 && !locant.ends_with('\'') => self
                    .mol
                    .atom_by_locant(copy, &format!("{locant}'"))
                    .ok_or(error)?,
                Err(error) => return Err(error),
            };
            self.fuse_at(replaced, original)?;
        }
        for copy in copies {
            self.mol.incorporate(copy, frag)?;
        }
        let name = self.mol.tree.value(descriptor) + &self.mol.tree.value(group);
        self.mol.tree.set_value(group, name);
        Ok(())
    }

    fn dispiroter(&mut self, descriptor: NodeId) -> Result<()> {
        let value = self.mol.tree.value(descriptor);
        let value = value
            .len()
            .checked_sub(10)
            .and_then(|end| value.get(..end))
            .ok_or_else(|| Error::new("Malformed dispiroter descriptor"))?;
        let value = value.strip_suffix('-').unwrap_or(value);
        let mut pairs = Vec::new();
        for pair in value.split(':') {
            let mut parts = pair.split(',').map(fix_locant_capitalisation);
            let (Some(a), Some(b)) = (parts.next(), parts.next()) else {
                return Err(Error::new("Malformed dispiroter descriptor"));
            };
            pairs.push((a, b));
        }
        if pairs.len() < 2 {
            return Err(Error::new("Malformed dispiroter descriptor"));
        }
        let group = self
            .mol
            .tree
            .next_sibling_named(descriptor, "group")
            .ok_or_else(|| Error::new("Cannot find group for dispiroter descriptor"))?;
        self.resolve_single_component(descriptor)?;
        let frag = self.mol.group_frag(group)?;
        let mut copies = Vec::with_capacity(2);
        for i in 1..3 {
            copies.push(self.mol.copy_fragment(frag, i)?);
        }
        for copy in copies {
            self.mol.incorporate(copy, frag)?;
        }
        for (kept, replaced) in pairs.into_iter().take(2) {
            let kept = self.mol.require_locant(frag, &kept)?;
            let replaced = self.mol.require_locant(frag, &replaced)?;
            self.fuse_at(replaced, kept)?;
        }
        let name = format!("dispiroter{}", self.mol.tree.value(group));
        self.mol.tree.set_value(group, name);
        Ok(())
    }

    fn resolve_single_component(&mut self, descriptor: NodeId) -> Result<()> {
        let next = self.mol.tree.next_sibling(descriptor).ok_or_else(missing)?;
        let elements = if self.mol.tree.name(next) == "structuralOpenBracket" {
            self.mol.tree.detach(next);
            let elements = self.siblings_up_to(descriptor, "structuralCloseBracket");
            let close = elements
                .last()
                .and_then(|&last| self.mol.tree.next_sibling(last))
                .ok_or_else(missing)?;
            self.mol.tree.detach(close);
            elements
        } else {
            self.siblings_up_to(descriptor, "group")
        };
        self.resolve_onto_group(&elements)
    }

    /// Apply the suffixes and other features among `elements` to the group
    /// among them, before the ring is joined or copied.
    fn resolve_onto_group(&mut self, elements: &[NodeId]) -> Result<()> {
        let Some(&first) = elements.first() else {
            return Ok(());
        };
        let tree = &self.mol.tree;
        let parent = tree.parent(first).ok_or_else(missing)?;
        let index = tree.position(first).ok_or_else(missing)?;
        let content = self.mol.tree.create("substituent", "");
        let (mut group, mut locant) = (None, None);
        let mut suffixes = Vec::new();
        for &element in elements {
            match self.mol.tree.name(element) {
                "group" => group = Some(element),
                "suffix" => suffixes.push(element),
                "locant" if group.is_none() => locant = Some(element),
                _ => {}
            }
            self.mol.tree.detach(element);
            self.mol.tree.add_child(content, element);
        }
        let group = group.ok_or_else(|| Error::new("No group among the spiro component"))?;
        if let Some(locant) = locant {
            // Probably an indirect locant.
            let able = self.missing_indirect_locants(content, locant);
            let text = self.mol.tree.value(locant);
            let values: Vec<&str> = text.split(',').collect();
            if able.len() >= values.len() {
                for (&element, value) in able.iter().zip(&values) {
                    self.mol.tree.set_attr(element, "locant", value.to_string());
                }
                self.mol.tree.detach(locant);
            }
        }
        if !suffixes.is_empty() {
            self.resolve_suffixes(group, &suffixes)?;
            for &suffix in &suffixes {
                self.mol.tree.detach(suffix);
            }
        }
        if !self.mol.tree.children(content).is_empty() {
            self.resolve_locanted_features(content)?;
            self.resolve_unlocanted_features(content)?;
            for child in self.mol.tree.children(content).to_vec().into_iter().rev() {
                self.mol.tree.detach(child);
                self.mol.tree.insert_child(parent, index, child);
            }
        }
        Ok(())
    }
}

/// `1A` is an erroneous `1a`.
fn fix_locant_capitalisation(locant: &str) -> String {
    match locant.strip_suffix(|c: char| ('A'..='G').contains(&c)) {
        Some(number) if !number.is_empty() && number.bytes().all(|b| b.is_ascii_digit()) => {
            locant.to_ascii_lowercase()
        }
        _ => locant.to_string(),
    }
}
