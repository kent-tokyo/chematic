//! `FusedRingBuilder`: join the components of a fused ring name, such as
//! `pyrido[2,3-d]pyrimidine`, and number the result.

mod numberer;

use std::collections::HashMap;

use super::Error;
use super::build_state::BuildState;
use super::chem::{AtomId, FragId};
use super::fragment_tools::count_primes;
use super::tree::NodeId;
use super::valency;

type Result<T> = std::result::Result<T, Error>;

/// Most copies of a multiplied component.
const MAX_COPIES: usize = 16;

fn malformed_bracket() -> Error {
    Error::new("Malformed fusion bracket")
}

/// `split` as Java does it: trailing empty parts are dropped.
fn split(text: &str, separator: char) -> Vec<&str> {
    let mut parts: Vec<&str> = text.split(separator).collect();
    while parts.len() > 1 && parts.last() == Some(&"") {
        parts.pop();
    }
    parts
}

fn comma_list(text: &str) -> Vec<String> {
    split(text, ',').into_iter().map(str::to_string).collect()
}

/// The numbers and the letters of a fusion descriptor such as `2,3-b`.
fn numbers_and_letters(descriptor: &str) -> (String, String) {
    let parts = split(descriptor, '-');
    match parts[..] {
        [a, b] => (a.to_string(), b.to_string()),
        [a, ..] if a.contains(',') => (a.to_string(), String::new()),
        [a, ..] => (String::new(), a.to_string()),
        [] => (String::new(), String::new()),
    }
}

/// Java's `^(\d+)(?:\^\d+)?[a-z]?'*$`.
fn is_numeric_fusion_locant(locant: &str) -> bool {
    let digits = |s: &str| s.len() - s.trim_start_matches(|c: char| c.is_ascii_digit()).len();
    let n = digits(locant);
    if n == 0 {
        return false;
    }
    let mut rest = &locant[n..];
    if let Some(after) = rest.strip_prefix('^') {
        let n = digits(after);
        if n == 0 {
            return false;
        }
        rest = &after[n..];
    }
    let rest = rest
        .strip_prefix(|c: char| c.is_ascii_lowercase())
        .unwrap_or(rest);
    rest.bytes().all(|b| b == b'\'')
}

struct Fusion {
    groups: Vec<NodeId>,
    /// The parent component of each fusion level.
    levels: HashMap<usize, FragId>,
    /// Child atoms and the parent atom that replaces each.
    replaced: HashMap<AtomId, AtomId>,
}

/// How far the fusion of components has got, working backwards.
struct Cursor {
    level: usize,
    remaining: usize,
}

impl BuildState {
    pub(crate) fn process_fused_rings(&mut self, sub: NodeId) -> Result<()> {
        let groups = self.mol.tree.children_named(sub, "group");
        if groups.len() < 2 {
            return Ok(());
        }
        let mut system: Vec<NodeId> = Vec::new();
        for i in (0..groups.len()).rev() {
            let group = groups[i];
            system.insert(0, group);
            if i == 0 {
                continue;
            }
            let tree = &self.mol.tree;
            let mut start = group;
            if matches!(tree.value(group).as_str(), "benz" | "benzo")
                && tree.attr(group, "subType") == Some("fusionRing")
                && let Some(before) = tree.previous_sibling(group)
                && tree.name(before) == "locant"
            {
                start = before;
            }
            let mut previous = tree.previous_sibling(start);
            while let Some(p) = previous
                && matches!(tree.name(p), "multiplier" | "fusion")
            {
                previous = tree.previous_sibling(p);
            }
            if previous != Some(groups[i - 1]) || tree.attr(group, "subType") == Some("phane") {
                if system.len() >= 2 {
                    self.build_fused_ring(std::mem::take(&mut system))?;
                }
                system.clear();
            }
        }
        if system.len() >= 2 {
            self.build_fused_ring(system)?;
        }
        Ok(())
    }

    fn component(&self, group: NodeId) -> Result<FragId> {
        self.mol.group_frag(group)
    }

    fn multiplier_before(&self, element: NodeId) -> Result<Option<(NodeId, usize)>> {
        let tree = &self.mol.tree;
        let Some(previous) = tree.previous_sibling(element) else {
            return Ok(None);
        };
        if tree.name(previous) != "multiplier" {
            return Ok(None);
        }
        let count = tree
            .attr(previous, "value")
            .and_then(|v| v.parse().ok())
            .filter(|n| (1..=MAX_COPIES).contains(n))
            .ok_or_else(|| Error::new("Unsupported multiplier in fused ring name"))?;
        Ok(Some((previous, count)))
    }

    fn build_fused_ring(&mut self, groups: Vec<NodeId>) -> Result<()> {
        let last = *groups.last().ok_or_else(malformed_bracket)?;
        let parent = self.component(last)?;
        let mut fusion = Fusion {
            groups,
            levels: HashMap::from([(0, parent)]),
            replaced: HashMap::new(),
        };
        self.prepare_components(&fusion.groups)?;
        self.benzo_fusions(&mut fusion)?;
        let names = self.component_names(&fusion.groups, last);
        let mut components = Vec::new();
        let mut parents = vec![parent];
        if !names.is_empty()
            && let Some((element, count)) = self.multiplier_before(last)?
        {
            self.mol.tree.detach(element);
            for _ in 1..count {
                let copy = self.mol.copy_fragment(parent, 0)?;
                parents.push(copy);
                components.push(copy);
            }
        }
        let after = self.multi_parent_system(&mut fusion, &parents, &names, &mut components)?;
        let mut cursor = Cursor {
            level: after / 2,
            remaining: after,
        };
        while cursor.remaining > 0 {
            self.fuse_next_component(&mut fusion, &mut cursor, &names, &parents, &mut components)?;
        }
        for component in components {
            self.mol.incorporate(component, parent)?;
        }
        self.remove_merged_atoms(&mut fusion);
        self.mol.number_fused_ring(parent)?;
        let mut name: String = names.iter().map(|&n| self.mol.tree.value(n)).collect();
        name.push_str(&self.mol.tree.value(last));
        // The last group stands for the whole system, keeping its suffixes.
        self.mol.tree.set_attr(last, "value", name.clone());
        self.mol.tree.set_attr(last, "type", "ring");
        self.mol.tree.set_value(last, name);
        for element in names {
            self.mol.tree.detach(element);
        }
        Ok(())
    }
    /// The groups and fusion brackets before the last group.
    fn component_names(&self, groups: &[NodeId], last: NodeId) -> Vec<NodeId> {
        let tree = &self.mol.tree;
        let mut names = Vec::new();
        let mut current = groups.first().copied();
        while let Some(element) = current
            && element != last
        {
            if matches!(tree.name(element), "group" | "fusion") {
                names.push(element);
            }
            current = tree.next_sibling(element);
        }
        names
    }
    /// Fuses the component before the ones already fused, with its copies.
    fn fuse_next_component(
        &mut self,
        fusion: &mut Fusion,
        cursor: &mut Cursor,
        names: &[NodeId],
        parents: &[FragId],
        components: &mut Vec<FragId>,
    ) -> Result<()> {
        cursor.remaining -= 1;
        let mut bracket = None;
        if self.mol.tree.name(names[cursor.remaining]) == "fusion" {
            bracket = Some(names[cursor.remaining]);
            cursor.remaining = cursor
                .remaining
                .checked_sub(1)
                .ok_or_else(malformed_bracket)?;
        }
        let element = names[cursor.remaining];
        if self.mol.tree.name(element) != "group" {
            return Err(Error::new("Group not found where group expected"));
        }
        let next = self.component(element)?;
        let found = self.multiplier_before(element)?;
        let mut multiplier = found.map_or(1, |m| m.1);
        let descriptors = match bracket {
            Some(bracket) => {
                self.component_descriptors(bracket, &mut multiplier, cursor.remaining)?
            }
            None => Vec::new(),
        };
        if multiplier > 1
            && let Some((element, _)) = found
        {
            self.mol.tree.detach(element);
        }
        let mut copies = vec![next];
        for j in 1..multiplier {
            copies.push(self.mol.copy_fragment(next, j)?);
        }
        for (j, &component) in copies.iter().enumerate() {
            components.push(component);
            if bracket.is_none() {
                self.relabel_for_level(component, cursor.level);
                let parent = Self::level_parent(fusion, cursor.level)?;
                self.simple_fusion(fusion, None, component, parent)?;
            } else {
                let at = (j, component);
                self.fuse_by_descriptor(fusion, &descriptors[j], at, &mut cursor.level, parents)?;
            }
        }
        cursor.level += 1;
        // Multiplied components may not be substituted onto.
        if multiplier == 1 {
            fusion.levels.insert(cursor.level, next);
        }
        Ok(())
    }
    /// The fusion descriptors in `bracket`, one for each copy of the
    /// component. Sets `multiplier` to 1 if it multiplies the whole system.
    fn component_descriptors(
        &mut self,
        bracket: NodeId,
        multiplier: &mut usize,
        remaining: usize,
    ) -> Result<Vec<String>> {
        let mut descriptors: Vec<String> = Vec::new();
        let text = self.bracket_text(bracket)?;
        if *multiplier == 1 {
            descriptors.push(text);
        } else if let Some(parts) = [';', ':', ',']
            .into_iter()
            .map(|c| split(&text, c))
            .find(|p| p.len() > 1)
        {
            descriptors = parts.into_iter().map(str::to_string).collect();
        } else {
            // The multiplier belongs to the whole ring system.
            if remaining != 0 {
                return Err(Error::new("Unexpected multiplier in fused ring name"));
            }
            *multiplier = 1;
            descriptors.push(text);
        }
        if descriptors.len() < *multiplier {
            return Err(malformed_bracket());
        }
        Ok(descriptors)
    }
    fn fuse_by_descriptor(
        &mut self,
        fusion: &mut Fusion,
        descriptor: &str,
        (j, component): (usize, FragId),
        level: &mut usize,
        parents: &[FragId],
    ) -> Result<()> {
        if split(descriptor, ':').len() != 1 {
            let first = split(descriptor, ',');
            let primes = count_primes(first[0]).checked_sub(j);
            if primes != Some(*level) {
                if primes.and_then(|p| p.checked_add(1)) == Some(*level) {
                    *level -= 1;
                } else {
                    return Err(Error::new("Incorrect number of primes"));
                }
            }
            self.relabel_for_level(component, *level);
            let parent = Self::level_parent(fusion, *level)?;
            self.higher_order_fusion(fusion, descriptor, component, parent)?;
            return Ok(());
        }
        let commas = split(descriptor, ',');
        if split(descriptor, '-').len() == 1
            && commas.len() > 1
            && self.mol.all_ring_atoms_identical(component)?
            && count_primes(commas[0]) != *level
        {
            self.fuse_omitted_child(fusion, descriptor, component, level)
        } else {
            *level = 0;
            let (numbers, letters) = numbers_and_letters(descriptor);
            let mut text = descriptor.to_string();
            let mut primes = 0;
            if !letters.is_empty() {
                primes = count_primes(&letters);
                let bare = letters.replace('\'', "");
                text = if numbers.is_empty() {
                    bare
                } else {
                    format!("{numbers}-{bare}")
                };
            }
            let parent = *parents
                .get(primes)
                .ok_or_else(|| Error::new("Unexpected prime in fusion descriptor"))?;
            self.simple_fusion(fusion, Some(&text), component, parent)?;
            Ok(())
        }
    }
    /// Only the parent's locants are given.
    fn fuse_omitted_child(
        &mut self,
        fusion: &mut Fusion,
        descriptor: &str,
        component: FragId,
        level: &mut usize,
    ) -> Result<()> {
        let commas = split(descriptor, ',');
        // The parent's locants are given and the child's omitted.
        let primes = count_primes(commas[0]);
        if primes + 1 != *level {
            if primes + 2 == *level {
                *level -= 1;
            } else {
                return Err(Error::new("Incorrect number of primes"));
            }
        }
        self.relabel_for_level(component, *level);
        let of_parent = comma_list(descriptor);
        let parent = Self::level_parent(fusion, *level)?;
        let atoms = self
            .atoms_to_fuse(parent, &of_parent, None)?
            .ok_or_else(malformed_bracket)?;
        let edge = atoms.len().checked_sub(1).ok_or_else(malformed_bracket)?;
        let of_child = self
            .possible_numerical_locants(component, edge)?
            .ok_or_else(malformed_bracket)?;
        self.higher_order(fusion, component, parent, &of_child, &of_parent)?;
        Ok(())
    }

    fn level_parent(fusion: &Fusion, level: usize) -> Result<FragId> {
        fusion
            .levels
            .get(&level)
            .copied()
            .ok_or_else(malformed_bracket)
    }

    fn bracket_text(&self, bracket: NodeId) -> Result<String> {
        let text = self.mol.tree.value(bracket).to_lowercase();
        let mut chars = text.chars();
        chars.next().ok_or_else(malformed_bracket)?;
        chars.next_back().ok_or_else(malformed_bracket)?;
        Ok(chars.as_str().to_string())
    }

    fn relabel_for_level(&mut self, component: FragId, level: usize) {
        if level > 0 {
            let atoms = self.mol.frag(component).atoms.clone();
            self.mol.relabel_numeric_locants(&atoms, &"'".repeat(level));
        }
    }

    fn remove_merged_atoms(&mut self, fusion: &mut Fusion) {
        let mut atoms: Vec<AtomId> = fusion.replaced.drain().map(|(a, _)| a).collect();
        atoms.sort_by_key(|a| a.0);
        for atom in atoms {
            self.mol.remove_atom_and_bonds(atom);
        }
    }

    /// Unsaturation and atom order each component needs before fusing.
    fn prepare_components(&mut self, groups: &[NodeId]) -> Result<()> {
        for (i, &group) in groups.iter().enumerate() {
            let ring = self.component(group)?;
            if self.mol.tree.attr(group, "subType") == Some("alkaneStem") {
                self.aromatise_cyclic_alkane(group, ring);
            }
            self.partially_unsaturated_hw(group, ring)?;
            let numbering = self
                .mol
                .tree
                .attr(group, "fusedRingNumbering")
                .map(str::to_string);
            if i + 1 == groups.len() {
                let atoms = self.mol.frag(ring).atoms.clone();
                if atoms.iter().any(|&a| !self.mol.atom(a).in_cycle) {
                    return Err(Error::new(format!(
                        "Only groups composed entirely of ring atoms may be fused, not: {}",
                        self.mol.tree.value(group)
                    )));
                }
                if let Some(numbering) = numbering {
                    let locants: Vec<&str> = numbering.split('/').collect();
                    if locants.len() > atoms.len() {
                        return Err(Error::new("Numbering longer than the ring"));
                    }
                    for (&atom, locant) in atoms.iter().zip(locants) {
                        self.mol.replace_locants(atom, locant);
                    }
                } else {
                    self.mol.sort_atoms_by_locant(ring);
                }
                // The parent's edges are named by letters instead.
                for atom in atoms {
                    self.mol.clear_locants(atom);
                }
            } else if numbering.is_none() {
                self.mol.sort_atoms_by_locant(ring);
            }
        }
        Ok(())
    }

    fn partially_unsaturated_hw(&mut self, group: NodeId, ring: FragId) -> Result<()> {
        let tree = &self.mol.tree;
        if tree.attr(group, "subType") != Some("hantzschWidman")
            || tree.attr(group, "addBond").is_none()
        {
            return Ok(());
        }
        // Only an adjacent unsaturator counts.
        let next = tree
            .next_sibling(group)
            .filter(|&n| tree.name(n) == "unsaturator");
        let Some(unsaturator) = next else {
            return Ok(());
        };
        if tree.attr(unsaturator, "locant").is_some()
            || tree.attr(unsaturator, "value") != Some("2")
        {
            return Ok(());
        }
        self.mol.tree.detach(unsaturator);
        let bonds = self.bonds_to_unsaturate(ring, 2, true, &[]);
        let &bond = bonds
            .first()
            .ok_or_else(|| Error::new("No bond to unsaturate on partially saturated ring"))?;
        let (from, to) = (self.mol.bond(bond).from, self.mol.bond(bond).to);
        self.mol.atom_mut(from).spare_valency = true;
        self.mol.atom_mut(to).spare_valency = true;
        Ok(())
    }

    fn aromatise_cyclic_alkane(&mut self, group: NodeId, ring: FragId) {
        let tree = &self.mol.tree;
        let mut unsaturators = Vec::new();
        let mut next = tree.next_sibling(group);
        while let Some(n) = next
            && tree.name(n) == "unsaturator"
        {
            unsaturators.push(n);
            next = tree.next_sibling(n);
        }
        let value = |n: NodeId| tree.attr(n, "value").and_then(|v| v.parse::<i32>().ok());
        let bare = |n: NodeId| tree.attr(n, "locant").is_none();
        let conjugated = match unsaturators[..] {
            [] => true,
            [a] => value(a) == Some(2) && bare(a),
            [a, b] => value(a) == Some(1) && value(b) == Some(2) && bare(b),
            _ => false,
        };
        if conjugated {
            for unsaturator in unsaturators {
                self.mol.tree.detach(unsaturator);
            }
            for atom in self.mol.frag(ring).atoms.clone() {
                self.mol.atom_mut(atom).spare_valency = true;
            }
        }
    }

    fn multi_parent_system(
        &mut self,
        fusion: &mut Fusion,
        parents: &[FragId],
        names: &[NodeId],
        components: &mut Vec<FragId>,
    ) -> Result<usize> {
        let mut after = names.len();
        if parents.len() < 2 {
            return Ok(after);
        }
        let mut level = 0;
        let mut previous = parents.to_vec();
        while after > 0 {
            if previous.len() == 1 {
                fusion.levels.insert(level, previous[0]);
                break;
            }
            let bracket = names[after - 1];
            if self.mol.tree.name(bracket) != "fusion" {
                return Err(Error::new("Fusion bracket expected"));
            }
            if after < 2 || self.mol.tree.name(names[after - 2]) != "group" {
                return Err(Error::new("Group not found where group expected"));
            }
            let element = names[after - 2];
            after -= 2;
            let next = self.component(element)?;
            self.relabel_for_level(next, level);
            let mut multiplier = 1;
            if let Some((node, count)) = self.multiplier_before(element)? {
                multiplier = count;
                self.mol.tree.detach(node);
            }
            let mut copies = vec![next];
            for j in 1..multiplier {
                let copy = self.mol.copy_fragment(next, 0)?;
                self.relabel_for_level(copy, j);
                copies.push(copy);
            }
            level += multiplier;
            if multiplier > 1 && multiplier != previous.len() {
                return Err(Error::new("Number of components and parents differ"));
            }
            let text = self.bracket_text(bracket)?;
            let descriptors: Vec<String> = [';', ':', ',']
                .into_iter()
                .map(|c| split(&text, c))
                .find(|p| p.len() > 1)
                .ok_or_else(malformed_bracket)?
                .into_iter()
                .map(str::to_string)
                .collect();
            if descriptors.len() != previous.len() {
                return Err(malformed_bracket());
            }
            for (j, descriptor) in descriptors.iter().enumerate() {
                let component = if multiplier > 1 { copies[j] } else { next };
                let parent = previous[j];
                if split(descriptor, ':').len() <= 1 {
                    let (numbers, letters) = numbers_and_letters(descriptor);
                    let mut text = descriptor.to_string();
                    if !letters.is_empty() {
                        let primes = count_primes(&letters);
                        let bare = letters.replace('\'', "");
                        text = if numbers.is_empty() {
                            bare
                        } else {
                            format!("{numbers}-{bare}")
                        };
                        if primes != j {
                            return Err(Error::new("Incorrect number of primes"));
                        }
                    }
                    self.simple_fusion(fusion, Some(&text), component, parent)?;
                } else {
                    self.higher_order_fusion(fusion, descriptor, component, parent)?;
                }
            }
            components.extend(&copies);
            previous = copies;
        }
        if previous.len() != 1 {
            return Err(Error::new("Incomplete multiparent fused ring system"));
        }
        Ok(after)
    }

    /// `benzo` without a bracket is fused to the next component first.
    fn benzo_fusions(&mut self, fusion: &mut Fusion) -> Result<()> {
        let mut i = fusion.groups.len().saturating_sub(1);
        while i > 0 {
            i -= 1;
            let group = fusion.groups[i];
            let tree = &self.mol.tree;
            if !matches!(tree.value(group).as_str(), "benz" | "benzo")
                || tree
                    .next_sibling(group)
                    .is_some_and(|n| tree.name(n) == "fusion")
            {
                continue;
            }
            let free = tree.previous_sibling(group).is_none_or(|p| {
                tree.name(p) != "multiplier" || tree.attr(p, "type") == Some("group")
            });
            if !free {
                continue;
            }
            let parent_element = fusion.groups[i + 1];
            let benzene = self.component(group)?;
            let parent = self.component(parent_element)?;
            self.simple_fusion(fusion, None, benzene, parent)?;
            self.mol.incorporate(benzene, parent)?;
            self.remove_merged_atoms(fusion);
            self.mol.number_fused_ring(parent)?;
            self.benzo_heteroatoms(group, parent)?;
            self.mol.tree.detach(group);
            fusion.groups.remove(i);
        }
        Ok(())
    }

    /// Locants before `benzo` may move the heteroatoms, as in
    /// `1,3-benzodioxole`.
    fn benzo_heteroatoms(&mut self, benzo: NodeId, ring: FragId) -> Result<()> {
        let tree = &self.mol.tree;
        let Some(element) = tree.previous_sibling(benzo) else {
            return Ok(());
        };
        if tree.name(element) != "locant" {
            return Ok(());
        }
        let value = tree.value(element);
        let locants = split(&value, ',');
        let parent = tree.parent(benzo).ok_or_else(malformed_bracket)?;
        if !locants.iter().all(|l| is_numeric_fusion_locant(l)) {
            return Ok(());
        }
        // Suffixes without locants take them in preference.
        let unlocanted = tree
            .children_named(parent, "suffix")
            .iter()
            .filter(|&&s| tree.attr(s, "locant").is_none())
            .count();
        if locants.len() == unlocanted {
            return Ok(());
        }
        let carbon = valency::atomic_number("C").unwrap_or(6);
        let hetero: Vec<(AtomId, u8)> = self
            .mol
            .frag(ring)
            .atoms
            .iter()
            .map(|&a| (a, self.mol.atom(a).element))
            .filter(|&(_, e)| e != carbon)
            .collect();
        if locants.len() != hetero.len() {
            return if locants.len() > 1 {
                Err(Error::new(
                    "Unable to assign all locants to benzo-fused ring",
                ))
            } else {
                Ok(())
            };
        }
        if locants.len() == 1
            && tree.previous_sibling(element).is_none()
            && self.locant_on_potential_root(parent, locants[0])?
        {
            return Ok(());
        }
        for &(atom, _) in &hetero {
            self.mol.atom_mut(atom).element = carbon;
        }
        for (locant, &(_, element_number)) in locants.iter().zip(&hetero) {
            let atom = self.mol.require_locant(ring, locant)?;
            self.mol.atom_mut(atom).element = element_number;
        }
        self.mol.tree.detach(element);
        Ok(())
    }

    fn simple_fusion(
        &mut self,
        fusion: &mut Fusion,
        descriptor: Option<&str>,
        child: FragId,
        parent: FragId,
    ) -> Result<()> {
        let mut numbers: Option<Vec<String>> = None;
        let mut letters: Option<Vec<char>> = None;
        if let Some(descriptor) = descriptor {
            match split(descriptor, '-')[..] {
                [a, b] => {
                    numbers = Some(comma_list(a));
                    letters = Some(b.chars().collect());
                }
                [a, ..] if a.contains(',') => numbers = Some(comma_list(a)),
                [a, ..] => letters = Some(a.chars().collect()),
                [] => {}
            }
        }
        let mut edge = 1;
        if let Some(numbers) = &numbers {
            if numbers.len() <= 1 {
                return Err(Error::new("Fusion needs at least two numerical locants"));
            }
            edge = numbers.len() - 1;
        } else if let Some(letters) = &letters {
            edge = letters.len();
        }
        if numbers.is_none() {
            numbers = self.possible_numerical_locants(child, edge)?;
        }
        if letters.is_none() {
            letters = self.possible_letters(parent, edge);
        }
        let (Some(numbers), Some(letters)) = (numbers, letters) else {
            return Err(Error::new("Unable to find bond to form fused ring system"));
        };
        let child_atoms = self
            .atoms_to_fuse(child, &numbers, Some(letters.len() + 1))?
            .ok_or_else(malformed_bracket)?;
        let peripheral = self.peripheral_atoms(parent)?;
        let start = letters
            .first()
            .and_then(|&c| (c as u32).checked_sub('a' as u32))
            .map(|i| i as usize)
            .filter(|&i| i < peripheral.len())
            .ok_or_else(malformed_bracket)?;
        let parent_atoms = (0..=letters.len())
            .map(|i| peripheral[(start + i) % peripheral.len()])
            .collect();
        self.fuse(fusion, child_atoms, parent_atoms)
    }

    fn higher_order_fusion(
        &mut self,
        fusion: &mut Fusion,
        descriptor: &str,
        child: FragId,
        parent: FragId,
    ) -> Result<()> {
        let [of_child, of_parent] = split(descriptor, ':')[..] else {
            return Err(malformed_bracket());
        };
        self.higher_order(
            fusion,
            child,
            parent,
            &comma_list(of_child),
            &comma_list(of_parent),
        )
    }

    fn higher_order(
        &mut self,
        fusion: &mut Fusion,
        child: FragId,
        parent: FragId,
        of_child: &[String],
        of_parent: &[String],
    ) -> Result<()> {
        let child_atoms = self
            .atoms_to_fuse(child, of_child, None)?
            .ok_or_else(malformed_bracket)?;
        let parent_atoms = self
            .atoms_to_fuse(parent, of_parent, Some(child_atoms.len()))?
            .ok_or_else(malformed_bracket)?;
        self.fuse(fusion, child_atoms, parent_atoms)
    }

    /// The atoms up to the last neighbour of the first, which go round the
    /// outside of the ring.
    fn peripheral_atoms(&self, ring: FragId) -> Result<Vec<AtomId>> {
        let atoms = &self.mol.frag(ring).atoms;
        let &first = atoms.first().ok_or_else(malformed_bracket)?;
        let end = self
            .mol
            .neighbours(first)
            .into_iter()
            .filter_map(|n| atoms.iter().position(|&a| a == n))
            .filter(|&i| i != 1)
            .min()
            .ok_or_else(malformed_bracket)?;
        Ok(atoms[..=end].to_vec())
    }

    fn possible_letters(&self, ring: FragId, edge: usize) -> Option<Vec<char>> {
        let atoms = &self.mol.frag(ring).atoms;
        let n = atoms.len();
        let carbon = valency::atomic_number("C")?;
        let mut run: Vec<usize> = Vec::new();
        for step in 0..=n {
            let index = (2 * n).checked_sub(1 + step)? % n;
            let atom = atoms[index];
            let a = self.mol.atom(atom);
            if a.element == carbon
                && a.bonds.len() == 2
                && (run.is_empty() || self.mol.neighbours(atom).contains(&atoms[(index + 1) % n]))
            {
                run.push(index);
                if run.len() == edge + 1 {
                    run.reverse();
                    return run[..edge]
                        .iter()
                        .map(|&i| u32::try_from(i).ok().and_then(|i| char::from_u32(97 + i)))
                        .collect();
                }
            } else {
                run.clear();
            }
        }
        None
    }

    fn possible_numerical_locants(&self, ring: FragId, edge: usize) -> Result<Option<Vec<String>>> {
        let atoms = &self.mol.frag(ring).atoms;
        let n = atoms.len();
        let carbon = valency::atomic_number("C").unwrap_or(6);
        let mut run: Vec<String> = Vec::new();
        for step in 0..=n {
            if n == 0 {
                break;
            }
            let index = step % n;
            let atom = atoms[index];
            let a = self.mol.atom(atom);
            if a.element == carbon
                && a.bonds.len() == 2
                && (run.is_empty()
                    || self
                        .mol
                        .neighbours(atom)
                        .contains(&atoms[(index + n - 1) % n]))
            {
                let locant = a.locants().first().ok_or_else(malformed_bracket)?;
                run.push(locant.clone());
                if run.len() == edge + 1 {
                    return Ok(Some(run));
                }
            } else {
                run.clear();
            }
        }
        Ok(None)
    }

    fn atoms_to_fuse(
        &self,
        ring: FragId,
        locants: &[String],
        expected: Option<usize>,
    ) -> Result<Option<Vec<AtomId>>> {
        let peripheral = self.peripheral_atoms(ring)?;
        let n = peripheral.len();
        let atom_of = |locant: &String| self.mol.require_locant(ring, locant);
        let index_of = |locant: &String| -> Result<usize> {
            let atom = atom_of(locant)?;
            peripheral.iter().position(|&a| a == atom).ok_or_else(|| {
                Error::new(format!("{locant} refers to an atom that is not peripheral"))
            })
        };
        let first = index_of(locants.first().ok_or_else(malformed_bracket)?)?;
        let last = index_of(locants.last().ok_or_else(malformed_bracket)?)?;
        let inner = locants
            .get(1..locants.len().saturating_sub(1))
            .unwrap_or_default()
            .iter()
            .map(atom_of)
            .collect::<Result<Vec<_>>>()?;
        let holds_inner = |found: &[AtomId]| inner.iter().all(|a| found.contains(a));
        let ascending: Vec<AtomId> = (0..=(last + n - first) % n)
            .map(|i| peripheral[(first + i) % n])
            .collect();
        let mut fused = None;
        if expected.is_none_or(|e| e == ascending.len()) && holds_inner(&ascending) {
            fused = Some(ascending);
        }
        if fused.is_none() || expected.is_none() {
            let descending: Vec<AtomId> = (0..=(first + n - last) % n)
                .map(|i| peripheral[(first + n - i) % n])
                .collect();
            if expected.is_none_or(|e| e == descending.len()) && holds_inner(&descending) {
                match &fused {
                    Some(up) if expected.is_none() => {
                        if descending.len() < up.len() {
                            fused = Some(descending);
                        }
                    }
                    _ => fused = Some(descending),
                }
            }
        }
        Ok(fused)
    }

    /// Bond the parent's atoms to the child's neighbours and the other way
    /// round, and mark the child's atoms for removal.
    fn fuse(
        &mut self,
        fusion: &mut Fusion,
        mut child: Vec<AtomId>,
        mut parent: Vec<AtomId>,
    ) -> Result<()> {
        if parent.len() != child.len() {
            return Err(Error::new(
                "Problem with fusion descriptors: parent and child atom counts differ",
            ));
        }
        for atoms in [&mut parent, &mut child] {
            for atom in atoms.iter_mut() {
                if let Some(&replacement) = fusion.replaced.get(atom) {
                    *atom = replacement;
                }
            }
        }
        for (&p, &c) in parent.iter().zip(&child) {
            if self.mol.atom(c).spare_valency {
                self.mol.atom_mut(p).spare_valency = true;
            }
            if self.mol.atom(p).element != self.mol.atom(c).element {
                return Err(Error::new(
                    "Invalid fusion descriptor: heteroatom is not in both components",
                ));
            }
            fusion.replaced.insert(c, p);
        }
        let mut edge = Vec::new();
        for atoms in [&child, &parent] {
            for pair in atoms.windows(2) {
                edge.push(
                    self.mol
                        .bond_between(pair[0], pair[1])
                        .ok_or_else(malformed_bracket)?,
                );
            }
        }
        let others = |state: &Self, atoms: &[AtomId]| {
            let mut bonds = Vec::new();
            for &atom in atoms {
                for &bond in &state.mol.atom(atom).bonds {
                    if !edge.contains(&bond) && !bonds.contains(&bond) {
                        bonds.push(bond);
                    }
                }
            }
            bonds
        };
        let to_parent = others(self, &child);
        let to_child = others(self, &parent);
        let swap = |atom: AtomId, from: &[AtomId], to: &[AtomId]| {
            from.iter().position(|&a| a == atom).map_or(atom, |i| to[i])
        };
        for bond in to_parent {
            let (from, to) = (self.mol.bond(bond).from, self.mol.bond(bond).to);
            self.mol
                .create_bond(swap(from, &child, &parent), swap(to, &child, &parent), 1)?;
        }
        for bond in to_child {
            let (from, to) = (self.mol.bond(bond).from, self.mol.bond(bond).to);
            let (from, to) = (swap(from, &parent, &child), swap(to, &parent, &child));
            let on = if child.contains(&from) { from } else { to };
            self.mol.create_one_sided_bond(from, to, on);
        }
        Ok(())
    }
}
