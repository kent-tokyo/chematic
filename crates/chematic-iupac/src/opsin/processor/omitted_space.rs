//! `WordRulesOmittedSpaceCorrector`: names such as "ethylmethyl ketone" or
//! "phenylacetate" that leave out a space.

use std::collections::HashSet;

use crate::opsin::Error;
use crate::opsin::build_state::BuildState;
use crate::opsin::builder::{Result, missing};
use crate::opsin::chem::FragId;
use crate::opsin::stereo::Analyser;
use crate::opsin::tree::NodeId;

const CARBON: u8 = 6;
const SILICON: u8 = 14;

impl BuildState {
    pub(crate) fn correct_omitted_spaces(&mut self) -> Result<()> {
        for rule in self.mol.tree.descendants_named(NodeId::ROOT, "wordRule") {
            match self.mol.tree.attr(rule, "wordRule") {
                Some("divalentFunctionalGroup") => self.split_divalent_substituents(rule)?,
                Some("simple") => self.split_ester(rule)?,
                _ => {}
            }
        }
        Ok(())
    }

    fn right_most_frag(&self, element: NodeId) -> Result<FragId> {
        self.mol.group_frag(self.right_most_group(element)?)
    }

    fn single_monovalent_radical(&self, frag: FragId) -> bool {
        match self.mol.frag(frag).out_atoms.as_slice() {
            [out] => {
                out.valency == 1 && matches!(self.mol.atom(out.atom).element, CARBON | SILICON)
            }
            _ => false,
        }
    }

    fn new_substituent_word(&mut self, content: &[NodeId]) -> NodeId {
        let word = self.mol.tree.create("word", "");
        self.mol.tree.set_attr(word, "type", "substituent");
        for &element in content {
            self.mol.tree.detach(element);
            self.mol.tree.add_child(word, element);
        }
        word
    }

    fn multiplier_of(&self, element: NodeId) -> Result<Option<usize>> {
        self.mol
            .tree
            .attr(element, "multiplier")
            .map(|m| {
                m.parse()
                    .map_err(|_| Error::new("Unreadable multiplier value"))
            })
            .transpose()
    }

    /// "ethylmethyl ketone" most likely means "ethyl methyl ketone".
    fn split_divalent_substituents(&mut self, rule: NodeId) -> Result<()> {
        let tree = &self.mol.tree;
        let words: Vec<NodeId> = tree
            .children_named(rule, "word")
            .into_iter()
            .filter(|&w| tree.attr(w, "type") == Some("substituent"))
            .collect();
        let [word] = words[..] else {
            return Ok(());
        };
        let children: Vec<NodeId> = tree
            .children(word)
            .iter()
            .copied()
            .filter(|&c| matches!(tree.name(c), "substituent" | "bracket"))
            .collect();
        let [first, second] = children[..] else {
            return Ok(());
        };
        if tree.attr(first, "locant").is_some() || tree.attr(first, "multiplier").is_some() {
            return Ok(());
        }
        if self.single_monovalent_radical(self.right_most_frag(first)?) {
            let new = self.new_substituent_word(&[second]);
            self.mol.tree.insert_after(word, new);
        }
        Ok(())
    }

    fn split_ester(&mut self, rule: NodeId) -> Result<()> {
        let tree = &self.mol.tree;
        let [word] = tree.children_named(rule, "word")[..] else {
            return Ok(());
        };
        if !ends_like_ester(tree.attr(rule, "value").unwrap_or("")) {
            return Ok(());
        }
        let children: Vec<NodeId> = tree
            .children(word)
            .iter()
            .copied()
            .filter(|&c| matches!(tree.name(c), "substituent" | "bracket" | "root"))
            .collect();
        let Some((&root, substituents)) = children.split_last() else {
            return Ok(());
        };
        let Some(&first) = substituents.first() else {
            return Ok(());
        };
        let root_group = self.right_most_group(root)?;
        let root_frag = self.mol.group_frag(root_group)?;
        let root_multiplier = self.multiplier_of(root)?.unwrap_or(1);
        let functional = self.mol.frag(root_frag).functional_atoms.len() * root_multiplier;
        let count = substituents.len();
        if functional == 0 || (count == 1 && root_multiplier > 1) {
            return Ok(());
        }
        if !self.can_form_ester(first, functional)? {
            if self.mol.tree.attr(first, "locant").is_none() {
                return Ok(());
            }
            let unlocanted =
                (1..count).find(|&i| self.mol.tree.attr(substituents[i], "locant").is_none());
            if let Some(last) = unlocanted
                && self.can_form_ester(substituents[last], 1)?
                && self.ester_split_ambiguous(root_frag, None)?
            {
                self.split_into_ester(rule, &substituents[..=last])?;
            }
            return Ok(());
        }
        if self.should_split_off(first, substituents, root_group, root_multiplier)? {
            self.split_into_ester(rule, &[first])?;
        }
        Ok(())
    }
    /// Whether the first of `substituents` is better read as an ester group.
    fn should_split_off(
        &mut self,
        first: NodeId,
        substituents: &[NodeId],
        root_group: NodeId,
        root_multiplier: usize,
    ) -> Result<bool> {
        let root_frag = self.mol.group_frag(root_group)?;
        let count = substituents.len();
        let multiplier = self.multiplier_of(first)?;
        let split = self.ester_preferred(first, multiplier, root_group, count)?
            || (count > 1
                && (substituents[1..]
                    .iter()
                    .all(|&s| self.mol.tree.attr(s, "locant").is_some())
                    || self.too_few_hydrogens(substituents, root_frag, root_multiplier)?))
            || ((count == 1 || root_multiplier > 1)
                && self.ester_split_ambiguous(root_frag, multiplier)?);
        Ok(split)
    }

    fn can_form_ester(&self, element: NodeId, functional: usize) -> Result<bool> {
        if self.mol.tree.attr(element, "locant").is_some()
            || !self.single_monovalent_radical(self.right_most_frag(element)?)
        {
            return Ok(false);
        }
        Ok(self.multiplier_of(element)?.is_none_or(|m| m <= functional))
    }

    /// One entry for each hydrogen a substituent could replace.
    fn hydrogen_positions(&self, frag: FragId) -> Vec<crate::opsin::chem::AtomId> {
        let mut positions = Vec::new();
        for &atom in &self.mol.frag(frag).atoms {
            if self.mol.is_characteristic_atom(atom) {
                continue;
            }
            let a = self.mol.atom(atom);
            let current =
                self.mol.incoming_valency(atom) + i32::from(a.spare_valency) + a.out_valency;
            for _ in current..self.mol.valency(atom, true) {
                positions.push(atom);
            }
        }
        positions
    }

    fn out_valency_total(&self, frag: FragId) -> i64 {
        self.mol
            .frag(frag)
            .out_atoms
            .iter()
            .map(|o| i64::from(o.valency))
            .sum()
    }

    fn too_few_hydrogens(
        &self,
        substituents: &[NodeId],
        root: FragId,
        root_multiplier: usize,
    ) -> Result<bool> {
        let needed = |element: NodeId| -> Result<i64> {
            let multiplier = self.multiplier_of(element)?.unwrap_or(1) as i64;
            Ok(self.out_valency_total(self.right_most_frag(element)?) * multiplier)
        };
        let mut left = (self.hydrogen_positions(root).len() * root_multiplier) as i64;
        for &element in &substituents[1..] {
            left -= needed(element)?;
        }
        Ok(left >= 0 && left < needed(substituents[0])?)
    }

    fn ester_preferred(
        &self,
        first: NodeId,
        multiplier: Option<usize>,
        root_group: NodeId,
        count: usize,
    ) -> Result<bool> {
        if multiplier == Some(1) {
            return Ok(true);
        }
        let group = self.right_most_group(first)?;
        let tree = &self.mol.tree;
        let root = tree.parent(root_group).ok_or_else(missing)?;
        let name = tree.value(root);
        if tree.attr(group, "type") == Some("chain")
            && tree.attr(group, "subType") == Some("alkaneStem")
        {
            let substituent = tree.value(tree.parent(group).ok_or_else(missing)?);
            let plain = substituent.strip_suffix('-').unwrap_or(&substituent);
            if plain == format!("{}yl", tree.value(group)) && ends_like_small_acid(&name) {
                return Ok(true);
            }
        }
        Ok((name.ends_with("carbamate") || name.ends_with("carbamat"))
            && count >= 2
            && tree.children_named(NodeId::ROOT, "wordRule").len() == 1)
    }

    fn ester_split_ambiguous(&self, frag: FragId, multiplier: Option<usize>) -> Result<bool> {
        let multiplier = multiplier.unwrap_or(1);
        if multiplier == 1 && self.mol.frag(frag).default_in_atom.is_some() {
            return Ok(false);
        }
        let positions = self.hydrogen_positions(frag);
        if positions.len() == multiplier {
            return Ok(false);
        }
        let analyser = Analyser::new(&self.mol, frag);
        let environments: HashSet<(usize, i32)> = positions
            .iter()
            .map(|&a| (analyser.colour(a), self.mol.atom(a).out_valency))
            .collect();
        Ok(!(environments.len() == 1 && (multiplier == 1 || multiplier + 1 == positions.len())))
    }

    /// Make `content` a word of its own, turning the rule into an ester.
    fn split_into_ester(&mut self, rule: NodeId, content: &[NodeId]) -> Result<()> {
        self.mol.tree.set_attr(rule, "wordRule", "ester");
        let last = *content.last().ok_or_else(missing)?;
        if let Some(&end) = self.mol.tree.children(last).last()
            && self.mol.tree.name(end) == "hyphen"
        {
            self.mol.tree.detach(end);
        }
        let word = self.new_substituent_word(content);
        self.mol.tree.insert_child(rule, 0, word);
        if let [only] = content
            && let Some(multiplier) = self.multiplier_of(*only)?
        {
            self.mol.tree.remove_attr(*only, "multiplier");
            for _ in 1..multiplier.min(100) {
                let copy = self.mol.clone_element(word, 0)?;
                self.mol.tree.insert_after(word, copy);
            }
        }
        Ok(())
    }
}

/// `[ai]te?` before any closing brackets.
fn ends_like_ester(name: &str) -> bool {
    let name = name.trim_end_matches([']', ')', '}']).to_ascii_lowercase();
    ["at", "ate", "it", "ite"].iter().any(|e| name.ends_with(e))
}

/// `.*(form|methan|acet|ethan)[o]?ate?`
fn ends_like_small_acid(name: &str) -> bool {
    let Some(stem) = name.strip_suffix("ate").or_else(|| name.strip_suffix("at")) else {
        return false;
    };
    let stem = stem.strip_suffix('o').unwrap_or(stem);
    ["form", "methan", "acet", "ethan"]
        .iter()
        .any(|e| stem.ends_with(e))
}
