//! Joining the fragments of a word together (`StructureBuildingMethods`).

mod additive;
mod features;
mod multiplicative;
mod oxo_rules;
mod phenone;
mod results;
mod scope;
mod stoichiometry;
mod substitution;
mod word_rules;

pub(super) use results::BuildResults;

use super::Error;
use super::build_state::BuildState;
use super::chem::{AtomId, FragId};
use super::tree::{NodeId, Tree};

pub(crate) type Result<T> = std::result::Result<T, Error>;

pub(crate) fn missing() -> Error {
    Error::new("Missing element while building the structure")
}

pub(super) fn parts(tree: &Tree, element: NodeId) -> Vec<NodeId> {
    tree.children(element)
        .iter()
        .copied()
        .filter(|&c| matches!(tree.name(c), "bracket" | "substituent" | "root"))
        .collect()
}

fn check_word_or_bracket(tree: &Tree, word: NodeId) -> Result<()> {
    if matches!(tree.name(word), "word" | "bracket") {
        Ok(())
    } else {
        Err(Error::new("A word or bracket is the expected input"))
    }
}

impl BuildState {
    /// The group a substituent, root or bracket attaches through.
    pub(super) fn attaching_group(&self, element: NodeId) -> Result<NodeId> {
        let tree = &self.mol.tree;
        if tree.name(element) == "bracket" {
            self.right_most_group(element)
        } else {
            tree.first_child_named(element, "group").ok_or_else(missing)
        }
    }

    pub(super) fn right_most_group(&self, element: NodeId) -> Result<NodeId> {
        let tree = &self.mol.tree;
        let mut current = element;
        while matches!(tree.name(current), "word" | "bracket") {
            current = *parts(tree, current).last().ok_or_else(missing)?;
        }
        tree.children_named(current, "group")
            .last()
            .copied()
            .ok_or_else(missing)
    }

    pub(super) fn has_attr(&self, element: NodeId, name: &str) -> bool {
        self.mol.tree.attr(element, name).is_some()
    }

    pub(super) fn resolved(&self, group: NodeId) -> bool {
        self.has_attr(group, "resolved")
    }

    pub(super) fn mark_resolved(&mut self, group: NodeId) {
        self.mol.tree.set_attr(group, "resolved", "yes");
    }

    pub(super) fn group_name(&self, frag: FragId) -> String {
        self.mol.tree.value(self.mol.frag(frag).token)
    }

    pub(super) fn frag_of(&self, atom: AtomId) -> FragId {
        self.mol.atom(atom).frag
    }

    pub(crate) fn resolve_word_or_bracket(&mut self, word: NodeId) -> Result<()> {
        let tree = &self.mol.tree;
        if tree.name(word) == "wordRule" {
            return Ok(()); // already resolved
        }
        check_word_or_bracket(tree, word)?;
        self.resolve_locanted(word)?;
        self.resolve_unlocanted(word)?;
        let tree = &self.mol.tree;
        for name in ["bracket", "substituent", "root"] {
            for element in tree.descendants_named(word, name) {
                if tree.attr(element, "multiplier").is_some() {
                    return Err(Error::new(format!("Multiplier on {name} was never used")));
                }
            }
        }
        let groups = tree.descendants_named(word, "group");
        for (i, &group) in groups.iter().enumerate() {
            if i + 1 != groups.len() && !self.resolved(group) {
                return Err(Error::new(format!(
                    "Bond was not made from {}",
                    tree.value(group)
                )));
            }
        }
        Ok(())
    }

    fn resolve_locanted(&mut self, word: NodeId) -> Result<()> {
        check_word_or_bracket(&self.mol.tree, word)?;
        for &element in parts(&self.mol.tree, word).iter().rev() {
            if self.mol.tree.name(element) == "bracket" {
                self.resolve_locanted(element)?;
                if self.can_substitute(element) {
                    self.additive_operations(element)?;
                    self.locanted_substitution(element)?;
                }
            } else {
                self.resolve_locanted_features(element)?;
                if self.can_substitute(element) {
                    self.additive_operations(element)?;
                    self.locanted_substitution(element)?;
                }
            }
        }
        Ok(())
    }

    pub(super) fn resolve_unlocanted(&mut self, word: NodeId) -> Result<()> {
        check_word_or_bracket(&self.mol.tree, word)?;
        for &element in parts(&self.mol.tree, word).iter().rev() {
            if self.mol.tree.name(element) == "bracket" {
                self.resolve_unlocanted(element)?;
                if self.can_substitute(element) {
                    self.unlocanted_substitution(element)?;
                }
            } else {
                let substitutes = self.can_substitute(element);
                self.resolve_unlocanted_features(element)?;
                if substitutes {
                    self.unlocanted_substitution(element)?;
                }
            }
        }
        Ok(())
    }
}
