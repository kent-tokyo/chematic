//! Which groups a substituent can reach.

use super::super::build_state::BuildState;
use super::super::chem::{AtomId, FragId};
use super::super::fragment_tools::{count_primes, is_numeric_locant};
use super::super::tree::NodeId;
use super::{Result, missing, parts};

impl BuildState {
    pub(crate) fn can_substitute(&self, element: NodeId) -> bool {
        let tree = &self.mol.tree;
        let Some(parent) = tree.parent(element) else {
            return false;
        };
        let children = tree.children(parent);
        let after = children
            .iter()
            .position(|&c| c == element)
            .map_or(0, |i| i + 1);
        children[after..].iter().any(|&c| tree.name(c) != "hyphen")
    }

    /// Candidate parent groups after `start`, the likely ones and the ones
    /// inside brackets or locanted substituents.
    pub(super) fn alternative_groups(&self, start: NodeId) -> (Vec<NodeId>, Vec<NodeId>) {
        let tree = &self.mol.tree;
        let (mut likely, mut unlikely) = (Vec::new(), Vec::new());
        let Some(parent) = tree.parent(start) else {
            return (likely, unlikely);
        };
        let mut stack = vec![(parent, false)];
        let mut first = true;
        while let Some((current, doubtful)) = stack.pop() {
            if tree.name(current) == "group" {
                if doubtful {
                    unlikely.push(current);
                } else {
                    likely.push(current);
                }
                continue;
            }
            let children = tree.children(current);
            let start_at = children.iter().position(|&c| c == start);
            for part in parts(tree, current) {
                if (first && children.iter().position(|&c| c == part) <= start_at)
                    || tree.attr(part, "multiplier").is_some()
                {
                    continue;
                }
                if tree.name(part) == "bracket" {
                    let explicit = tree.attr(part, "type") != Some("implicit");
                    stack.push((part, doubtful || explicit));
                } else if let Some(group) = tree.first_child_named(part, "group") {
                    stack.push((group, doubtful || tree.attr(part, "locant").is_some()));
                }
            }
            first = false;
        }
        (likely, unlikely)
    }

    pub(crate) fn alternative_fragments(&self, start: NodeId) -> Result<Vec<FragId>> {
        let (likely, unlikely) = self.alternative_groups(start);
        likely
            .into_iter()
            .chain(unlikely)
            .map(|g| self.mol.group_frag(g))
            .collect()
    }

    /// The atom `locant` refers to, searching outwards from `substituent`.
    pub(crate) fn substitution_target(
        &self,
        substituent: NodeId,
        locant: &str,
    ) -> Result<Option<AtomId>> {
        self.substitution_target_with(substituent, locant, |frag, label| {
            self.mol.atom_by_locant(frag, label)
        })
    }

    // A phenone can have two numbering schemes. Both must search the same scope.
    pub(super) fn substitution_target_with(
        &self,
        substituent: NodeId,
        locant: &str,
        lookup: impl Fn(FragId, &str) -> Option<AtomId>,
    ) -> Result<Option<AtomId>> {
        if let Some(found) = self.atom_in_scope(substituent, locant, &lookup)? {
            return Ok(Some(found));
        }
        match self.bracketed_primed_locant(substituent, locant) {
            Some(shorter) => self.atom_in_scope(substituent, &shorter, &lookup),
            None => Ok(None),
        }
    }

    /// `4'` inside one level of brackets may mean `4`.
    fn bracketed_primed_locant(&self, element: NodeId, locant: &str) -> Option<String> {
        let primes = count_primes(locant);
        if primes == 0 {
            return None;
        }
        let tree = &self.mol.tree;
        let mut depth = 0;
        let mut parent = tree.parent(element);
        while let Some(p) = parent
            && tree.name(p) == "bracket"
        {
            if tree.attr(p, "type") != Some("implicit") {
                depth += 1;
            }
            parent = tree.parent(p);
        }
        (depth == primes).then(|| locant[..locant.len() - primes].to_string())
    }

    fn implicit_unlocanted(&self, element: NodeId) -> bool {
        let tree = &self.mol.tree;
        tree.name(element) == "bracket"
            && tree.attr(element, "type") == Some("implicit")
            && tree.attr(element, "locant").is_none()
    }

    fn through_implicit_brackets(&self, bracket: NodeId) -> Vec<NodeId> {
        let mut found = Vec::new();
        for &child in self.mol.tree.children(bracket) {
            if self.implicit_unlocanted(child) {
                found.extend(self.through_implicit_brackets(child));
            } else {
                found.push(child);
            }
        }
        found
    }

    fn atom_in_scope(
        &self,
        start: NodeId,
        locant: &str,
        lookup: &impl Fn(FragId, &str) -> Option<AtomId>,
    ) -> Result<Option<AtomId>> {
        let tree = &self.mol.tree;
        let parent = tree.parent(start).ok_or_else(missing)?;
        let mut stack = std::collections::VecDeque::from([parent]);
        let mut first = true;
        // Methyl and the like: no locant is expected there, so try it last.
        let mut mononuclear = None;
        while let Some(current) = stack.pop_back() {
            if matches!(tree.name(current), "substituent" | "root") {
                let group = tree
                    .first_child_named(current, "group")
                    .ok_or_else(missing)?;
                let frag = self.mol.group_frag(group)?;
                if mononuclear.is_some() && tree.attr(current, "locant").is_some() {
                    return Ok(mononuclear);
                }
                if let Some(atom) = lookup(frag, locant) {
                    if locant == "1" && self.mol.frag(frag).atoms.len() == 1 {
                        mononuclear = mononuclear.or(Some(atom));
                    } else {
                        return Ok(Some(atom));
                    }
                }
                continue;
            } else if mononuclear.is_some() {
                return Ok(mononuclear);
            }
            let children = tree.children(current);
            let start_at = children.iter().position(|&c| c == start);
            let numeric = is_numeric_locant(locant);
            let mut bracketed = Vec::new();
            let mut try_first = None;
            // On the first level only what follows the start counts, the
            // element right after it first.
            let mut take = |element: NodeId, stack: &mut std::collections::VecDeque<NodeId>| {
                if first && try_first.is_none() && numeric && tree.attr(element, "locant").is_none()
                {
                    try_first = Some(element);
                } else {
                    stack.push_back(element);
                }
            };
            for part in parts(tree, current) {
                if (first && children.iter().position(|&c| c == part) <= start_at)
                    || tree.attr(part, "multiplier").is_some()
                {
                    continue;
                }
                if tree.name(part) != "bracket" {
                    take(part, &mut stack);
                } else if self.implicit_unlocanted(part) {
                    for inner in self.through_implicit_brackets(part) {
                        if tree.name(inner) == "bracket" {
                            bracketed.push(inner);
                        } else {
                            take(inner, &mut stack);
                        }
                    }
                } else {
                    bracketed.push(part);
                }
            }
            if let Some(element) = try_first {
                stack.push_back(element);
            }
            first = false;
            for &element in bracketed.iter().rev() {
                stack.push_front(element);
            }
        }
        Ok(mononuclear)
    }
}
