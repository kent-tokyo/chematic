//! Additive operations: two radicals become a bond, as in `ethyleneoxy`.

use super::super::Error;
use super::super::build_state::BuildState;
use super::super::chem::{AtomId, FragId};
use super::super::processor::nav::next_group;
use super::super::tree::NodeId;
use super::{Result, missing, parts};

fn disagreement() -> Error {
    Error::new("Additive bond formation failure: bond order disagreement")
}

impl BuildState {
    fn multiplier_attr(&self, element: NodeId) -> Option<usize> {
        self.mol
            .tree
            .attr(element, "multiplier")
            .and_then(|m| m.parse().ok())
    }

    /// Whether `group`'s fragment is a parent waiting for additive bonds,
    /// with `required` free radicals.
    fn accepts_radicals(&self, frag: FragId, required: usize) -> bool {
        let group = self.mol.frag(frag).token;
        let count = self.mol.frag(frag).out_atoms.len();
        self.has_attr(group, "acceptsAdditiveBonds")
            && self.has_attr(group, "isAMultiRadical")
            && (count >= required || self.resolved(group) && count > required)
    }

    fn radical_atom_is_full(&self, frag: FragId) -> Result<bool> {
        let out = self.mol.frag(frag).out_atoms.first().ok_or_else(missing)?;
        Ok(self.substitutable_hydrogen_count(out.atom) == 0)
    }

    pub(super) fn additive_operations(&mut self, element: NodeId) -> Result<()> {
        // Additive nomenclature does not use locants.
        if self.has_attr(element, "locant") {
            return Ok(());
        }
        let group = self.attaching_group(element)?;
        if self.resolved(group) {
            return Ok(());
        }
        let frag = self.mol.group_frag(group)?;
        let out_count = self.mol.frag(frag).out_atoms.len();
        if out_count == 0 {
            return Ok(());
        }
        let Some(own_multiplier) = self.multiplier_attr(element) else {
            return self.additive_single(element, group, frag, out_count);
        };
        // dimethoxyphosphoryl
        let siblings = self.alternative_fragments(element)?;
        let valency = self.mol.frag(frag).out_atoms[out_count - 1].valency;
        self.bond_to_sibling(
            &siblings,
            frag,
            group,
            valency,
            own_multiplier,
            Some(element),
        )
    }

    fn additive_single(
        &mut self,
        element: NodeId,
        group: NodeId,
        frag: FragId,
        out_count: usize,
    ) -> Result<()> {
        let tree = &self.mol.tree;
        let next = tree.next_sibling(element).ok_or_else(missing)?;
        let first_valency = self.mol.frag(frag).out_atoms[0].valency;
        if let Some(multiplier) = self.multiplier_attr(next)
            && (out_count >= multiplier
                || out_count == 1 && usize::try_from(first_valency) == Ok(multiplier))
            && self.has_root_or_multiradical(next)?
        {
            // 4,4'-(benzylidene)dianiline
            if out_count == 1 {
                self.mol.split_out_atom(frag, 0);
            }
            return self.multiplicative_operations(group, next);
        }
        if self.has_attr(group, "isAMultiRadical") {
            return self.bond_to_next_multiradical(element, group, frag);
        }
        // chlorocarbonyl, hydroxy(sulfanyl)phosphoryl
        let siblings = self.alternative_fragments(element)?;
        let valency = self.mol.frag(frag).out_atoms[out_count - 1].valency;
        self.bond_to_sibling(&siblings, frag, group, valency, 1, None)
    }

    fn bond_to_sibling(
        &mut self,
        siblings: &[FragId],
        frag: FragId,
        group: NodeId,
        valency: i32,
        required: usize,
        multiplied: Option<NodeId>,
    ) -> Result<()> {
        let Some(&nearest) = siblings.last() else {
            return Ok(());
        };
        // Without a multiplier one radical is enough, but two must be there
        // unless the parent has already been used.
        let fits = |state: &Self, parent: FragId| {
            if multiplied.is_some() {
                state.accepts_radicals(parent, required)
            } else {
                let token = state.mol.frag(parent).token;
                let count = state.mol.frag(parent).out_atoms.len();
                state.has_attr(token, "acceptsAdditiveBonds")
                    && state.has_attr(token, "isAMultiRadical")
                    && (count > 1 || state.resolved(token) && count >= 1)
            }
        };
        let join = |state: &mut Self, parent: FragId| {
            state.mark_resolved(group);
            match multiplied {
                Some(element) => state.multiply_out_and_add(element, parent),
                None => state.join_additively(frag, parent),
            }
        };
        if fits(self, nearest) && self.radical_atom_is_full(nearest)? {
            join(self, nearest)?;
        }
        if self.resolved(group) {
            return Ok(());
        }
        for &other in &siblings[..siblings.len() - 1] {
            if fits(self, other) {
                if self.radical_atom_is_full(other)? {
                    join(self, other)?;
                }
                break;
            }
            if !self.mol.substitutable_atoms(other, valency).is_empty() {
                break;
            }
        }
        Ok(())
    }

    fn levels_to_word(&self, element: NodeId) -> usize {
        let tree = &self.mol.tree;
        let mut count = 0;
        let mut current = Some(element);
        while let Some(node) = current
            && tree.name(node) != "word"
        {
            current = tree.parent(node);
            count += 1;
        }
        count
    }

    fn bond_to_next_multiradical(
        &mut self,
        element: NodeId,
        group: NodeId,
        frag: FragId,
    ) -> Result<()> {
        let Some(next) = self.next_multivalent_fragment(element)? else {
            return Ok(());
        };
        let next_token = self.mol.frag(next).token;
        let tree = &self.mol.tree;
        let parent = tree.parent(next_token).ok_or_else(missing)?;
        // In polymers imino is only a linker.
        if self.word_rule != "polymer" {
            if self.has_attr(next_token, "iminoLike") {
                let adjacent = next_group(tree, element)
                    .map(|g| self.mol.group_frag(g))
                    .transpose()?;
                if Some(next) != adjacent
                    && (self.can_substitute(parent)
                        || tree.parent(parent).is_some_and(|p| self.can_substitute(p)))
                {
                    return Ok(());
                }
            }
            // imino substitutes in ((chloroimino)ethylene)dibenzene
            if self.has_attr(group, "iminoLike")
                && self.levels_to_word(group) > self.levels_to_word(next_token)
            {
                return Ok(());
            }
        }
        if self.has_attr(parent, "multiplier") {
            return Err(Error::new(
                "Attempted to form additive bond to a multiplied component",
            ));
        }
        self.mark_resolved(group);
        self.join_additively(frag, next)
    }

    fn has_root_or_multiradical(&self, element: NodeId) -> Result<bool> {
        if self.has_attr(element, "inLocants") {
            return Ok(true); // a terminus
        }
        for group in self.mol.tree.descendants_named(element, "group") {
            let count = self.mol.frag(self.mol.group_frag(group)?).out_atoms.len();
            if self.has_attr(group, "isAMultiRadical") {
                if count >= 1 {
                    return Ok(true);
                }
            } else if count == 0 && !self.resolved(group) {
                return Ok(true);
            }
        }
        Ok(false)
    }

    pub(super) fn is_usable_multiradical(&self, group: NodeId) -> Result<bool> {
        let count = self.mol.frag(self.mol.group_frag(group)?).out_atoms.len();
        Ok(self.has_attr(group, "isAMultiRadical")
            && (count >= 2 || count >= 1 && self.resolved(group)))
    }

    fn next_multivalent_fragment(&self, element: NodeId) -> Result<Option<FragId>> {
        let tree = &self.mol.tree;
        let parent = tree.parent(element).ok_or_else(missing)?;
        let children = tree.children(parent);
        let at = children.iter().position(|&c| c == element);
        for child in parts(tree, parent) {
            if children.iter().position(|&c| c == child) <= at
                || tree.attr(child, "multiplier").is_some()
            {
                continue;
            }
            let mut candidates = Vec::new();
            if tree.name(child) == "bracket" {
                // Depth first order.
                let mut stack = vec![child];
                while let Some(node) = stack.pop() {
                    if matches!(tree.name(node), "substituent" | "root") {
                        candidates.push(node);
                    }
                    stack.extend(tree.children(node).iter().rev());
                }
            } else {
                candidates.push(child);
            }
            for candidate in candidates {
                let group = tree
                    .first_child_named(candidate, "group")
                    .ok_or_else(|| Error::new("substituent/root is missing its group"))?;
                if self.is_usable_multiradical(group)? {
                    return Ok(Some(self.mol.group_frag(group)?));
                }
            }
        }
        Ok(None)
    }

    fn multiply_out_and_add(&mut self, element: NodeId, parent: FragId) -> Result<()> {
        let count = self.take_multiplier(element)?;
        let mut clones = Vec::new();
        let mut held = Vec::new();
        for i in (0..count).rev() {
            let current = if i == 0 {
                held = self.strip_multiplier(element)?;
                element
            } else {
                let clone = self.mol.clone_element(element, i)?;
                self.prime_stereo_locants(clone, i);
                clones.push(clone);
                clone
            };
            let group = self.attaching_group(current)?;
            let frag = self.mol.group_frag(group)?;
            if self.mol.frag(frag).out_atoms.len() != 1 {
                return Err(Error::new(
                    "Additive bond formation failure: Fragment expected to have one OutAtom",
                ));
            }
            self.join_additively(frag, parent)?;
        }
        // Inserted late so that the copies do not substitute onto each other.
        for clone in clones {
            self.mol.tree.insert_after(element, clone);
        }
        self.restore(element, held);
        Ok(())
    }

    fn mixed_valencies(&self, frag: FragId) -> bool {
        let outs = &self.mol.frag(frag).out_atoms;
        outs.iter().any(|o| o.valency != outs[0].valency)
    }

    /// Which radical of a parent with several should take the bond.
    fn choose_radical(&self, frag: FragId, parent: FragId) -> usize {
        let outs = &self.mol.frag(parent).out_atoms;
        if outs.len() <= 1 || !self.mixed_valencies(parent) {
            return 0;
        }
        let child = &self.mol.frag(frag).out_atoms;
        if self.mixed_valencies(frag) && child.len() == 2 {
            let tree = &self.mol.tree;
            let previous =
                super::super::processor::nav::previous_group(tree, self.mol.frag(frag).token)
                    .and_then(|g| self.mol.group_frags.get(&g).copied());
            if let Some(previous) = previous {
                let theirs = &self.mol.frag(previous).out_atoms;
                if theirs.len() > 1
                    && !self.mixed_valencies(previous)
                    && theirs[0].valency == outs[0].valency
                {
                    return outs
                        .iter()
                        .position(|o| o.valency != theirs[0].valency)
                        .unwrap_or(0);
                }
            }
            0
        } else {
            outs.iter()
                .position(|o| o.valency == child[0].valency)
                .unwrap_or(0)
        }
    }

    pub(super) fn join_additively(&mut self, frag: FragId, parent: FragId) -> Result<()> {
        let token = self.mol.frag(frag).token;
        if self.mol.tree.attr(token, "subType") == Some("epoxylike")
            && self
                .mol
                .frag(frag)
                .out_atoms
                .iter()
                .any(|o| o.locant.is_some())
        {
            return Err(Error::new(format!(
                "Inappropriate use of {}",
                self.mol.tree.value(token)
            )));
        }
        let count = self.mol.frag(frag).out_atoms.len();
        if count == 0 || self.mol.frag(parent).out_atoms.is_empty() {
            return Err(Error::new(
                "Additive bond formation failure: Fragment expected to have at least one OutAtom",
            ));
        }
        let at = self.choose_radical(frag, parent);
        let into = self.mol.frag(parent).out_atoms[at].clone();
        let order = into.valency;
        let to = self.radical_position(into.atom, into.explicit, order)?;
        self.mol.remove_out_atom(parent, at);
        let found = self
            .mol
            .frag(frag)
            .out_atoms
            .iter()
            .rposition(|o| o.valency == order);
        let chosen = match found {
            Some(at) => at,
            None => {
                // nitrilo as -N=: use up later out atoms first.
                if usize::try_from(order).is_ok_and(|o| count < o) {
                    return Err(disagreement());
                }
                let last = self.mol.frag(frag).out_atoms[count - 1].atom;
                let mut valency = 0;
                let mut chosen = None;
                for i in (0..count).rev() {
                    let next = self.mol.frag(frag).out_atoms[i].clone();
                    if next.atom != last {
                        return Err(disagreement());
                    }
                    valency += next.valency;
                    if valency == order {
                        self.mol.set_out_valency(frag, i, valency);
                        chosen = Some(i);
                        break;
                    }
                    self.mol.remove_out_atom(frag, i);
                }
                chosen.ok_or_else(disagreement)?
            }
        };
        let out = self.mol.frag(frag).out_atoms[chosen].clone();
        let from = self.radical_position(out.atom, out.explicit, out.valency)?;
        self.mol.remove_out_atom(frag, chosen);
        self.mol.create_bond(from, to, order)?;
        Ok(())
    }

    fn radical_position(&mut self, atom: AtomId, explicit: bool, valency: i32) -> Result<AtomId> {
        if explicit {
            return Ok(atom);
        }
        let frag = self.frag_of(atom);
        self.atom_for_unlocanted_radical(frag, atom, valency)
    }
}
