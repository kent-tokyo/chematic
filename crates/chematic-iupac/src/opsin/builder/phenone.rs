//! Choose one numbering scheme for the whole phenone before substitution.
//! See OPSIN ComponentProcessor.normalisePhenoneLocants (MIT, OPSIN-LICENSE).

use super::{BuildState, FragId, NodeId, Result, missing};

fn digits(s: &str) -> bool {
    !s.is_empty() && s.bytes().all(|b| b.is_ascii_digit())
}

impl BuildState {
    pub(crate) fn normalise_phenone_locants(&mut self, word: NodeId) -> Result<()> {
        for suffix in self.mol.tree.descendants_named(word, "suffix") {
            let tree = &self.mol.tree;
            if tree.attr(suffix, "value") != Some("ophenone") {
                continue;
            }
            let parent = tree.parent(suffix).ok_or_else(missing)?;
            let group = tree
                .first_child_named(parent, "group")
                .ok_or_else(missing)?;
            self.number_phenone(word, self.mol.group_frag(group)?)?;
        }
        Ok(())
    }

    fn number_phenone(&mut self, word: NodeId, phenone: FragId) -> Result<()> {
        // By default 2 means the side chain and 2' means the ring. Only
        // switch if a missing position forces a ring reading, as in
        // 3,4-dimethoxypropiophenone, where the chain ends at 3.
        let mut ring = Vec::new();
        let mut chain = Vec::new();
        for label in self.mol.frag_locants(phenone) {
            let atom = self.mol.require_locant(phenone, label)?;
            if digits(label) {
                chain.push((atom, label.to_owned()));
            } else if let Some(number) = label.strip_suffix('\'')
                && digits(number)
                && self.mol.atom(atom).kind == "suffix"
            {
                ring.push((atom, number.to_owned()));
            }
        }
        if ring.is_empty() {
            return Ok(());
        }
        let alternate = |frag, label: &str| {
            if frag == phenone {
                if digits(label) {
                    // Ring position 1 already carries the carbonyl group.
                    return ring
                        .iter()
                        .find(|(_, n)| n == label && n != "1")
                        .map(|&(atom, _)| atom);
                }
                if let Some(n) = label.strip_suffix('\'')
                    && ring.iter().any(|(_, number)| number == n)
                {
                    return None;
                }
            }
            self.mol.atom_by_locant(frag, label)
        };
        let tree = &self.mol.tree;
        let mut needs_ring = false;
        for part in tree.descendants_among(word, &["substituent", "bracket"]) {
            let Some(labels) = tree.attr(part, "locant") else {
                continue;
            };
            if !self.can_substitute(part) {
                continue;
            }
            let frag = self.mol.group_frag(self.right_most_group(part)?)?;
            let out = &self.mol.frag(frag).out_atoms;
            if out.is_empty() {
                continue;
            }
            let bridge = match out.as_slice() {
                [_, end] if self.mol.frag_subtype(frag) == "epoxyLike" => end.locant.as_deref(),
                _ => None,
            };
            for label in labels.split(',') {
                let strict = self
                    .substitution_target(part, label)?
                    .map(|a| self.frag_of(a));
                let other = self
                    .substitution_target_with(part, label, alternate)?
                    .map(|a| self.frag_of(a));
                // A substituent inside a bracket may belong to another parent.
                if strict.is_some() && strict != other {
                    return Ok(());
                }
                if other != Some(phenone) {
                    continue;
                }
                if label.ends_with('\'') {
                    return Ok(());
                }
                if let Some(end) = bridge {
                    if end.ends_with('\'') || alternate(phenone, end).is_none() {
                        return Ok(());
                    }
                    needs_ring |= self.mol.atom_by_locant(phenone, end).is_none();
                }
                needs_ring |= strict.is_none() && ring.iter().any(|(_, n)| n == label);
            }
        }
        if needs_ring {
            for (atom, label) in chain {
                self.mol.remove_locant(atom, &label);
            }
            for (atom, number) in ring {
                self.mol.remove_locant(atom, &format!("{number}'"));
                let others = self.mol.atom(atom).locants().to_vec();
                self.mol.replace_locants(atom, &number);
                for other in others {
                    self.mol.add_locant(atom, other);
                }
            }
        }
        Ok(())
    }
}
