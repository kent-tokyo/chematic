//! The last steps on each substituent and root: lambda convention,
//! multi-radicals and conjunctive names.

use super::super::Error;
use super::super::build_state::BuildState;
use super::super::suffix_applier::suffix_type;
use super::super::suffix_rules::suffix_rules;
use super::super::tree::NodeId;
use super::nav::{next_group, previous_group};

type Result<T> = std::result::Result<T, Error>;

fn missing() -> Error {
    Error::new("Missing element while processing components")
}

impl BuildState {
    pub(crate) fn apply_lambda_convention(&mut self, sub: NodeId) -> Result<()> {
        for lambda in self.mol.tree.children_named(sub, "lambdaConvention") {
            let tree = &self.mol.tree;
            let group = tree.first_child_named(sub, "group").ok_or_else(missing)?;
            let frag = self.mol.group_frag(group)?;
            let value = tree
                .attr(lambda, "lambda")
                .and_then(|l| l.parse().ok())
                .ok_or_else(|| Error::new("Invalid lambda convention valency"))?;
            let atom = if let Some(locant) = tree.attr(lambda, "locant") {
                self.mol.require_locant(frag, locant)?
            } else {
                if self.mol.frag(frag).atoms.len() != 1 {
                    return Err(Error::new(
                        "Ambiguous use of lambda convention: the fragment has more than 1 atom",
                    ));
                }
                self.mol.first_atom(frag)?
            };
            self.mol.atom_mut(atom).lambda = Some(value);
            self.mol.tree.detach(lambda);
        }
        Ok(())
    }

    pub(crate) fn check_ring_components_combined(&self, sub: NodeId) -> Result<()> {
        let tree = &self.mol.tree;
        let groups = tree.children_named(sub, "group");
        let (Some(&first), Some(&last)) = (groups.first(), groups.last()) else {
            return Ok(());
        };
        if first == last {
            return Ok(());
        }
        Err(Error::new(format!(
            "Unable to combine ring components: {} and {}",
            tree.value(first),
            tree.value(last)
        )))
    }

    /// Whether `dithio` and the like should stay a multiplication rather than
    /// form a chain.
    fn unsuitable_for_chain_multiradical(&self, group: NodeId, multiplier: NodeId) -> Result<bool> {
        let tree = &self.mol.tree;
        let Some(previous) = previous_group(tree, group) else {
            return Ok(false);
        };
        let count = self.multiplier_value(multiplier)?;
        if let Some(radicals) = tree.attr(previous, "isAMultiRadical") {
            if tree.attr(previous, "acceptsAdditiveBonds").is_some()
                && tree
                    .parent(previous)
                    .is_some_and(|p| tree.previous_sibling(p).is_some())
            {
                return Ok(false);
            }
            if tree
                .previous_token(multiplier)
                .is_some_and(|p| tree.name(p) == "multiplier")
            {
                return Ok(false);
            }
            // Probably multiplicative.
            return Ok(Some(radicals) == tree.attr(multiplier, "value"));
        }
        if tree
            .previous_sibling_named(previous, "multiplier")
            .is_some()
        {
            return Ok(false);
        }
        let frag = self.mol.group_frag(previous)?;
        let out = &self.mol.frag(frag).out_atoms;
        let valency = if let [only] = &out[..] {
            only.valency
        } else {
            match tree
                .next_sibling_named(previous, "suffix")
                .and_then(|s| tree.attr(s, "value"))
            {
                Some("ylidene") => 2,
                Some("ylidyne") => 3,
                _ => 0,
            }
        };
        Ok(usize::try_from(valency).is_ok_and(|v| v == count))
    }

    fn out_atoms_from_inline_suffixes(&self, group: NodeId, suffixes: &[NodeId]) -> Result<usize> {
        let frag = self.mol.group_frag(group)?;
        let rules_type = suffix_type(self.mol.frag_type(frag));
        let subtype = self.mol.frag_subtype(frag);
        let mut added: usize = self
            .mol
            .suffix_frags
            .get(&group)
            .into_iter()
            .flatten()
            .map(|&f| self.mol.frag(f).out_atoms.len())
            .sum();
        for &suffix in suffixes {
            let value = self.mol.tree.attr(suffix, "value").unwrap_or_default();
            added += suffix_rules(rules_type, value, subtype)?
                .iter()
                .filter(|rule| rule.0 == "setOutAtom")
                .count();
        }
        Ok(added)
    }

    /// `trimethylene` becomes propane-1,3-diyl.
    fn form_chain_multiradical(&mut self, group: NodeId) -> Result<()> {
        let tree = &self.mol.tree;
        let value = tree.value(group);
        let unit = match value.as_str() {
            "methylene" | "methylen" => "C",
            "oxy" => "O",
            "thio" => "S",
            "seleno" => "[SeH?]",
            "telluro" => "[TeH?]",
            _ => return Ok(()),
        };
        let Some(multiplier) = tree.previous_sibling(group).filter(|&m| {
            tree.name(m) == "multiplier"
                && tree.attr(m, "type") == Some("basic")
                && tree.previous_sibling(m).is_none()
        }) else {
            return Ok(());
        };
        if self.unsuitable_for_chain_multiradical(group, multiplier)? {
            return Ok(());
        }
        let count = self.multiplier_value(multiplier)?;
        let name = format!("{}{value}", tree.value(multiplier));
        let old = self.mol.group_frag(group)?;
        let tree = &mut self.mol.tree;
        tree.set_attr(group, "value", unit.repeat(count));
        tree.set_attr(group, "outIDs", format!("1,{count}"));
        tree.set_value(group, name);
        tree.detach(multiplier);
        tree.set_attr(group, "labels", "numeric");
        self.mol.remove_fragment(old)?;
        self.resolve_group(group)?;
        self.mol.tree.remove_attr(group, "usableAsAJoiner");
        Ok(())
    }

    pub(crate) fn handle_multi_radicals(&mut self, sub: NodeId) -> Result<()> {
        let group = self
            .mol
            .tree
            .first_child_named(sub, "group")
            .ok_or_else(missing)?;
        let value = self.mol.tree.value(group);
        self.form_chain_multiradical(group)?;
        let frag = self.mol.group_frag(group)?;
        let tree = &self.mol.tree;
        // Radicals at given positions.
        if let Some(ids) = tree.attr(group, "outIDs") {
            let ids = ids.to_string();
            let first = self.mol.first_atom(frag)?;
            for id in ids.split(',') {
                let offset: u32 = id
                    .parse()
                    .map_err(|_| Error::new("Invalid radical position"))?;
                let atom = self.atom_with_id(frag, &(first.0 + offset - 1).to_string())?;
                self.mol.add_out_atom(frag, atom, 1, true);
            }
        }
        let count = self.mol.frag(frag).out_atoms.len();
        if count >= 2 {
            // Common in names such as EDTA, though not strictly allowed.
            if matches!(value.as_str(), "amine" | "amin") {
                let tree = &self.mol.tree;
                let previous_ok = previous_group(tree, group)
                    .and_then(|g| self.mol.group_frags.get(&g))
                    .is_some_and(|&f| self.mol.frag(f).out_atoms.len() >= 2);
                if !previous_ok || next_group(tree, group).is_none() {
                    return Err(Error::new("Invalid use of amine as a substituent"));
                }
            }
            // In polymers nothing has more than two ends.
            if self.word_rule == "polymer" && count >= 3 {
                let mut valency = 0;
                for i in (2..count).rev() {
                    valency += self.mol.frag(frag).out_atoms[i].valency;
                    self.mol.remove_out_atom(frag, i);
                }
                let total = self.mol.frag(frag).out_atoms[1].valency + valency;
                self.mol.set_out_valency(frag, 1, total);
            }
        }
        let tree = &self.mol.tree;
        if count == 2
            && tree.attr(group, "subType") == Some("epoxyLike")
            && let Some(locant) = tree.previous_sibling(group)
        {
            let values: Vec<String> = tree.value(locant).split(',').map(str::to_string).collect();
            if let [a, b] = &values[..] {
                let out = &mut self.mol.frag_mut(frag).out_atoms;
                out[0].locant = Some(a.clone());
                out[1].locant = Some(b.clone());
                self.mol.tree.detach(locant);
                self.mol.tree.set_attr(sub, "locant", a);
            }
        }
        let suffixes = self.mol.tree.children_named(sub, "suffix");
        let total = self.mol.frag(frag).out_atoms.len()
            + self.out_atoms_from_inline_suffixes(group, &suffixes)?;
        if total >= 2 {
            self.mol
                .tree
                .set_attr(group, "isAMultiRadical", total.to_string());
        }
        Ok(())
    }

    /// `cyclohexanemethanol` and the like.
    pub(crate) fn process_conjunctive_nomenclature(&mut self, sub: NodeId) -> Result<()> {
        let conjunctive = self.mol.tree.children_named(sub, "conjunctiveSuffixGroup");
        if conjunctive.is_empty() {
            return Ok(());
        }
        let ring_group = self
            .mol
            .tree
            .first_child_named(sub, "group")
            .ok_or_else(missing)?;
        let ring = self.mol.group_frag(ring_group)?;
        if !self.mol.frag(ring).out_atoms.is_empty() {
            return Err(Error::new("Ring fragment should have no radicals"));
        }
        for group in conjunctive {
            let frag = self.mol.group_frag(group)?;
            let from = self.mol.last_non_suffix_carbon(frag).ok_or_else(|| {
                Error::new("Unable to find non suffix carbon with sufficient valency")
            })?;
            let to = if let Some(locant) = self.mol.tree.attr(group, "locant") {
                self.mol.require_locant(ring, locant)?
            } else {
                let possible = self.mol.substitutable_atoms(ring, 1);
                let Some(&first) = possible.first() else {
                    return Err(Error::new(
                        "No suitable atom found for conjunctive operation",
                    ));
                };
                if self.mol.is_substitution_ambiguous(&possible, 1) {
                    let name = self.mol.tree.value(ring_group);
                    self.ambiguous(format!("Connection of conjunctive group to: {name}"));
                }
                first
            };
            self.mol.create_bond(from, to, 1)?;
            self.mol.incorporate(frag, ring)?;
        }
        Ok(())
    }
}
