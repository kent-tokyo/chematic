//! What a list of locants such as `1,4-` refers to.

use super::super::Error;
use super::super::build_state::BuildState;
use super::super::tree::NodeId;

type Result<T> = std::result::Result<T, Error>;

impl BuildState {
    fn int_value(&self, element: NodeId) -> Result<usize> {
        self.mol
            .tree
            .attr(element, "value")
            .and_then(|v| v.parse().ok())
            .ok_or_else(|| Error::new("Malformed multiplier"))
    }

    /// Put each multi-locant of `element` where it belongs, or fail.
    pub(crate) fn determine_locant_meaning(
        &mut self,
        element: NodeId,
        final_in_word: NodeId,
    ) -> Result<()> {
        let locants = self.mol.tree.children_named(element, "locant");
        // Absent for brackets.
        let group = self.mol.tree.first_child_named(element, "group");
        for locant in locants {
            let values: Vec<String> = self
                .mol
                .tree
                .value(locant)
                .split(',')
                .map(str::to_string)
                .collect();
            if values.len() < 2 {
                continue;
            }
            match self.find_multiplier_for(locant, values.len(), group)? {
                Some(multiplier) => {
                    if self.int_value(multiplier)? == values.len() {
                        self.place_before_multiplier(
                            element,
                            locant,
                            &values,
                            group,
                            multiplier,
                            final_in_word,
                        )?;
                    } else if !self.special_locant_use(locant, &values, final_in_word)? {
                        return Err(Error::new(format!(
                            "Mismatch between locant and multiplier counts ({}): {}",
                            values.len(),
                            self.mol.tree.value(locant)
                        )));
                    }
                }
                None => {
                    if !self.assign_olide_locants(locant, &values, group)
                        && !self.special_locant_use(locant, &values, final_in_word)?
                    {
                        return Err(Error::new(format!(
                            "Multiple locants without a multiplier: {}",
                            self.mol.tree.value(locant)
                        )));
                    }
                }
            }
        }
        Ok(())
    }

    fn find_multiplier_for(
        &self,
        locant: NodeId,
        count: usize,
        group: Option<NodeId>,
    ) -> Result<Option<NodeId>> {
        let tree = &self.mol.tree;
        let mut after = tree.next_sibling(locant);
        let mut depth = 0i32;
        let mut found = None;
        while let Some(element) = after {
            after = tree.next_sibling(element);
            let name = tree.name(element);
            match name {
                "structuralOpenBracket" => depth += 1,
                "structuralCloseBracket" => depth -= 1,
                _ => {}
            }
            if depth != 0 {
                continue;
            }
            let adjacent = tree.next_sibling(locant) == Some(element);
            match name {
                "locant" => break,
                "multiplier" => {
                    if count == self.int_value(element)? {
                        if tree.next_sibling_ignoring(locant, &["indicatedHydrogen"])
                            == Some(element)
                        {
                            return Ok(Some(element));
                        }
                        // An indirect locant.
                        if tree.next_sibling(element).is_some_and(|n| {
                            matches!(tree.name(n), "suffix" | "infix" | "unsaturator" | "group")
                        }) {
                            return Ok(Some(element));
                        }
                    }
                    // Reported as a mismatch if nothing better turns up.
                    if adjacent {
                        found = Some(element);
                    }
                }
                "ringAssemblyMultiplier" if adjacent => {
                    found = Some(element);
                    // With identical atoms the locants may refer to suffixes.
                    let group = group.ok_or_else(|| Error::new("No group for ring assembly"))?;
                    let frag = self.mol.group_frag(group)?;
                    if !self.mol.all_ring_atoms_identical(frag)? {
                        break;
                    }
                }
                "fusedRingBridge" if adjacent && count == 2 => break,
                _ => {}
            }
        }
        Ok(found)
    }

    fn place_before_multiplier(
        &mut self,
        element: NodeId,
        locant: NodeId,
        values: &[String],
        group: Option<NodeId>,
        multiplier: NodeId,
        final_in_word: NodeId,
    ) -> Result<()> {
        let mut modified = false;
        let primed = values.last().is_some_and(|v| v.ends_with('\''));
        if primed && let Some(group) = group {
            let tree = &self.mol.tree;
            let children = tree.children(element);
            let index = |n| children.iter().position(|&c| c == n);
            if index(group) > index(locant) {
                // Probably refers to a multiplied root.
                let many_out_ids = tree
                    .attr(group, "outIDs")
                    .is_some_and(|ids| ids.trim_end_matches(',').contains(','));
                let many_inline_suffixes = || {
                    let mut after = tree.next_sibling(group);
                    let (mut count, mut times) = (0, 1);
                    while let Some(n) = after {
                        if tree.name(n) == "multiplier" {
                            times = self.int_value(n).unwrap_or(1);
                        } else if tree.name(n) == "suffix" && tree.attr(n, "type") == Some("inline")
                        {
                            count += times;
                            times = 1;
                        }
                        after = tree.next_sibling(n);
                    }
                    count >= 2
                };
                if many_out_ids || many_inline_suffixes() {
                    modified = self.special_locant_use(locant, values, final_in_word)?;
                }
            }
        }
        let tree = &mut self.mol.tree;
        if !modified && tree.next_sibling(locant) != Some(multiplier) {
            tree.detach(locant);
            tree.insert_before(multiplier, locant);
        }
        Ok(())
    }

    /// `1,4-butanolide` and the like.
    fn assign_olide_locants(
        &mut self,
        locant: NodeId,
        values: &[String],
        group: Option<NodeId>,
    ) -> bool {
        let tree = &self.mol.tree;
        let Some(group) = group else { return false };
        if values.len() != 2
            || values[0] != "1"
            || tree.attr(group, "type") != Some("chain")
            || tree.next_sibling(locant) != Some(group)
        {
            return false;
        }
        let mut after = tree.next_sibling(group);
        while let Some(n) = after
            && tree.name(n) == "unsaturator"
        {
            after = tree.next_sibling(n);
        }
        let Some(suffix) = after else { return false };
        if tree.name(suffix) != "suffix"
            || tree.attr(suffix, "value") != Some("olide")
            || tree
                .next_sibling(suffix)
                .is_some_and(|n| tree.name(n) == "suffix")
            || tree.attr(suffix, "locant").is_some()
        {
            return false;
        }
        let value = tree.value(locant);
        self.mol.tree.add_attr(suffix, "locant", value);
        self.mol.tree.detach(locant);
        true
    }

    /// Uses of several locants that need no multiplier.
    fn special_locant_use(
        &mut self,
        locant: NodeId,
        values: &[String],
        final_in_word: NodeId,
    ) -> Result<bool> {
        let count = values.len();
        let tree = &self.mol.tree;
        let mut current = tree.next_sibling(locant);
        let (mut heteroatoms, mut times) = (0, 1);
        while let Some(n) = current {
            match tree.name(n) {
                "heteroatom" => {
                    heteroatoms += times;
                    times = 1;
                }
                "multiplier" => times = self.int_value(n)?,
                _ => break,
            }
            current = tree.next_sibling(n);
        }
        if let Some(group) = current
            && tree.name(group) == "group"
        {
            if tree.attr(group, "subType") == Some("hantzschWidman") {
                if heteroatoms == count {
                    return Ok(true);
                } else if heteroatoms > 1 {
                    return Ok(false);
                }
            }
            if heteroatoms == 0 && tree.attr(group, "outIDs").is_some() {
                if self.locants_name_out_ids(group, locant, values)? {
                    return Ok(true);
                }
            } else if matches!(tree.value(group).as_str(), "benz" | "benzo")
                && tree.next_sibling_named(group, "group").is_some()
            {
                // As in 1,2-benzothiazole, but not benzyl.
                return Ok(true);
            }
        }
        if let Some(element) = current {
            let tree = &mut self.mol.tree;
            let name = tree.name(element);
            let takes_locant = match name {
                "polyCyclicSpiro" => return Ok(true),
                "fusedRingBridge" if count == 2 => return Ok(true),
                "suffix" => count == 2 && tree.attr(element, "subType") == Some("cycleformer"),
                "subtractivePrefix" if tree.attr(element, "type") == Some("anhydro") => {
                    if count != 2 {
                        return Err(Error::new(format!(
                            "Two locants are required before an anhydro prefix, but found: {}",
                            tree.value(locant)
                        )));
                    }
                    true
                }
                _ => false,
            };
            if takes_locant {
                let value = tree.value(locant);
                tree.add_attr(element, "locant", value);
                tree.detach(locant);
                return Ok(true);
            }
        }
        if self.detect_multiplicative(locant, values, final_in_word)? {
            return Ok(true);
        }
        Ok(self.epoxy_locant_use(locant, count, current))
    }
    /// As in 1,4-phenylene: the locants say where the radicals are.
    fn locants_name_out_ids(
        &mut self,
        group: NodeId,
        locant: NodeId,
        values: &[String],
    ) -> Result<bool> {
        let count = values.len();
        let out_ids = self.mol.tree.attr(group, "outIDs").unwrap_or_default();
        let mut ids: Vec<String> = out_ids.split(',').map(str::to_string).collect();
        let frag = self.mol.group_frag(group)?;
        if count == ids.len() && self.mol.frag(frag).atoms.len() > 1 {
            let first = self.mol.first_atom(frag)?;
            let found: Option<Vec<String>> = values
                .iter()
                .take(ids.len())
                .map(|v| {
                    let atom = self.mol.atom_by_locant(frag, v)?;
                    Some((i64::from(atom.0) - i64::from(first.0) + 1).to_string())
                })
                .collect();
            if let Some(found) = found {
                ids = found;
                self.mol.tree.set_attr(group, "outIDs", ids.join(","));
                self.mol.tree.detach(locant);
                return Ok(true);
            }
        }
        Ok(false)
    }
    fn epoxy_locant_use(&mut self, locant: NodeId, count: usize, current: Option<NodeId>) -> bool {
        let tree = &mut self.mol.tree;
        if count == 2
            && let Some(element) = current
            && tree.name(element) == "group"
        {
            if tree.attr(element, "subType") == Some("epoxyLike") {
                return true;
            }
            if tree.attr(element, "iminoLike") == Some("yes") {
                tree.set_attr(element, "subType", "epoxyLike");
                return true;
            }
        }
        // 3,4-(dichloromethylenedioxy) means (dichloro-3,4-methylenedioxy).
        if count == 2
            && let Some(parent) = tree.parent(locant)
            && tree.name(parent) == "bracket"
            && let Some(&last) = tree.children_named(parent, "substituent").last()
            && let Some(group) = tree.first_child_named(last, "group")
            && tree.attr(group, "subType") == Some("epoxyLike")
        {
            tree.detach(locant);
            tree.insert_before(group, locant);
            return true;
        }
        false
    }

    /// `1,1'-ethylenebis...`: the locants belong to a multiplied root.
    fn detect_multiplicative(
        &mut self,
        locant: NodeId,
        values: &[String],
        final_in_word: NodeId,
    ) -> Result<bool> {
        let tree = &self.mol.tree;
        let missing = || Error::new("Missing element near a multiplier");
        let first_child = |n: NodeId| tree.children(n).first().copied().ok_or_else(missing);
        let mut multiplier = first_child(final_in_word)?;
        let parent = tree.parent(final_in_word).ok_or_else(missing)?;
        if tree.name(parent) == "bracket" {
            if tree.name(multiplier) != "multiplier" {
                multiplier = first_child(parent)?;
            } else {
                let after = tree.next_sibling(multiplier).ok_or_else(missing)?;
                let name = tree.name(after);
                if matches!(name, "heteroatom" | "subtractivePrefix" | "fusedRingBridge")
                    || (name == "hydro" && !tree.value(after).starts_with("per"))
                {
                    multiplier = first_child(parent)?;
                }
            }
        }
        // The locant and multiplier must share a scope.
        let common = tree.parent(locant).and_then(|p| tree.parent(p));
        let mut ancestor = tree.parent(multiplier);
        while let Some(a) = ancestor {
            if common == Some(a)
                && values.last().is_some_and(|v| v.ends_with('\''))
                && tree.name(multiplier) == "multiplier"
                && tree.name(tree.next_sibling(multiplier).ok_or_else(missing)?)
                    != "multiplicativeLocant"
                && self.int_value(multiplier)? == values.len()
            {
                let tree = &mut self.mol.tree;
                tree.set_name(locant, "multiplicativeLocant");
                tree.detach(locant);
                tree.insert_after(multiplier, locant);
                return Ok(true);
            }
            ancestor = tree.parent(a);
        }
        Ok(false)
    }
}
