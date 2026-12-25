//! Locants that are not written next to what they belong to.

use super::super::Error;
use super::super::build_state::BuildState;
use super::super::fragment_tools::is_numeric_locant;
use super::super::tree::NodeId;
use super::implicit::is_element_or_amino_acid_locant;
use super::nav::{is_sub_bracket_or_root, next_group, preceding_substituents};

type Result<T> = std::result::Result<T, Error>;

fn missing() -> Error {
    Error::new("Missing element while assigning locants")
}

fn unassigned(values: &[String]) -> Error {
    Error::new(format!(
        "Unable to assign all locants: {}",
        values.join(" ")
    ))
}

impl BuildState {
    fn number(&self, element: NodeId) -> Result<usize> {
        self.multiplier_value(element)
    }

    /// Locants before the group that could belong to a suffix.
    fn indirect_locant_candidates(&self, sub: NodeId) -> Vec<NodeId> {
        let tree = &self.mol.tree;
        let mut found = Vec::new();
        for &child in tree.children(sub) {
            match tree.name(child) {
                // `1,2,3-tributyl` is not one of these.
                "locant" => {
                    if tree
                        .next_sibling(child)
                        .is_none_or(|n| tree.name(n) != "multiplier")
                    {
                        found.push(child);
                    }
                }
                "group" => break,
                _ => {}
            }
        }
        found
    }

    pub(crate) fn missing_indirect_locants(&self, sub: NodeId, locant: NodeId) -> Vec<NodeId> {
        let tree = &self.mol.tree;
        let children = tree.children(sub);
        let after = children.iter().position(|&c| c == locant);
        let mut found = Vec::new();
        for (i, &el) in children.iter().enumerate() {
            let name = tree.name(el);
            if !matches!(name, "suffix" | "unsaturator" | "conjunctiveSuffixGroup")
                || tree.attr(el, "locant").is_some()
                || tree.attr(el, "locantID").is_some()
                || tree.attr(el, "multiplied").is_some()
                || Some(i) <= after
            {
                continue;
            }
            if name == "suffix"
                && let Some(group) = tree.previous_sibling_named(el, "group")
            {
                let kind = tree.attr(group, "type");
                if (kind == Some("acidStem") && tree.attr(el, "subType") != Some("cycleformer"))
                    || matches!(kind, Some("nonCarboxylicAcid" | "chalcogenAcidStem"))
                {
                    continue;
                }
            }
            found.push(el);
        }
        found
    }

    fn lone_substituent_on_symmetric_parent(&self, sub: NodeId) -> bool {
        let tree = &self.mol.tree;
        let Some(word) = tree.parent(sub) else {
            return false;
        };
        let &[first, root] = tree.children(word) else {
            return false;
        };
        if tree.name(sub) != "substituent"
            || tree.name(word) != "word"
            || first != sub
            || tree.first_child_named(sub, "multiplier").is_some()
            || tree.name(root) != "root"
        {
            return false;
        }
        let plain = tree.children(root).iter().all(|&c| match tree.name(c) {
            "group" | "hyphen" => true,
            "unsaturator" => tree.attr(c, "value") == Some("1"),
            _ => false,
        });
        plain
            && tree
                .first_child_named(root, "group")
                .and_then(|g| self.mol.group_frags.get(&g))
                .is_some_and(|&f| self.mol.all_atoms_equivalent(&self.mol.frag(f).atoms))
    }

    pub(crate) fn match_indirect_locants(&mut self, sub: NodeId) -> Result<()> {
        let locants = self.indirect_locant_candidates(sub);
        let Some(&last) = locants.last() else {
            return Ok(());
        };
        let tree = &self.mol.tree;
        let group = tree.first_child_named(sub, "group").ok_or_else(missing)?;
        let values: Vec<String> = tree.value(last).split(',').map(str::to_string).collect();
        let kind = tree.attr(last, "type");
        let added_hydrogen = kind == Some("addedHydrogenLocant");
        let ortho = kind == Some("orthoMetaPara");

        // Names like 2-furyl always read the locant this way.
        if let [value] = &values[..]
            && tree
                .attr(group, "frontLocantsExpected")
                .is_some_and(|a| a.split(',').any(|l| l == value))
            && let Some(suffix) = tree.next_sibling(group)
            && tree.name(suffix) == "suffix"
            && tree.attr(suffix, "locant").is_none()
        {
            self.mol.tree.set_attr(suffix, "locant", value);
            self.mol.tree.detach(last);
            return Ok(());
        }

        if self.locant_left_to_word_rule(sub, &locants, &values, added_hydrogen, ortho)? {
            return Ok(());
        }
        let frag = self.mol.group_frag(group)?;
        // 1-methyl is very unlikely to mean meth-1-yl.
        if self.mol.frag(frag).atoms.len() <= 1 {
            return Ok(());
        }
        let able = self.missing_indirect_locants(sub, last);
        if !added_hydrogen
            && locants.len() == 1
            && tree.attr(group, "isAMultiRadical").is_none()
            && let [value] = &values[..]
            && self.locant_on_potential_root(sub, value)?
            && tree.previous_sibling_named(last, "locant").is_none()
            && (able
                .first()
                .is_none_or(|&a| tree.attr(a, "defaultLocantID").is_some())
                || !self.lone_substituent_on_symmetric_parent(sub))
        {
            return Ok(());
        }
        let assignable = able.len() >= values.len()
            && values
                .iter()
                .all(|v| self.mol.atom_by_locant(frag, v).is_some());
        if assignable {
            for (&el, value) in able.iter().zip(&values) {
                self.mol.tree.set_attr(el, "locant", value);
            }
            self.mol.tree.detach(last);
            return Ok(());
        }
        // 2'-Butyronaphthone: the locant belongs to the suffix.
        let [value] = &values[..] else {
            return Ok(());
        };
        if is_element_or_amino_acid_locant(value) {
            return Ok(());
        }
        self.locant_onto_suffix(group, last, value)
    }
    /// In esters some locants describe the arrangement of the words.
    fn locant_left_to_word_rule(
        &self,
        sub: NodeId,
        locants: &[NodeId],
        values: &[String],
        added_hydrogen: bool,
        ortho: bool,
    ) -> Result<bool> {
        let tree = &self.mol.tree;
        let parent = tree.parent(sub).ok_or_else(missing)?;
        let one_word = tree.name(parent) == "word" && tree.children(parent).len() == 1;
        if self.word_rule == "multiEster" && !added_hydrogen {
            // 1-benzyl 4-butyl terephthalate
            if one_word
                && tree.attr(parent, "type") == Some("substituent")
                && values.len() == 1
                && !ortho
            {
                return Ok(true);
            }
        } else if self.word_rule == "ester"
            && !added_hydrogen
            && !ortho
            && tree.name(sub) == "root"
            && one_word
            && tree.attr(parent, "type") == Some("full")
            && locants.len() == 1
            && tree
                .parent(parent)
                .is_some_and(|r| tree.children_named(r, "word").len() > 2)
        {
            return Ok(true);
        }
        Ok(false)
    }
    fn locant_onto_suffix(&mut self, group: NodeId, last: NodeId, value: &str) -> Result<()> {
        let suffixes = self
            .mol
            .suffix_frags
            .get(&group)
            .cloned()
            .unwrap_or_default();
        for suffix in suffixes {
            let Some(target) = self.mol.atom_by_locant(suffix, value) else {
                continue;
            };
            let dummy = self.mol.first_atom(suffix)?;
            let bond = self
                .mol
                .neighbours(dummy)
                .into_iter()
                .find(|&a| {
                    self.mol
                        .atom(a)
                        .locants()
                        .iter()
                        .any(|l| is_numeric_locant(l))
                })
                .and_then(|a| self.mol.bond_between(dummy, a));
            if let Some(bond) = bond {
                let order = self.mol.bond(bond).order;
                self.mol.remove_bond(bond);
                self.mol.create_bond(dummy, target, order)?;
                self.mol.tree.detach(last);
            }
        }
        Ok(())
    }

    pub(crate) fn di_terminal_suffix_locants(&mut self, sub: NodeId) -> Result<()> {
        let tree = &self.mol.tree;
        let terminal = |s: NodeId| {
            tree.name(s) == "suffix"
                && tree.attr(s, "locant").is_none()
                && (tree.attr(s, "type") == Some("inline")
                    || tree.attr(s, "subType") == Some("terminal"))
        };
        let Some(first) = tree
            .first_child_named(sub, "suffix")
            .filter(|&s| terminal(s))
        else {
            return Ok(());
        };
        let Some(second) = tree.next_sibling(first).filter(|&s| terminal(s)) else {
            return Ok(());
        };
        let Some(chain) = tree
            .previous_sibling_named(first, "group")
            .filter(|&g| tree.attr(g, "type") == Some("chain"))
        else {
            return Ok(());
        };
        let frag = self.mol.group_frag(chain)?;
        let length = self.mol.chain_length(frag);
        if length >= 2 {
            self.mol.tree.set_attr(first, "locant", "1");
            self.mol.tree.set_attr(second, "locant", length.to_string());
        }
        Ok(())
    }

    /// The first half of a linkage such as `(1->4)`; returns the second locant.
    fn apply_linkage_start(&mut self, sub: NodeId, linkage: &str) -> Result<String> {
        let tree = &self.mol.tree;
        let group = tree.first_child_named(sub, "group").ok_or_else(missing)?;
        let frag = self.mol.group_frag(group)?;
        let (first, _) = linkage
            .split_once('-')
            .ok_or_else(|| Error::new("Invalid biochemical linkage"))?;
        let by_locant = |l: &str| {
            self.mol
                .atom_by_locant(frag, l)
                .ok_or_else(|| Error::new(format!("No atom with locant {l}")))
        };
        if tree.attr(group, "type") == Some("carbohydrate") {
            let anomeric = by_locant(first)?;
            if !self
                .mol
                .frag(frag)
                .out_atoms
                .iter()
                .any(|o| o.atom == anomeric)
            {
                return Err(Error::new(format!(
                    "Invalid glycoside linkage descriptor. Locant: {first} should point to the anomeric carbon"
                )));
            }
        } else {
            let phospho = by_locant(&format!("O{first}"))?;
            if self.mol.atom(phospho).bonds.len() != 1 {
                return Err(Error::new(format!(
                    "{first} should be the carbon to which a hydroxy group is attached"
                )));
            }
            let [out] = &self.mol.frag(frag).out_atoms[..] else {
                return Err(Error::new("Biochemical linkage expects 1 OutAtom"));
            };
            let target = out.atom;
            self.mol.create_bond(phospho, target, 1)?;
        }
        if next_group(&self.mol.tree, group).is_none() {
            return Err(Error::new(format!(
                "Biochemical linkage descriptor should be followed by another biochemical: {linkage}"
            )));
        }
        let start = linkage.rfind(['>', '-']).map_or(0, |i| i + 1);
        Ok(linkage[start..].to_string())
    }

    fn linkage_text(&self, element: NodeId) -> String {
        let value = self.mol.tree.value(element);
        let mut chars = value.chars();
        chars.next();
        chars.next_back();
        chars.as_str().to_string()
    }

    fn set_linkage_locant(&mut self, element: NodeId, locant: &str) -> Result<()> {
        if let Some(existing) = self.mol.tree.attr(element, "locant") {
            return Err(Error::new(format!(
                "Substituent with biochemical linkage descriptor should not also have a locant: {existing}"
            )));
        }
        self.mol
            .tree
            .set_attr(element, "locant", format!("O{locant}"));
        Ok(())
    }

    pub(crate) fn biochemical_linkages(
        &mut self,
        substituents: &[NodeId],
        brackets: &mut Vec<NodeId>,
    ) -> Result<()> {
        for &sub in substituents {
            let links = self.mol.tree.children_named(sub, "biochemicalLinkage");
            let Some(&link) = links.first() else {
                continue;
            };
            if links.len() > 1 {
                return Err(Error::new(
                    "More than 1 biochemical linkage on a substituent",
                ));
            }
            let locant = self.apply_linkage_start(sub, &self.linkage_text(link))?;
            let tree = &self.mol.tree;
            let parent = tree.parent(sub).ok_or_else(missing)?;
            let adjacent = tree
                .next_sibling(sub)
                .is_some_and(|n| is_sub_bracket_or_root(tree, n));
            let mut bracketed = false;
            if adjacent {
                let mut members = preceding_substituents(tree, sub);
                if let Some(&first) = members.first() {
                    let index = tree.children(parent).iter().position(|&c| c == first);
                    members.push(sub);
                    let tree = &mut self.mol.tree;
                    let bracket = tree.create("bracket", "");
                    tree.set_attr(bracket, "locant", format!("O{locant}"));
                    for &member in &members {
                        tree.detach(member);
                        tree.add_child(bracket, member);
                    }
                    tree.insert_child(parent, index.ok_or_else(missing)?, bracket);
                    brackets.push(bracket);
                    bracketed = true;
                    if let Some(existing) = tree.attr(sub, "locant") {
                        return Err(Error::new(format!(
                            "Substituent with biochemical linkage descriptor should not also have a locant: {existing}"
                        )));
                    }
                }
            }
            if !bracketed {
                let target = if self.mol.tree.name(parent) == "bracket" && !adjacent {
                    parent
                } else {
                    sub
                };
                self.set_linkage_locant(target, &locant)?;
            }
            self.mol.tree.detach(link);
        }
        for &bracket in brackets.iter() {
            let links = self.mol.tree.children_named(bracket, "biochemicalLinkage");
            let Some(&link) = links.first() else {
                continue;
            };
            if links.len() > 1 {
                return Err(Error::new("More than 1 biochemical linkage on a bracket"));
            }
            let sub = self
                .mol
                .tree
                .previous_sibling(link)
                .filter(|&s| self.mol.tree.name(s) == "substituent")
                .ok_or_else(|| Error::new("Substituent expected before linkage locant"))?;
            let locant = self.apply_linkage_start(sub, &self.linkage_text(link))?;
            self.set_linkage_locant(bracket, &locant)?;
            self.mol.tree.detach(link);
        }
        Ok(())
    }

    /// `methylenedibenzene`, `3,4'-oxydipyridine`.
    pub(crate) fn locants_of_multiplied_root(&mut self, element: NodeId) -> Result<()> {
        let tree = &self.mol.tree;
        let multipliers = tree.children_named(element, "multiplier");
        let &[multiplier] = &multipliers[..] else {
            if tree.name(element) == "bracket"
                && let Some(&last) = tree.children(element).last()
            {
                return self.locants_of_multiplied_root(last);
            }
            return Ok(());
        };
        if tree.previous_token(multiplier).is_none() {
            return Err(Error::new("Multiplier with nothing before it"));
        }
        let locants = tree.children_named(element, "multiplicativeLocant");
        match locants[..] {
            [] => self.mol.tree.set_attr(element, "inLocants", "default"),
            [locant] => {
                let value = tree.value(locant);
                if value.split(',').count() != self.number(multiplier)? {
                    return Err(Error::new(
                        "Mismatch between number of locants and number of roots",
                    ));
                }
                self.mol.tree.set_attr(element, "inLocants", &value);
                self.mol.tree.detach(locant);
            }
            _ => return Err(Error::new("Only one multiplicative locant expected")),
        }
        Ok(())
    }

    pub(crate) fn assign_locants_and_multipliers(&mut self, element: NodeId) -> Result<()> {
        let tree = &self.mol.tree;
        let mut locants = tree.children_named(element, "locant");
        let multipliers = tree.children_named(element, "multiplier");
        let parent = tree.parent(element).ok_or_else(missing)?;
        let below_word = tree.name(parent) == "word";
        let group = tree.first_child_named(element, "group");
        let perhalo = group.filter(|&g| tree.attr(g, "subType") == Some("perhalogeno"));
        let mut multiplier = 1;
        if let Some(&first) = multipliers.first() {
            if multipliers.len() > 1 {
                return Err(Error::new(
                    "Multiple multipliers, unable to determine meaning",
                ));
            }
            if below_word && tree.children(parent).len() == 1 {
                return Ok(()); // word level multiplier
            }
            multiplier = self.number(first)?;
            if let Some(g) = perhalo {
                return Err(Error::new(format!(
                    "{} cannot be multiplied",
                    tree.value(g)
                )));
            }
            self.mol
                .tree
                .set_attr(element, "multiplier", multiplier.to_string());
        }
        if locants.is_empty() {
            return Ok(());
        }
        let tree = &self.mol.tree;
        // S-ethyl and the like.
        if multiplier == 1
            && below_word
            && tree.previous_sibling(element).is_none()
            && self.word_level_locants_allowed(element, &locants)?
        {
            let locant = locants.remove(0);
            let value = tree.value(locant);
            if value.contains(',') {
                return Err(Error::new("Multiplier and locant count failed to agree"));
            }
            self.mol.tree.set_attr(parent, "locant", &value);
            self.mol.tree.detach(locant);
            if locants.is_empty() {
                return Ok(());
            }
        }
        self.assign_substituent_locant(element, parent, &locants, multiplier, perhalo)
    }

    fn assign_substituent_locant(
        &mut self,
        element: NodeId,
        parent: NodeId,
        locants: &[NodeId],
        multiplier: usize,
        perhalo: Option<NodeId>,
    ) -> Result<()> {
        let tree = &self.mol.tree;
        let values: Vec<String> = locants.iter().map(|&l| tree.value(l)).collect();
        let &[locant] = locants else {
            return Err(unassigned(&values));
        };
        if tree.name(element) == "root" {
            return Err(unassigned(&values));
        }
        let value = tree.value(locant);
        if value.split(',').count() != multiplier {
            return Err(Error::new("Multiplier and locant count failed to agree"));
        }
        let carbonyl = tree.name(parent) == "word"
            && tree.attr(parent, "type") == Some("full")
            && self.word_rule == "carbonylDerivative";
        if !carbonyl {
            let children = tree.children(parent);
            let after = children
                .iter()
                .position(|&c| c == element)
                .map_or(0, |i| i + 1);
            if !children[after..].iter().any(|&c| tree.name(c) != "hyphen") {
                return Err(unassigned(&values));
            }
        }
        if let Some(g) = perhalo {
            return Err(Error::new(format!("{} cannot be locanted", tree.value(g))));
        }
        self.mol.tree.set_attr(element, "locant", &value);
        self.mol.tree.detach(locant);
        Ok(())
    }

    fn word_level_locants_allowed(&self, element: NodeId, locants: &[NodeId]) -> Result<bool> {
        let tree = &self.mol.tree;
        let count = locants.len();
        let word = tree.parent(element).ok_or_else(missing)?;
        let word_type = tree.attr(word, "type");
        let rule = self.word_rule.as_str();
        let last = tree.next_sibling(element).is_none();
        if word_type == Some("substituent")
            && (last || count >= 2)
            && matches!(
                rule,
                "ester" | "functionalClassEster" | "multiEster" | "acetal"
            )
        {
            return Ok(true);
        }
        if matches!(
            rule,
            "ester" | "potentialAlcoholEster" | "amineDiConjunctiveSuffix"
        ) {
            let alcohol = rule == "potentialAlcoholEster";
            let mut applies = last || count >= 2;
            if !applies && alcohol && count == 1 {
                applies = !self.locant_on_potential_root(element, &tree.value(locants[0]))?;
            }
            applies |= alcohol && self.has_linkage_descriptor(element);
            if applies && tree.name(word) == "word" {
                let word_rule = tree.parent(word).ok_or_else(missing)?;
                let ate = tree.children_named(word_rule, "word").last().copied();
                if ate == Some(word) || (rule == "ester" && word_type == Some("full")) {
                    return Ok(true);
                }
            }
        }
        Ok(rule == "acidReplacingFunctionalGroup"
            && tree.name(word) == "word"
            && (last || count >= 2)
            && tree
                .parent(word)
                .and_then(|r| tree.children(r).iter().position(|&c| c == word))
                .is_some_and(|i| i > 0))
    }

    fn has_linkage_descriptor(&self, element: NodeId) -> bool {
        let tree = &self.mol.tree;
        if tree
            .first_child_named(element, "biochemicalLinkage")
            .is_some()
        {
            return true;
        }
        tree.name(element) == "bracket"
            && tree
                .children(element)
                .iter()
                .rfind(|&&c| is_sub_bracket_or_root(tree, c))
                .is_some_and(|&c| self.has_linkage_descriptor(c))
    }

    pub(crate) fn word_level_multiplier(
        &mut self,
        word: NodeId,
        roots: &[NodeId],
        word_count: usize,
    ) -> Result<()> {
        let tree = &self.mol.tree;
        let &[first] = tree.children(word) else {
            if let &[root] = roots
                && !tree
                    .descendants_named(root, "fractionalMultiplier")
                    .is_empty()
            {
                return Err(Error::new("Unexpected fractional multiplier found"));
            }
            return Ok(());
        };
        let Some(multiplier) = tree.first_child_named(first, "multiplier") else {
            return Ok(());
        };
        let count = self.number(multiplier)?;
        let locants = tree.children_named(first, "locant");
        // O,S-dimethyl phosphorothioate
        let word_level = self.word_level_locants_allowed(first, &locants)?;
        if locants.len() > 1 {
            return Err(Error::new("Unable to assign all locants"));
        }
        let mut locant_values: Option<Vec<String>> = None;
        if let Some(&locant) = locants.first() {
            let values: Vec<String> = tree.value(locant).split(',').map(str::to_string).collect();
            if values.len() != count || !word_level {
                return Err(unassigned(&values));
            }
            self.mol.tree.detach(locant);
            self.mol.tree.set_attr(word, "locant", &values[0]);
            locant_values = Some(values);
        }
        let tree = &self.mol.tree;
        // `non` probably means "not".
        if tree.value(multiplier) == "non"
            && !tree
                .attr(multiplier, "subsequentUnsemanticToken")
                .is_some_and(|t| t.to_lowercase().starts_with('a'))
        {
            return Err(Error::new(
                "\"non\" probably means \"not\". For 9 use \"nona\"",
            ));
        }
        if word_count == 1 {
            let mono_of_element = count == 1
                && tree.next_sibling(multiplier).is_some_and(|n| {
                    tree.name(n) == "group"
                        && (tree.attr(n, "type") == Some("elementaryAtom")
                            || tree.value(n) == "hydrogen")
                });
            if !mono_of_element {
                return Err(Error::new(
                    "Unexpected multiplier found at start of word; perhaps the name is trivial",
                ));
            }
        }
        if count == 1 {
            return Ok(());
        }
        let tree = &mut self.mol.tree;
        // What precedes the multiplier is not multiplied.
        let held: Vec<NodeId> = tree
            .children(first)
            .iter()
            .copied()
            .take_while(|&c| c != multiplier)
            .collect();
        for &el in &held {
            tree.detach(el);
        }
        tree.detach(multiplier);
        for i in (1..count).rev() {
            let clone = self.mol.clone_element(word, 0)?;
            if let Some(values) = &locant_values {
                self.mol.tree.set_attr(clone, "locant", &values[i]);
            }
            self.mol.tree.insert_after(word, clone);
        }
        for (i, el) in held.into_iter().enumerate() {
            self.mol.tree.insert_child(first, i, el);
        }
        Ok(())
    }

    /// Locanted `aza` and the like written on an earlier substituent.
    pub(crate) fn move_detachable_replacement(&mut self, sub: NodeId) -> Result<()> {
        let tree = &self.mol.tree;
        let replacements: Vec<NodeId> = tree
            .children(sub)
            .iter()
            .copied()
            .take_while(|&c| tree.name(c) == "heteroatom" && tree.attr(c, "locant").is_some())
            .collect();
        if replacements.is_empty()
            || tree
                .children(sub)
                .get(replacements.len())
                .is_none_or(|&c| tree.name(c) != "locant")
        {
            return Ok(());
        }
        let mut right_most = None;
        let mut next = tree.next_sibling(sub);
        while let Some(n) = next {
            right_most = tree.first_child_named(n, "group").or(right_most);
            next = tree.next_sibling(n);
        }
        let parent = right_most
            .and_then(|g| tree.parent(g))
            .ok_or_else(|| Error::new("Unable to find group for heteroatom replacement"))?;
        for &replacement in replacements.iter().rev() {
            self.mol.tree.detach(replacement);
            self.mol.tree.insert_child(parent, 0, replacement);
        }
        Ok(())
    }

    /// Locants and multipliers written inside a bracket that belong outside.
    pub(crate) fn move_locants_out_of_brackets(&mut self, brackets: &[NodeId]) -> Result<()> {
        for &bracket in brackets.iter().rev() {
            let tree = &self.mol.tree;
            let children = tree.children(bracket);
            let hyphen = children.len() == 2 && children.iter().any(|&c| tree.name(c) == "hyphen");
            if children.len() != 1 && !hyphen {
                continue;
            }
            let target = children[0];
            let content = tree.children(target);
            if content.len() < 2 {
                continue;
            }
            let locant = (tree.name(content[0]) == "locant").then_some(content[0]);
            let possible = if locant.is_some() {
                content[1]
            } else {
                content[0]
            };
            let multiplier = (tree.name(possible) == "multiplier").then_some(possible);
            if let (Some(locant), Some(multiplier)) = (locant, multiplier)
                && tree.value(locant).split(',').count() != self.number(multiplier)?
            {
                continue;
            }
            for element in [locant, multiplier].into_iter().flatten() {
                self.mol.tree.detach(element);
                self.mol.tree.insert_before(target, element);
            }
        }
        Ok(())
    }
}
