//! The order in which the steps run (`ComponentProcessor.processParse`).

use super::super::Error;
use super::super::build_state::BuildState;
use super::super::tree::{NodeId, Tree};

type Result<T> = std::result::Result<T, Error>;

fn parent_word_rule(tree: &Tree, element: NodeId) -> Option<String> {
    let mut current = tree.parent(element);
    while let Some(node) = current {
        if tree.name(node) == "wordRule" {
            return tree.attr(node, "wordRule").map(str::to_string);
        }
        current = tree.parent(node);
    }
    None
}

fn parts(tree: &Tree, element: NodeId) -> Vec<NodeId> {
    tree.children(element)
        .iter()
        .copied()
        .filter(|&c| matches!(tree.name(c), "root" | "substituent" | "bracket"))
        .collect()
}

impl BuildState {
    /// Constructions whose port is still to come; refuse rather than build
    /// something else.
    fn refuse_unported(&self, sub: NodeId) -> Result<()> {
        let tree = &self.mol.tree;
        for (element, what) in [
            ("fusedRingBridge", "Fused ring bridges"),
            ("phaneLocants", "Phane nomenclature"),
        ] {
            if tree.first_child_named(sub, element).is_some() {
                return Err(Error::new(format!("{what} is not yet ported")));
            }
        }
        Ok(())
    }

    pub(crate) fn process_parse(&mut self) -> Result<()> {
        let words = self.mol.tree.descendants_named(NodeId::ROOT, "word");
        let word_count = words.len();
        for &word in words.iter().rev() {
            self.process_word(word, word_count)?;
        }
        self.correct_omitted_spaces()
    }

    fn process_word(&mut self, word: NodeId, word_count: usize) -> Result<()> {
        let tree = &self.mol.tree;
        self.word_rule =
            parent_word_rule(tree, word).ok_or_else(|| Error::new("Word outside a word rule"))?;
        // Handled case by case by the word rules.
        if tree.attr(word, "type") == Some("functionalTerm") {
            return Ok(());
        }
        let roots = tree.descendants_named(word, "root");
        if roots.len() > 1 {
            return Err(Error::new(format!(
                "Multiple roots, but only 0 or 1 were expected. Found: {}",
                roots.len()
            )));
        }
        let mut substituents = tree.descendants_named(word, "substituent");
        let mut brackets = tree.descendants_named(word, "bracket");
        let mut groups = tree.descendants_named(word, "group");
        for &group in &groups {
            let frag = self.resolve_group(group)?;
            self.apply_charge_and_oxidation_number(group, frag)?;
        }
        let mut parts_of_word: Vec<NodeId> = substituents.iter().chain(&roots).copied().collect();
        for &sub in &parts_of_word {
            self.apply_dl_prefixes(sub)?;
            // Before locant meaning, for alpha and beta of undefined anomers.
            self.process_carbohydrates(sub)?;
        }
        let tree = &self.mol.tree;
        let mut final_part = *tree
            .children(word)
            .last()
            .ok_or_else(|| Error::new("Empty word"))?;
        while !matches!(tree.name(final_part), "root" | "substituent") {
            final_part = *parts(tree, final_part)
                .last()
                .ok_or_else(|| Error::new("Unable to find the last part of the word"))?;
        }
        let with_brackets: Vec<NodeId> = parts_of_word.iter().chain(&brackets).copied().collect();
        for element in with_brackets {
            self.determine_locant_meaning(element, final_part)?;
        }
        for &sub in &parts_of_word {
            self.process_multipliers(sub)?;
            self.detect_conjunctive_suffixes(sub, &mut groups)?;
            self.match_locants_to_direct_features(sub)?;
            if let Some(&last) = self.mol.tree.children_named(sub, "group").last() {
                let mut suffixes = self.mol.tree.children_named(sub, "suffix");
                self.preliminary_suffixes(last, &mut suffixes)?;
            }
        }
        for &sub in substituents.clone().iter().rev() {
            if self.mol.tree.first_child_named(sub, "group").is_some() {
                continue;
            }
            // Hydro prefixes and the like belong in front of a ring group.
            let removed = self.move_hydro_substituent(sub)?
                || self.move_subtractive_prefix(sub)?
                || self.move_ring_bridge(sub)?;
            if !removed {
                return Err(Error::new("Encountered substituent with no group"));
            }
            substituents.retain(|&s| s != sub);
            parts_of_word.retain(|&s| s != sub);
        }
        // Functional replacement nomenclature goes here once ported.
        self.replace_acid_oxygens_by_words(final_part, word)?;
        if self.replace_by_prefixes(&mut groups, &mut substituents)? {
            parts_of_word = substituents.iter().chain(&roots).copied().collect();
        }
        self.handle_processor_group_irregularities(&groups)?;
        for &sub in &parts_of_word {
            self.process_hantzsch_widman(sub)?;
            self.refuse_unported(sub)?;
            self.process_fused_rings(sub)?;
            self.assign_element_symbol_locants(sub)?;
            self.process_ring_assemblies(sub)?;
            self.process_spiro(sub)?;
            self.check_ring_components_combined(sub)?;
        }
        for &sub in &parts_of_word {
            self.apply_lambda_convention(sub)?;
            self.handle_multi_radicals(sub)?;
        }
        self.bracket_amino_acids(&groups, &mut brackets);
        for &sub in &substituents {
            self.match_indirect_locants(sub)?;
            self.bracket_for_two_locants(sub, &mut brackets)?;
            self.bracket_to_previous_substituent(sub, &mut brackets)?;
        }
        for &root in &roots {
            self.match_indirect_locants(root)?;
        }
        for &sub in &parts_of_word {
            self.di_terminal_suffix_locants(sub)?;
            self.process_conjunctive_nomenclature(sub)?;
            let group = self
                .mol
                .tree
                .first_child_named(sub, "group")
                .ok_or_else(|| Error::new("Substituent without a group"))?;
            let suffixes = self.mol.tree.children_named(sub, "suffix");
            self.resolve_suffixes(group, &suffixes)?;
            if self.mol.tree.name(sub) == "substituent" {
                self.move_detachable_replacement(sub)?;
            }
        }
        // (tetramethyl)azanium is tetra(methyl)azanium.
        self.move_locants_out_of_brackets(&brackets)?;
        let mut children = parts(&self.mol.tree, word);
        if let Some(&first) = children.first() {
            self.bracket_for_two_multipliers(first, &mut brackets)?;
        }
        while children.len() == 1 {
            children = parts(&self.mol.tree, children[0]);
        }
        if let Some(&last) = children.last() {
            self.locants_of_multiplied_root(last)?;
        }
        // Implicit brackets may have been made.
        let with_brackets: Vec<NodeId> = parts_of_word.iter().chain(&brackets).copied().collect();
        for element in with_brackets {
            self.assign_locants_and_multipliers(element)?;
        }
        self.biochemical_linkages(&substituents, &mut brackets)?;
        self.word_level_multiplier(word, &roots, word_count)
    }
}
