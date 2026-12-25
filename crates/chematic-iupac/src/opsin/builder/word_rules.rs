//! What each word rule does with its resolved words (`StructureBuilder`).

use super::super::Error;
use super::super::build_state::BuildState;
use super::super::chem::{AtomId, FragId};
use super::super::fragment_tools::{is_chalcogen, is_numeric_locant};
use super::super::tree::{NodeId, Tree};
use super::{BuildResults, Result, missing};

const HYDROGEN: u8 = 1;
const BORON: u8 = 5;
const CARBON: u8 = 6;
const NITROGEN: u8 = 7;
const OXYGEN: u8 = 8;
const ALUMINIUM: u8 = 13;
const PHOSPHORUS: u8 = 15;
const SULFUR: u8 = 16;

pub(super) fn word_type(tree: &Tree, word: NodeId) -> Option<&str> {
    tree.attr(word, "type")
}

fn element_locant(text: &str) -> Option<(&str, &str)> {
    let symbols = ["Se", "Te", "O", "S"];
    let first = symbols.iter().find(|s| text.starts_with(*s))?;
    let rest = &text[first.len()..];
    symbols.contains(&rest).then_some((*first, rest))
}

fn is_element_symbol(text: &str) -> bool {
    let b = text.as_bytes();
    matches!(b, [u] if u.is_ascii_uppercase())
        || matches!(b, [u, l] if u.is_ascii_uppercase() && l.is_ascii_lowercase())
}

impl BuildState {
    pub(super) fn require_word_type(&self, word: NodeId, expected: &str) -> Result<()> {
        if word_type(&self.mol.tree, word) == Some(expected) {
            Ok(())
        } else {
            Err(Error::new(format!("A {expected} word was expected")))
        }
    }

    pub(super) fn word_at(words: &[NodeId], i: usize) -> Result<NodeId> {
        words.get(i).copied().ok_or_else(missing)
    }

    pub(super) fn smiles_fragment(
        &mut self,
        smiles: &str,
        kind: &str,
        labels: &str,
    ) -> Result<FragId> {
        let token = self.mol.detached_token(kind, "");
        self.mol.build_smiles(smiles, token, labels)
    }

    pub(super) fn functional_fragment(&mut self, element: NodeId) -> Result<FragId> {
        let tree = &self.mol.tree;
        let smiles = tree.attr(element, "value").ok_or_else(missing)?.to_string();
        let labels = tree.attr(element, "labels").unwrap_or("none").to_string();
        self.smiles_fragment(&smiles, "functionalClass", &labels)
    }

    pub(super) fn descendant_one(&self, from: NodeId, name: &str) -> Result<NodeId> {
        match self.mol.tree.descendants_named(from, name)[..] {
            [only] => Ok(only),
            ref other => Err(Error::new(format!(
                "Expected exactly 1 {name}. Found {}",
                other.len()
            ))),
        }
    }

    /// The count of a `multiplier` element under `word`, which is removed.
    pub(super) fn take_word_multiplier(&mut self, word: NodeId) -> Result<usize> {
        let found = self.mol.tree.descendants_named(word, "multiplier");
        if found.len() > 1 {
            return Err(Error::new("Expected 0 or 1 multiplier"));
        }
        let Some(&multiplier) = found.first() else {
            return Ok(1);
        };
        let count = self.multiplier_value(multiplier)?;
        self.mol.tree.detach(multiplier);
        Ok(count)
    }

    /// The locants written in a functional word, which are removed.
    pub(super) fn take_word_locants(&mut self, word: NodeId) -> Result<Vec<String>> {
        let found = self.mol.tree.descendants_named(word, "locant");
        if found.len() > 1 {
            return Err(Error::new("Expected 0 or 1 locant elements"));
        }
        let Some(&locant) = found.first() else {
            return Ok(Vec::new());
        };
        let text = self.mol.tree.value(locant);
        let text = text.strip_suffix('-').unwrap_or(&text);
        let values = text.split(',').map(str::to_string).collect();
        self.mol.tree.detach(locant);
        Ok(values)
    }

    pub(super) fn charge_and_protons(&mut self, atom: AtomId, charge: i32, protons: i32) {
        let a = self.mol.atom_mut(atom);
        a.charge += charge;
        a.protons += protons;
    }

    pub(super) fn neutralise(&mut self, atom: AtomId) {
        let a = self.mol.atom_mut(atom);
        a.charge = 0;
        a.protons = 0;
    }

    pub(super) fn default_or_first(&self, frag: FragId) -> Result<AtomId> {
        match self.mol.frag(frag).default_in_atom {
            Some(atom) => Ok(atom),
            None => self.mol.first_atom(frag),
        }
    }

    /// The atom of an out atom, choosing one if it has no definite atom yet.
    pub(super) fn radical_atom(&mut self, built: &BuildResults, i: usize) -> Result<AtomId> {
        let out = built.out_atom(&self.mol, i)?;
        if out.explicit {
            Ok(out.atom)
        } else {
            let frag = self.frag_of(out.atom);
            self.atom_for_unlocanted_radical(frag, out.atom, out.valency)
        }
    }

    /// The fragment of the whole name, and whether it names stereochemistry
    /// that has not been applied.
    pub(crate) fn build_fragment(&mut self) -> Result<FragId> {
        let rules = self.mol.tree.children_named(NodeId::ROOT, "wordRule");
        if rules.is_empty() {
            return Err(Error::new("Molecule contains no word rules"));
        }
        let mut rule_count = rules.len();
        for rule in rules {
            self.process_rule(rule, &mut rule_count)?;
        }
        let groups = self.mol.tree.descendants_named(NodeId::ROOT, "group");
        self.special_cases(&groups)?;
        self.oxidation_numbers(&groups)?;
        for frag in self.mol.managed.clone() {
            self.mol.convert_spare_valencies(frag)?;
        }
        for &frag in &self.mol.managed {
            self.mol.check_valencies(frag)?;
        }
        self.manipulate_stoichiometry()?;
        self.mol.make_hydrogens_explicit()?;
        let unified = self.mol.unified_fragment();
        self.process_stereochemistry(unified)?;
        if !self.mol.frag(unified).out_atoms.is_empty() {
            return Err(Error::new("Radicals are not converted to structures"));
        }
        Ok(unified)
    }

    pub(super) fn process_rule(&mut self, rule: NodeId, rule_count: &mut usize) -> Result<()> {
        for child in self.mol.tree.children_named(rule, "wordRule") {
            self.process_rule(child, rule_count)?;
        }
        let tree = &self.mol.tree;
        let kind = tree.attr(rule, "wordRule").ok_or_else(missing)?.to_string();
        let words: Vec<NodeId> = tree
            .children(rule)
            .iter()
            .copied()
            .filter(|&c| matches!(tree.name(c), "word" | "wordRule"))
            .collect();
        self.word_rule.clone_from(&kind);
        match kind.as_str() {
            "simple" => {
                for &word in &words {
                    if self.mol.tree.name(word) != "word" {
                        return Err(Error::new("Unexpected contents of 'simple' wordRule"));
                    }
                    self.require_word_type(word, "full")?;
                    self.resolve_word_or_bracket(word)?;
                }
                Ok(())
            }
            "substituent" => Err(Error::new("Radicals are not converted to structures")),
            "ester" | "multiEster" => self.ester(&words),
            "divalentFunctionalGroup" => self.divalent_functional_group(words),
            "monovalentFunctionalGroup" => self.monovalent_functional_group(&words),
            "functionalClassEster" => self.functional_class_ester(&words),
            "acidReplacingFunctionalGroup" => words
                .iter()
                .try_for_each(|&w| self.resolve_word_or_bracket(w)),
            "oxide" => self.oxide(&words),
            "carbonylDerivative" => self.carbonyl_derivative(&words),
            "anhydride" => self.anhydride(&words),
            "acidHalideOrPseudoHalide" => self.acid_halide(&words),
            "additionCompound" => self.addition_compound(&words),
            "glycol" => self.glycol(&words),
            "glycolEther" => self.glycol_ether(&words),
            "acetal" => self.acetal(&words),
            "potentialAlcoholEster" => {
                if !self.alcohol_ester(&words, *rule_count)? {
                    self.split_into_simple_rules(&words)?;
                    *rule_count += 1;
                }
                Ok(())
            }
            "cyclicPeptide" => self.cyclic_peptide(&words),
            "amineDiConjunctiveSuffix" => self.amine_di_conjunctive(&words),
            "polymer" => Err(Error::new("Polymer names are not supported")),
            _ => Err(Error::new("Unexpected word rule")),
        }
    }

    pub(super) fn ester(&mut self, words: &[NodeId]) -> Result<()> {
        let mut in_substituents = true;
        let mut substituents = BuildResults::default();
        let mut ates: Vec<(BuildResults, Option<String>)> = Vec::new();
        for &word in words {
            self.resolve_word_or_bracket(word)?;
            let built = BuildResults::new(&self.mol, word)?;
            if in_substituents && built.functional_atom_count() > 0 {
                in_substituents = false;
            }
            let locant = self.mol.tree.attr(word, "locant").map(str::to_string);
            if !in_substituents {
                if built.functional_atom_count() < 1 {
                    return Err(Error::new("ate group did not have any functional atoms"));
                }
                ates.push((built, locant));
                continue;
            }
            substituents.merge(self.ester_substituent(word, built, locant)?);
        }
        if ates.is_empty() {
            return Err(Error::new("Missing ate group in ester"));
        }
        let count = substituents.out_atom_count();
        if count == 0 {
            return Err(Error::new("Missing outatom on ester substituents"));
        }
        let places: usize = ates.iter().map(|(b, _)| b.functional_atom_count()).sum();
        if count > places {
            return Err(Error::new(
                "There are more radicals in the substituents than places to form esters",
            ));
        }
        if places > count && count % ates.len() != 0 {
            return Err(Error::new(
                "There are less radicals in the substituents than places to form esters",
            ));
        }
        for i in 0..count {
            self.form_ester(&mut substituents, &mut ates, i)?;
        }
        Ok(())
    }

    pub(super) fn form_ester(
        &mut self,
        substituents: &mut BuildResults,
        ates: &mut [(BuildResults, Option<String>)],
        i: usize,
    ) -> Result<()> {
        let at = i % ates.len();
        let wanted = substituents.out_atom(&self.mol, 0)?.locant;
        let ate_atom = match wanted {
            Some(locant) => self.functional_atom_at(&locant, &mut ates[at].0)?,
            None => {
                let atom = ates[at].0.functional_atom(0)?;
                ates[at].0.remove_functional_atom(&mut self.mol, 0)?;
                atom
            }
        };
        let (from, position) = match &ates[at].1 {
            None => (self.radical_atom(substituents, 0)?, 0),
            Some(locant) => {
                let mut found = None;
                for j in 0..substituents.out_atom_count() {
                    let atom = substituents.out_atom(&self.mol, j)?.atom;
                    if self.mol.atom_has_locant(atom, locant) {
                        found = Some((atom, j));
                        break;
                    }
                }
                found.ok_or_else(|| {
                    Error::new(format!(
                        "Unable to find substituent with locant: {locant} to form ester"
                    ))
                })?
            }
        };
        self.mol.create_bond(ate_atom, from, 1)?;
        substituents.remove_out_atom(&mut self.mol, position)?;
        self.neutralise(ate_atom);
        Ok(())
    }

    pub(super) fn ester_substituent(
        &mut self,
        word: NodeId,
        mut built: BuildResults,
        locant: Option<String>,
    ) -> Result<BuildResults> {
        self.require_word_type(word, "substituent")?;
        // e.g. ethylidene dipropanoate
        let mut traditional = false;
        for i in (0..built.out_atom_count()).rev() {
            let (frag, at) = built.locate(&self.mol, i)?;
            if self.mol.frag(frag).out_atoms[at].valency > 1 {
                self.mol.split_out_atom(frag, at);
                traditional = true;
            }
        }
        if traditional {
            built = BuildResults::new(&self.mol, word)?;
        }
        match built.out_atom_count() {
            0 => {
                return Err(Error::new(
                    "Substituent was expected to have at least one outAtom",
                ));
            }
            1 => {
                if let Some(locant) = locant {
                    let (frag, at) = built.locate(&self.mol, 0)?;
                    self.mol.frag_mut(frag).out_atoms[at].locant = Some(locant);
                }
            }
            _ => {}
        }
        Ok(built)
    }

    pub(super) fn divalent_functional_group(&mut self, mut words: Vec<NodeId>) -> Result<()> {
        let (mut one, mut two, index) = self.divalent_radicals(&mut words)?;
        let term = Self::word_at(&words, index)?;
        self.require_word_type(term, "functionalTerm")?;
        let group = self.descendant_one(term, "functionalGroup")?;
        let smiles = self
            .mol
            .tree
            .attr(group, "value")
            .ok_or_else(missing)?
            .to_string();
        let linker = self.smiles_fragment(&smiles, "functionalClass", "none")?;
        let out1 = self.radical_atom(&one, 0)?;
        one.remove_out_atom(&mut self.mol, 0)?;
        let out2 = match &mut two {
            Some(two) => {
                let atom = self.radical_atom(two, 0)?;
                two.remove_out_atom(&mut self.mol, 0)?;
                atom
            }
            None => {
                let atom = self.radical_atom(&one, 0)?;
                one.remove_out_atom(&mut self.mol, 0)?;
                atom
            }
        };
        let head = self.mol.first_atom(linker)?;
        if self.mol.frag(linker).out_atoms.len() == 1 {
            // Peroxide and the like are linkers.
            let tail = self.mol.frag(linker).out_atoms[0].atom;
            self.mol.create_bond(out1, tail, 1)?;
            self.mol.remove_out_atom(linker, 0);
            self.mol.create_bond(out2, head, 1)?;
        } else if out1 != out2 {
            self.mol.create_bond(out1, head, 1)?;
            self.mol.create_bond(out2, head, 1)?;
        } else {
            self.mol.create_bond(out1, head, 2)?;
        }
        self.mol.incorporate(linker, self.frag_of(out1))
    }

    pub(super) fn divalent_radicals(
        &mut self,
        words: &mut Vec<NodeId>,
    ) -> Result<(BuildResults, Option<BuildResults>, usize)> {
        let mut index = 0;
        let first = Self::word_at(words, 0)?;
        self.require_word_type(first, "substituent")?;
        self.resolve_word_or_bracket(first)?;
        let one = BuildResults::new(&self.mol, first)?;
        let single = |state: &Self, built: &BuildResults, i: usize| -> Result<()> {
            if built.out_atom(&state.mol, i)?.valency == 1 {
                Ok(())
            } else {
                Err(Error::new("OutAtom has unexpected valency. Expected 1"))
            }
        };
        single(self, &one, 0)?;
        let mut two = None;
        if one.out_atom_count() == 2 {
            single(self, &one, 1)?; // tetramethylene sulfone
        } else {
            if one.out_atom_count() != 1 {
                return Err(Error::new("Expected one outAtom"));
            }
            index += 1;
            let word = Self::word_at(words, index)?;
            if word_type(&self.mol.tree, word) == Some("functionalTerm") {
                // methyl sulfoxide
                let clone = self.mol.clone_element(first, 0)?;
                self.mol.tree.insert_after(first, clone);
                words.insert(1, clone);
            } else {
                self.resolve_word_or_bracket(word)?;
            }
            let built = BuildResults::new(&self.mol, Self::word_at(words, index)?)?;
            if built.out_atom_count() != 1 {
                return Err(Error::new("Expected one outAtom"));
            }
            single(self, &built, 0)?;
            two = Some(built);
        }
        index += 1;
        Ok((one, two, index))
    }

    /// The monovalent groups of the functional words, one per occurrence.
    pub(super) fn functional_groups_of(&mut self, words: &[NodeId]) -> Result<(Vec<FragId>, bool)> {
        let mut fragments = Vec::new();
        let mut mono = false;
        for &word in words {
            let group = self.descendant_one(word, "functionalGroup")?;
            let frag = self.standalone_group(group)?;
            fragments.push(frag);
            if let Some(multiplier) = self.mol.tree.previous_sibling(group) {
                let count = self.multiplier_value(multiplier)?;
                mono |= count == 1;
                for _ in 1..count {
                    fragments.push(self.mol.copy_fragment(frag, 0)?);
                }
                self.mol.tree.detach(multiplier);
            }
        }
        Ok((fragments, mono))
    }

    pub(super) fn standalone_group(&mut self, group: NodeId) -> Result<FragId> {
        let smiles = self
            .mol
            .tree
            .attr(group, "value")
            .ok_or_else(missing)?
            .to_string();
        let frag = self.smiles_fragment(&smiles, "functionalClass", "none")?;
        if self.mol.tree.attr(group, "type") == Some("monoValentStandaloneGroup") {
            // Make cyanide and the like neutral.
            let atom = self.default_or_first(frag)?;
            self.charge_and_protons(atom, 1, 1);
        }
        Ok(frag)
    }

    pub(super) fn monovalent_functional_group(&mut self, words: &[NodeId]) -> Result<()> {
        let first = Self::word_at(words, 0)?;
        self.resolve_word_or_bracket(first)?;
        // ylidene becomes diyl
        for group in self.mol.tree.descendants_named(first, "group") {
            let frag = self.mol.group_frag(group)?;
            for i in (0..self.mol.frag(frag).out_atoms.len()).rev() {
                if self.mol.frag(frag).out_atoms[i].valency > 1 {
                    self.mol.split_out_atom(frag, i);
                }
            }
        }
        let mut substituent = BuildResults::new(&self.mol, first)?;
        let (mut fragments, _) = self.functional_groups_of(&words[1..])?;
        let count = substituent.out_atom_count();
        if count > fragments.len() {
            // isophthaloyl chloride
            let &[only] = &fragments[..] else {
                return Err(Error::new(
                    "Incorrect number of functional groups to balance outAtoms",
                ));
            };
            for _ in 1..count {
                fragments.push(self.mol.copy_fragment(only, 0)?);
            }
        } else if fragments.len() > count {
            return Err(Error::new(
                "There are more function groups to attach than positions",
            ));
        }
        for &ide in fragments.iter().take(count) {
            let ide_atom = self.default_or_first(ide)?;
            let at = self.radical_atom(&substituent, 0)?;
            self.mol.create_bond(ide_atom, at, 1)?;
            substituent.remove_out_atom(&mut self.mol, 0)?;
            self.mol.incorporate(ide, self.frag_of(at))?;
        }
        Ok(())
    }

    pub(super) fn functional_class_ester(&mut self, words: &[NodeId]) -> Result<()> {
        let first = Self::word_at(words, 0)?;
        self.require_word_type(first, "full")?;
        self.resolve_word_or_bracket(first)?;
        let mut acid = BuildResults::new(&self.mol, first)?;
        if acid.functional_atom_count() == 0 {
            return Err(Error::new("No functionalAtoms detected"));
        }
        let last = words.len().saturating_sub(1);
        if last < 2 || word_type(&self.mol.tree, words[last]) != Some("functionalTerm") {
            return Err(Error::new("'ester' not found where it was expected"));
        }
        for &word in &words[1..last] {
            let tree = &self.mol.tree;
            if word_type(tree, word) != Some("substituent") {
                if word_type(tree, word) == Some("functionalTerm")
                    && tree
                        .attr(word, "value")
                        .is_some_and(|v| v.eq_ignore_ascii_case("ester"))
                {
                    continue;
                }
                return Err(Error::new("Unexpected word in functionalClassEster"));
            }
            self.esterify_acid(word, &mut acid)?;
        }
        Ok(())
    }

    pub(super) fn esterify_acid(&mut self, word: NodeId, acid: &mut BuildResults) -> Result<()> {
        self.resolve_word_or_bracket(word)?;
        let mut substituent = BuildResults::new(&self.mol, word)?;
        let count = substituent.out_atom_count();
        if acid.functional_atom_count() < count {
            return Err(Error::new("Insufficient functionalAtoms on acid"));
        }
        for j in 0..count {
            let atom = match self.mol.tree.attr(word, "locant").map(str::to_string) {
                Some(locant) => self.functional_atom_at(&locant, acid)?,
                None => {
                    let atom = acid.functional_atom(0)?;
                    acid.remove_functional_atom(&mut self.mol, 0)?;
                    atom
                }
            };
            if substituent.out_atom(&self.mol, j)?.valency != 1 {
                return Err(Error::new(
                    "Substituent was expected to have an outgoing valency of 1",
                ));
            }
            let from = self.radical_atom(&substituent, j)?;
            self.mol.create_bond(atom, from, 1)?;
            if self.mol.atom(atom).charge == -1 {
                self.neutralise(atom);
            }
        }
        for j in (0..substituent.out_atom_count()).rev() {
            substituent.remove_out_atom(&mut self.mol, j)?;
        }
        Ok(())
    }

    pub(super) fn follows_alkali_metal(&self, word: NodeId) -> bool {
        let tree = &self.mol.tree;
        let only = |n: NodeId, name: &str| match tree.children(n) {
            &[child] if tree.name(child) == name => Some(child),
            _ => None,
        };
        tree.parent(word)
            .and_then(|rule| tree.previous_sibling(rule))
            .and_then(|rule| only(rule, "word"))
            .and_then(|w| only(w, "root"))
            .and_then(|r| only(r, "group"))
            .filter(|&g| tree.attr(g, "type") == Some("elementaryAtom"))
            .and_then(|g| self.mol.group_frags.get(&g))
            .and_then(|&f| self.mol.first_atom(f).ok())
            // Li, Na, K, Rb, Cs
            .is_some_and(|a| matches!(self.mol.atom(a).element, 3 | 11 | 19 | 37 | 55))
    }

    pub(super) fn glycol(&mut self, words: &[NodeId]) -> Result<()> {
        let first = Self::word_at(words, 0)?;
        self.resolve_word_or_bracket(first)?;
        let group = self.group_of_word_or_rule(first)?;
        let diradical = self.mol.group_frag(group)?;
        if self.mol.frag(diradical).out_atoms.len() != 2 {
            return Err(Error::new("Glycol class names expect two outAtoms"));
        }
        let term = Self::word_at(words, 1)?;
        self.require_word_type(term, "functionalTerm")?;
        let class = self.descendant_one(term, "functionalClass")?;
        let smiles = self
            .mol
            .tree
            .attr(class, "value")
            .ok_or_else(missing)?
            .to_string();
        for (i, smiles) in [smiles.as_str(), "O"].into_iter().enumerate() {
            let out = self.mol.frag(diradical).out_atoms[i].clone();
            let atom = if out.explicit {
                out.atom
            } else {
                self.atom_for_unlocanted_radical(diradical, out.atom, out.valency)?
            };
            let added = self.smiles_fragment(smiles, "functionalClass", "none")?;
            if out.valency != 1 {
                return Err(Error::new("OutAtom has unexpected valency. Expected 1"));
            }
            let head = self.mol.first_atom(added)?;
            self.mol.create_bond(atom, head, 1)?;
            self.mol.incorporate(added, diradical)?;
        }
        self.mol.remove_out_atom(diradical, 1);
        self.mol.remove_out_atom(diradical, 0);
        Ok(())
    }

    pub(super) fn glycol_ether(&mut self, words: &[NodeId]) -> Result<()> {
        let glycol = Self::word_at(words, 0)?;
        self.resolve_word_or_bracket(glycol)?;
        self.require_word_type(glycol, "full")?;
        let mut attach = Vec::new();
        for &word in &words[1..] {
            if word_type(&self.mol.tree, word) != Some("functionalTerm") {
                self.resolve_word_or_bracket(word)?;
                attach.push(word);
            } else if !self
                .mol
                .tree
                .attr(word, "value")
                .is_some_and(|v| v.eq_ignore_ascii_case("ether"))
            {
                return Err(Error::new("Unexpected word in glycol ether"));
            }
        }
        if attach.is_empty() {
            return Err(Error::new("Glycol ether without substituents"));
        }
        let group = self.group_of_word_or_rule(glycol)?;
        let hydroxy = self.mol.hydroxy_groups(self.mol.group_frag(group)?)?;
        if hydroxy.len() < attach.len() {
            return Err(Error::new("Insufficient hydroxy groups to form ethers"));
        }
        for (word, &oxygen) in attach.into_iter().zip(&hydroxy) {
            let mut built = BuildResults::new(&self.mol, word)?;
            if built.out_atom_count() > 0 {
                let atom = built.out_atom(&self.mol, 0)?.atom;
                self.mol.create_bond(oxygen, atom, 1)?;
                built.remove_out_atom(&mut self.mol, 0)?;
            } else if built.functional_atom_count() > 0 {
                let ate = built.functional_atom(0)?;
                self.neutralise(ate);
                built.remove_functional_atom(&mut self.mol, 0)?;
                self.mol.replace_with_existing_atom(oxygen, ate)?;
            } else {
                return Err(Error::new("Neither an ether nor an ester could be formed"));
            }
        }
        Ok(())
    }

    pub(super) fn acetal(&mut self, words: &[NodeId]) -> Result<()> {
        let last = words.len().checked_sub(1).ok_or_else(missing)?;
        for &word in &words[..last] {
            self.resolve_word_or_bracket(word)?;
        }
        let mut substituents = BuildResults::default();
        for &word in &words[1.min(last)..last] {
            let built = BuildResults::new(&self.mol, word)?;
            match built.out_atom_count() {
                0 => {
                    return Err(Error::new(
                        "Substituent was expected to have at least one outAtom",
                    ));
                }
                1 => {
                    if let Some(locant) = self.mol.tree.attr(word, "locant").map(str::to_string) {
                        let (frag, at) = built.locate(&self.mol, 0)?;
                        self.mol.frag_mut(frag).out_atoms[at].locant = Some(locant);
                    }
                }
                _ => {}
            }
            substituents.merge(built);
        }
        let group = self.group_of_word_or_rule(Self::word_at(words, 0)?)?;
        let root = self.mol.group_frag(group)?;
        let mut oxygens = self.carbonyl_oxygens(root, &[])?;
        let class = self.descendant_one(words[last], "functionalClass")?;
        let name = self.mol.tree.value(class);
        let mut elements: Vec<String> = self
            .mol
            .tree
            .attr(class, "value")
            .ok_or_else(missing)?
            .split(',')
            .map(str::to_string)
            .collect();
        let mut count = 1;
        if let Some(before) = self.mol.tree.previous_sibling(class) {
            if self.mol.tree.name(before) == "multiplier" {
                count = self.multiplier_value(before)?;
            } else {
                self.replace_acetal_chalcogens(class, &mut elements)?;
            }
        }
        if oxygens.len() < count {
            return Err(Error::new(format!(
                "Insufficient carbonyls to form {count} {name}"
            )));
        }
        let hemi = name.contains("hemi");
        let mut acetals = Vec::new();
        for _ in 0..count {
            acetals.push(self.form_acetal(&mut oxygens, &elements)?);
        }
        let bonds = if hemi { count } else { 2 * count };
        if substituents.out_atom_count() != bonds {
            return Err(Error::new(format!(
                "incorrect number of substituents when forming {name}"
            )));
        }
        self.connect_to_acetals(acetals, substituents, hemi)
    }

    pub(super) fn replace_acetal_chalcogens(
        &self,
        class: NodeId,
        elements: &mut [String],
    ) -> Result<()> {
        let tree = &self.mol.tree;
        let only_two = || Error::new("An acetal only has two oxygens");
        let parent = tree.parent(class).ok_or_else(missing)?;
        let mut current = tree.children(parent).first().copied();
        let mut multiplier = 1;
        if let Some(c) = current
            && tree.name(c) == "multiplier"
        {
            multiplier = self.multiplier_value(c)?;
            if multiplier > 2 {
                return Err(only_two());
            }
            current = tree.next_sibling(c);
        }
        let mut i = 0;
        while let Some(c) = current
            && c != class
        {
            if tree.name(c) != "group" {
                return Err(Error::new("Unexpected element before acetal"));
            }
            for _ in 0..multiplier {
                let element = elements.get_mut(i).ok_or_else(only_two)?;
                if element != "O" {
                    return Err(Error::new("Replacement on acetal can only replace oxygen"));
                }
                *element = tree.attr(c, "value").ok_or_else(missing)?.to_string();
                i += 1;
            }
            current = tree.next_sibling(c);
        }
        Ok(())
    }

    pub(super) fn form_acetal(
        &mut self,
        oxygens: &mut Vec<AtomId>,
        elements: &[String],
    ) -> Result<FragId> {
        let oxygen = *oxygens.first().ok_or_else(missing)?;
        let &carbon = self.mol.neighbours(oxygen).first().ok_or_else(missing)?;
        self.mol.remove_atom_and_bonds(oxygen);
        oxygens.remove(0);
        let acetal = self.smiles_fragment(&elements.join("."), "", "none")?;
        self.mol.assign_element_locants(acetal, &[])?;
        let atoms = self.mol.frag(acetal).atoms.clone();
        let [one, two, ..] = atoms[..] else {
            return Err(Error::new("Acetal fragment needs two atoms"));
        };
        self.mol.create_bond(carbon, one, 1)?;
        self.mol.create_bond(carbon, two, 1)?;
        self.mol.incorporate(acetal, self.frag_of(carbon))?;
        Ok(acetal)
    }

    pub(super) fn connect_to_acetals(
        &mut self,
        acetals: Vec<FragId>,
        mut substituents: BuildResults,
        hemi: bool,
    ) -> Result<()> {
        // The atoms of each acetal, which by now belong to the parent.
        let mut acetals: Vec<(Vec<AtomId>, usize)> = acetals
            .into_iter()
            .map(|f| (self.mol.frag(f).atoms.clone(), 0))
            .collect();
        let free_end = |state: &Self, atoms: &[AtomId]| {
            atoms
                .iter()
                .copied()
                .take(2)
                .find(|&a| state.mol.atom(a).bonds.len() == 1)
        };
        for i in (0..substituents.out_atom_count()).rev() {
            let out = substituents.out_atom(&self.mol, i)?;
            substituents.remove_out_atom(&mut self.mol, i)?;
            let unsuitable = || Error::new("Unable to find suitable acetal atom");
            let (which, atom) = match &out.locant {
                Some(locant) if is_numeric_locant(locant) => acetals
                    .iter()
                    .enumerate()
                    .find_map(|(n, (atoms, _))| {
                        let &first = atoms.first()?;
                        self.mol.depth_first_non_suffix_locant(first, locant)?;
                        Some((n, free_end(self, atoms)?))
                    })
                    .ok_or_else(unsuitable)?,
                Some(locant) => acetals
                    .iter()
                    .enumerate()
                    .find_map(|(n, (atoms, _))| {
                        atoms
                            .iter()
                            .copied()
                            .find(|&a| self.mol.atom_has_locant(a, locant))
                            .map(|a| (n, a))
                    })
                    .ok_or_else(unsuitable)?,
                None => (
                    0,
                    acetals
                        .first()
                        .and_then(|(atoms, _)| free_end(self, atoms))
                        .ok_or_else(unsuitable)?,
                ),
            };
            self.mol.create_bond(out.atom, atom, out.valency)?;
            let used = &mut acetals[which].1;
            *used += 1;
            if *used >= 2 || hemi {
                acetals.remove(which);
            }
        }
        Ok(())
    }

    pub(super) fn alcohol_ester(&mut self, words: &[NodeId], rule_count: usize) -> Result<bool> {
        for &word in words {
            self.require_word_type(word, "full")?;
            self.resolve_word_or_bracket(word)?;
        }
        let ates = words.len().checked_sub(1).filter(|&n| n > 0);
        let ates = ates.ok_or_else(|| Error::new("potentialAlcoholEster without ate words"))?;
        let group = self.group_of_word_or_rule(words[0])?;
        let alcohol = self.mol.group_frag(group)?;
        let hydroxy = self.mol.hydroxy_groups(alcohol)?;
        let mut chosen: Vec<AtomId> = Vec::new();
        let mut built = Vec::new();
        for &word in &words[1..] {
            let results = BuildResults::new(&self.mol, word)?;
            if !self.is_ate_group_for_alcohol(word, &results)? {
                return Ok(false);
            }
            self.choose_hydroxy(words.len(), word, alcohol, &hydroxy, &mut chosen)?;
            built.push(results);
        }
        if !self.fill_hydroxy(alcohol, &hydroxy, ates, &mut chosen)? {
            return Ok(false);
        }
        for (i, mut results) in built.into_iter().enumerate() {
            let ate_group = self.group_of_word_or_rule(words[i + 1])?;
            if !self.has_attr(ate_group, "numberOfFunctionalAtomsToRemove") && rule_count == 1 {
                for j in (1..results.functional_atom_count()).rev() {
                    let atom = results.functional_atom(j)?;
                    results.remove_functional_atom(&mut self.mol, j)?;
                    self.neutralise(atom);
                }
            }
            let atom = results.functional_atom(0)?;
            results.remove_functional_atom(&mut self.mol, 0)?;
            self.neutralise(atom);
            self.mol.replace_with_existing_atom(atom, chosen[i])?;
        }
        Ok(true)
    }

    pub(super) fn fill_hydroxy(
        &self,
        alcohol: FragId,
        hydroxy: &[AtomId],
        ates: usize,
        chosen: &mut Vec<AtomId>,
    ) -> Result<bool> {
        if chosen.len() < ates {
            if !chosen.is_empty() {
                return Err(Error::new(
                    "Either all or none of the esters should be locanted",
                ));
            }
            let enough = hydroxy.len() == ates
                || hydroxy.len() > ates
                    && (self.mol.all_atoms_equivalent(&hydroxy)
                        || self.group_name(alcohol) == "glycerol");
            if !enough {
                return Ok(false);
            }
            chosen.extend(&hydroxy[..ates]);
        }
        Ok(true)
    }

    pub(super) fn choose_hydroxy(
        &self,
        word_count: usize,
        word: NodeId,
        alcohol: FragId,
        hydroxy: &[AtomId],
        chosen: &mut Vec<AtomId>,
    ) -> Result<()> {
        if let Some(locant) = self.mol.tree.attr(word, "locant") {
            let usable =
                |a: AtomId, chosen: &[AtomId]| hydroxy.contains(&a) && !chosen.contains(&a);
            let mut atom = self.mol.require_locant(alcohol, locant)?;
            if !usable(atom, chosen) {
                atom = self.mol.require_locant(alcohol, &format!("O{locant}"))?;
            }
            if !usable(atom, chosen) {
                return Err(Error::new(format!(
                    "{locant} did not point to a hydroxy group to be used for ester formation"
                )));
            }
            chosen.push(atom);
        } else if word_count == 2
            && let Some(atom) = self.mol.atom_by_locant(alcohol, "O5'")
            && hydroxy.contains(&atom)
        {
            chosen.push(atom);
        }
        Ok(())
    }

    pub(super) fn is_ate_group_for_alcohol(
        &self,
        word: NodeId,
        results: &BuildResults,
    ) -> Result<bool> {
        let tree = &self.mol.tree;
        if results.functional_atom_count() == 0 {
            return Ok(false);
        }
        if tree.attr(word, "locant").is_some() {
            return Ok(true);
        }
        if results.functional_atom_count() == 1 {
            // Trifluoroacetates are usually salts.
            let value = tree.attr(word, "value").unwrap_or_default().to_lowercase();
            let salt = ["trifluoro", "tri-fluoro"].iter().any(|head| {
                ["acetate", "acetat", "-acetate", "-acetat"]
                    .iter()
                    .any(|tail| value.ends_with(&format!("{head}{tail}")))
            });
            return Ok(!salt);
        }
        let group = self.group_of_word_or_rule(word)?;
        let name = tree.value(group).to_lowercase();
        let stem = name
            .strip_prefix("ortho-")
            .or_else(|| name.strip_prefix("ortho"))
            .unwrap_or(&name);
        Ok(matches!(
            stem,
            "bor" | "phosphor" | "phosphat" | "phosphate" | "phosphit" | "phosphite"
        ) || matches!(
            name.as_str(),
            "carbam"
                | "carbon"
                | "sulfur"
                | "sulfat"
                | "sulfate"
                | "sulfit"
                | "sulfite"
                | "diphosphat"
                | "diphosphate"
                | "triphosphat"
                | "triphosphate"
        ))
    }

    pub(super) fn split_into_simple_rules(&mut self, words: &[NodeId]) -> Result<()> {
        let first = Self::word_at(words, 0)?;
        let tree = &mut self.mol.tree;
        let rule = tree.parent(first).ok_or_else(missing)?;
        let value = |tree: &Tree, w: NodeId| tree.attr(w, "value").unwrap_or_default().to_string();
        tree.set_attr(rule, "wordRule", "simple");
        let text = value(tree, first);
        tree.set_attr(rule, "value", text);
        let new = tree.create("wordRule", "");
        tree.set_attr(new, "type", "full");
        tree.set_attr(new, "wordRule", "simple");
        let text = value(tree, Self::word_at(words, 1)?);
        tree.set_attr(new, "value", text);
        tree.insert_after(rule, new);
        for &word in &words[1..] {
            if let Some(locant) = tree.attr(word, "locant") {
                return Err(Error::new(format!(
                    "Unable to assign locant {locant}: alcohol ester formation was not possible"
                )));
            }
            tree.detach(word);
            tree.add_child(new, word);
        }
        Ok(())
    }

    pub(super) fn cyclic_peptide(&mut self, words: &[NodeId]) -> Result<()> {
        let &[_, peptide] = words else {
            return Err(Error::new("Expected 2 words in a cyclic peptide name"));
        };
        self.resolve_word_or_bracket(peptide)?;
        let mut built = BuildResults::new(&self.mol, peptide)?;
        if built.out_atom_count() != 1 {
            return Err(Error::new("Cyclic peptide building expected 1 outAtom"));
        }
        let out = self.radical_atom(&built, 0)?;
        let tree = &self.mol.tree;
        let acids: Vec<NodeId> = tree
            .descendants_named(peptide, "group")
            .into_iter()
            .filter(|&g| tree.attr(g, "type") == Some("aminoAcid"))
            .collect();
        if acids.len() < 2 {
            return Err(Error::new(
                "Cyclic peptide requires at least two amino acids",
            ));
        }
        let into = self.default_or_first(self.mol.group_frag(acids[0])?)?;
        let order = built.out_atom(&self.mol, 0)?.valency;
        self.mol.create_bond(out, into, order)?;
        built.remove_out_atom(&mut self.mol, 0)
    }

    pub(super) fn amine_di_conjunctive(&mut self, words: &[NodeId]) -> Result<()> {
        for &word in words {
            self.require_word_type(word, "full")?;
            self.resolve_word_or_bracket(word)?;
        }
        if words.len() != 3 {
            return Err(Error::new("amineDiConjunctiveSuffix expects 3 words"));
        }
        let acid = self.group_of_word_or_rule(words[0])?;
        let amine = self
            .mol
            .frag(self.mol.group_frag(acid)?)
            .default_in_atom
            .ok_or_else(|| Error::new("Unknown position of the amino acid amine"))?;
        for &word in &words[1..] {
            let group = self.group_of_word_or_rule(word)?;
            let frag = self.mol.group_frag(group)?;
            if self.mol.tree.attr(word, "locant").is_some_and(|l| l != "N") {
                return Err(Error::new("Locant expected to be N"));
            }
            let from = self.mol.last_non_suffix_carbon(frag).ok_or_else(|| {
                Error::new("Unable to find non suffix carbon with sufficient valency")
            })?;
            self.mol.create_bond(from, amine, 1)?;
        }
        Ok(())
    }

    /// The functional atom a locant such as `O`, `S` or `4` picks out.
    pub(super) fn functional_atom_at(
        &mut self,
        locant: &str,
        built: &mut BuildResults,
    ) -> Result<AtomId> {
        let count = built.functional_atom_count();
        let missing_atom = || {
            Error::new(format!(
                "Cannot find functional atom with locant: {locant} to form an ester with"
            ))
        };
        let atoms: Vec<AtomId> = (0..count)
            .map(|i| built.functional_atom(i))
            .collect::<Result<_>>()?;
        let found = if let Some((carbonyl, element)) = element_locant(locant) {
            atoms.iter().position(|&a| {
                let bonds = &self.mol.atom(a).bonds;
                self.mol.symbol(a) == element
                    && bonds.len() == 1
                    && self.mol.symbol(self.mol.bond(bonds[0]).other(a)) == carbonyl
            })
        } else {
            atoms
                .iter()
                .position(|&a| self.mol.atom_has_locant(a, locant))
                .or_else(|| {
                    is_numeric_locant(locant).then_some(())?;
                    atoms
                        .iter()
                        .position(|&a| self.mol.depth_first_non_suffix_locant(a, locant).is_some())
                })
        };
        if let Some(i) = found {
            built.remove_functional_atom(&mut self.mol, i)?;
            self.forget_ambiguous(atoms[i]);
            return Ok(atoms[i]);
        }
        let symbol_locant = locant.trim_end_matches('\'');
        if is_numeric_locant(locant)
            || element_locant(locant).is_some()
            || !is_element_symbol(symbol_locant)
        {
            return Err(missing_atom());
        }
        let is_symbol = symbol_locant == locant;
        for (i, &atom) in atoms.iter().enumerate() {
            if is_symbol && self.mol.symbol(atom) == locant {
                built.remove_functional_atom(&mut self.mol, i)?;
                return Ok(atom);
            }
            let Some(others) = self.mol.atom(atom).ambiguous_elements.clone() else {
                continue;
            };
            let other = others.into_iter().find(|&a| {
                self.mol.atom_has_locant(a, locant) || is_symbol && self.mol.symbol(a) == locant
            });
            if let Some(other) = other {
                // Swap the two so that this atom is the element asked for.
                let mine = self.mol.atom(atom).locants().to_vec();
                let theirs = self.mol.atom(other).locants().to_vec();
                self.mol.clear_locants(atom);
                self.mol.clear_locants(other);
                for l in theirs {
                    self.mol.add_locant(atom, l);
                }
                for l in mine {
                    self.mol.add_locant(other, l);
                }
                let element = self.mol.atom(atom).element;
                self.mol.atom_mut(atom).element = self.mol.atom(other).element;
                self.mol.atom_mut(other).element = element;
                built.remove_functional_atom(&mut self.mol, i)?;
                self.forget_ambiguous(atom);
                return Ok(atom);
            }
        }
        Err(missing_atom())
    }

    /// `atom` is no longer one of the atoms of uncertain element.
    pub(super) fn forget_ambiguous(&mut self, atom: AtomId) {
        let Some(group) = self.mol.atom(atom).ambiguous_elements.clone() else {
            return;
        };
        for member in group {
            if let Some(list) = self.mol.atom_mut(member).ambiguous_elements.as_mut() {
                list.retain(|&a| a != atom);
            }
        }
    }

    pub(super) fn group_of_word_or_rule(&self, element: NodeId) -> Result<NodeId> {
        let tree = &self.mol.tree;
        match tree.name(element) {
            "wordRule" => {
                let word = tree
                    .descendants_named(element, "word")
                    .into_iter()
                    .rfind(|&w| word_type(tree, w) != Some("functionalTerm"))
                    .ok_or_else(|| Error::new("Word element not found where expected"))?;
                self.right_most_group(word)
            }
            "word" => self.right_most_group(element),
            _ => Err(Error::new("Expected word or wordRule")),
        }
    }

    /// Fix ups that depend on what a group ended up bonded to.
    pub(super) fn special_cases(&mut self, groups: &[NodeId]) -> Result<()> {
        for &group in groups {
            let tree = &self.mol.tree;
            let subtype = tree.attr(group, "subType");
            let kind = tree.attr(group, "type");
            if subtype == Some("oxidoLike") {
                self.oxido(self.mol.group_frag(group)?)?;
            } else if kind == Some("aminoAcid") {
                self.charge_amino_acid_onium(group)?;
            } else if subtype == Some("biochemical") {
                self.charge_purine(group)?;
            } else {
                let smiles = match tree.value(group).as_str() {
                    "borodeuteride" | "borodeuterid" => "[2H]",
                    "borotritide" | "borotritid" => "[3H]",
                    _ => continue,
                };
                let frag = self.mol.group_frag(group)?;
                let first = self.mol.first_atom(frag)?;
                for _ in 0..self.mol.substitutable_hydrogens(first) {
                    let isotope = self.smiles_fragment(smiles, "", "none")?;
                    let head = self.mol.first_atom(isotope)?;
                    self.mol.create_bond(first, head, 1)?;
                    self.mol.incorporate(isotope, frag)?;
                }
            }
        }
        Ok(())
    }

    pub(super) fn charge_purine(&mut self, group: NodeId) -> Result<()> {
        let name = self.mol.tree.value(group);
        let frag = self.mol.group_frag(group)?;
        let purine = [
            "adenosin",
            "guanosin",
            "inosin",
            "thioinosin",
            "xanthosin",
            "nucleocidin",
        ]
        .contains(&name.as_str())
            || ["adenylic", "guanylic", "inosinic", "xanthylic"]
                .iter()
                .any(|p| name.contains(p))
            || [
                "adenylyl",
                "adenosyl",
                "guanylyl",
                "guanosyl",
                "inosinylyl",
                "inosyl",
                "xanthylyl",
                "xanthosyl",
            ]
            .iter()
            .any(|s| name.ends_with(s));
        if let Some(atom) = self.mol.atom_by_locant(frag, "7")
            && purine
        {
            let a = self.mol.atom(atom);
            if a.element == NITROGEN
                && a.spare_valency
                && a.bonds.len() == 3
                && self.mol.incoming_valency(atom) == 3
                && a.charge == 0
            {
                self.charge_and_protons(atom, 1, 1);
            }
        }
        Ok(())
    }

    pub(super) fn charge_amino_acid_onium(&mut self, group: NodeId) -> Result<()> {
        for atom in self.mol.frag(self.mol.group_frag(group)?).atoms.clone() {
            let a = self.mol.atom(atom);
            if is_chalcogen(a.element)
                && a.element != OXYGEN
                && a.bonds.len() == 3
                && self.mol.incoming_valency(atom) == 3
                && a.charge == 0
            {
                self.charge_and_protons(atom, 1, 1);
            }
        }
        Ok(())
    }

    /// `oxido` is an oxo when bonded to some atoms.
    pub(super) fn oxido(&mut self, frag: FragId) -> Result<()> {
        let oxygen = self.mol.first_atom(frag)?;
        let &[bond] = &self.mol.atom(oxygen).bonds[..] else {
            return Ok(());
        };
        let other = self.mol.bond(bond).other(oxygen);
        // e.g. not oxido(trioxo)ruthenium
        let has_oxo = self.mol.neighbours(other).into_iter().any(|n| {
            let token = self.mol.frag(self.frag_of(n)).token;
            self.mol.tree.value(token) == "oxo"
        });
        if has_oxo {
            return Ok(());
        }
        let a = self.mol.atom(other);
        let (element, charge) = (a.element, a.charge);
        let room = self
            .mol
            .maximum_valency(other)
            .is_none_or(|max| self.mol.incoming_valency(other) < max);
        if self.mol.frag_type(self.frag_of(other)) == "elementaryAtom"
            || matches!(element, SULFUR | PHOSPHORUS) && charge == 0 && room
        {
            self.neutralise(oxygen);
            self.mol.bond_mut(bond).order = 2;
        } else if element == NITROGEN && charge == 0 {
            let used = self.mol.incoming_valency(other) + a.out_valency;
            if used == 3 && a.spare_valency {
                self.charge_and_protons(other, 1, 1); // N-oxidopyridine
            } else if used == 4 {
                if a.lambda == Some(5) {
                    self.neutralise(oxygen);
                    self.mol.bond_mut(bond).order = 2;
                } else {
                    self.charge_and_protons(other, 1, 1);
                }
            }
        }
        Ok(())
    }

    pub(super) fn oxidation_numbers(&mut self, groups: &[NodeId]) -> Result<()> {
        for &group in groups {
            if self.mol.tree.attr(group, "type") != Some("elementaryAtom") {
                continue;
            }
            let atom = self.mol.first_atom(self.mol.group_frag(group)?)?;
            let Some(oxidation) = self.mol.atom(atom).oxidation_number else {
                continue;
            };
            let mut ligand_charge = 0;
            for neighbour in self.mol.neighbours(atom) {
                let token = self.mol.frag(self.frag_of(neighbour)).token;
                let tree = &self.mol.tree;
                let name = tree.value(token);
                if name == "nitrosyl"
                    || name == "carbon" && tree.attr(token, "type") == Some("nonCarboxylicAcid")
                {
                    continue;
                }
                let bond = self.mol.bond_between(atom, neighbour).ok_or_else(missing)?;
                ligand_charge += self.mol.bond(bond).order;
            }
            self.mol.atom_mut(atom).charge = oxidation - ligand_charge;
        }
        Ok(())
    }
}
