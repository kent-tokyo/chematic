//! What each word rule does with its resolved words (`StructureBuilder`).

use super::super::Error;
use super::super::build_state::BuildState;
use super::super::chem::{AtomId, FragId};
use super::super::fragment_tools::{is_chalcogen, is_numeric_locant};
use super::super::tree::{NodeId, Tree};
use super::super::valency;
use super::{BuildResults, Result, missing};

const HYDROGEN: u8 = 1;
const BORON: u8 = 5;
const CARBON: u8 = 6;
const NITROGEN: u8 = 7;
const OXYGEN: u8 = 8;
const ALUMINIUM: u8 = 13;
const PHOSPHORUS: u8 = 15;
const SULFUR: u8 = 16;

fn word_type(tree: &Tree, word: NodeId) -> Option<&str> {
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
    fn require_word_type(&self, word: NodeId, expected: &str) -> Result<()> {
        if word_type(&self.mol.tree, word) == Some(expected) {
            Ok(())
        } else {
            Err(Error::new(format!("A {expected} word was expected")))
        }
    }

    fn word_at(words: &[NodeId], i: usize) -> Result<NodeId> {
        words.get(i).copied().ok_or_else(missing)
    }

    fn smiles_fragment(&mut self, smiles: &str, kind: &str, labels: &str) -> Result<FragId> {
        let token = self.mol.detached_token(kind, "");
        self.mol.build_smiles(smiles, token, labels)
    }

    fn functional_fragment(&mut self, element: NodeId) -> Result<FragId> {
        let tree = &self.mol.tree;
        let smiles = tree.attr(element, "value").ok_or_else(missing)?.to_string();
        let labels = tree.attr(element, "labels").unwrap_or("none").to_string();
        self.smiles_fragment(&smiles, "functionalClass", &labels)
    }

    fn descendant_one(&self, from: NodeId, name: &str) -> Result<NodeId> {
        match self.mol.tree.descendants_named(from, name)[..] {
            [only] => Ok(only),
            ref other => Err(Error::new(format!(
                "Expected exactly 1 {name}. Found {}",
                other.len()
            ))),
        }
    }

    /// The count of a `multiplier` element under `word`, which is removed.
    fn take_word_multiplier(&mut self, word: NodeId) -> Result<usize> {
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
    fn take_word_locants(&mut self, word: NodeId) -> Result<Vec<String>> {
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

    fn charge_and_protons(&mut self, atom: AtomId, charge: i32, protons: i32) {
        let a = self.mol.atom_mut(atom);
        a.charge += charge;
        a.protons += protons;
    }

    fn neutralise(&mut self, atom: AtomId) {
        let a = self.mol.atom_mut(atom);
        a.charge = 0;
        a.protons = 0;
    }

    fn default_or_first(&self, frag: FragId) -> Result<AtomId> {
        match self.mol.frag(frag).default_in_atom {
            Some(atom) => Ok(atom),
            None => self.mol.first_atom(frag),
        }
    }

    /// The atom of an out atom, choosing one if it has no definite atom yet.
    fn radical_atom(&mut self, built: &BuildResults, i: usize) -> Result<AtomId> {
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
    pub(crate) fn build_fragment(&mut self) -> Result<(FragId, bool)> {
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
        let unified = self.mol.unified_fragment();
        let stereo = !self
            .mol
            .tree
            .descendants_named(NodeId::ROOT, "stereoChemistry")
            .is_empty()
            || self.mol.atoms.iter().any(|a| a.parity.is_some());
        if !self.mol.frag(unified).out_atoms.is_empty() {
            return Err(Error::new("Radicals are not converted to structures"));
        }
        Ok((unified, stereo))
    }

    fn process_rule(&mut self, rule: NodeId, rule_count: &mut usize) -> Result<()> {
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

    fn ester(&mut self, words: &[NodeId]) -> Result<()> {
        let mut in_substituents = true;
        let mut substituents = BuildResults::default();
        let mut ates: Vec<(BuildResults, Option<String>)> = Vec::new();
        for &word in words {
            self.resolve_word_or_bracket(word)?;
            let mut built = BuildResults::new(&self.mol, word)?;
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
            substituents.merge(built);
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
                None => (self.radical_atom(&substituents, 0)?, 0),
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
        }
        Ok(())
    }

    fn divalent_functional_group(&mut self, mut words: Vec<NodeId>) -> Result<()> {
        let mut index = 0;
        let first = Self::word_at(&words, 0)?;
        self.require_word_type(first, "substituent")?;
        self.resolve_word_or_bracket(first)?;
        let mut one = BuildResults::new(&self.mol, first)?;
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
            let word = Self::word_at(&words, index)?;
            if word_type(&self.mol.tree, word) == Some("functionalTerm") {
                // methyl sulfoxide
                let clone = self.mol.clone_element(first, 0)?;
                self.mol.tree.insert_after(first, clone);
                words.insert(1, clone);
            } else {
                self.resolve_word_or_bracket(word)?;
            }
            let built = BuildResults::new(&self.mol, Self::word_at(&words, index)?)?;
            if built.out_atom_count() != 1 {
                return Err(Error::new("Expected one outAtom"));
            }
            single(self, &built, 0)?;
            two = Some(built);
        }
        index += 1;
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

    /// The monovalent groups of the functional words, one per occurrence.
    fn functional_groups_of(&mut self, words: &[NodeId]) -> Result<(Vec<FragId>, bool)> {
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

    fn standalone_group(&mut self, group: NodeId) -> Result<FragId> {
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

    fn monovalent_functional_group(&mut self, words: &[NodeId]) -> Result<()> {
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

    fn functional_class_ester(&mut self, words: &[NodeId]) -> Result<()> {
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
            self.resolve_word_or_bracket(word)?;
            let mut substituent = BuildResults::new(&self.mol, word)?;
            let count = substituent.out_atom_count();
            if acid.functional_atom_count() < count {
                return Err(Error::new("Insufficient functionalAtoms on acid"));
            }
            for j in 0..count {
                let atom = match self.mol.tree.attr(word, "locant").map(str::to_string) {
                    Some(locant) => self.functional_atom_at(&locant, &mut acid)?,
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
        }
        Ok(())
    }

    fn oxide(&mut self, words: &[NodeId]) -> Result<()> {
        let first = Self::word_at(words, 0)?;
        let term = Self::word_at(words, 1)?;
        self.resolve_word_or_bracket(first)?;
        self.require_word_type(term, "functionalTerm")?;
        let right_most = if self.mol.tree.name(first) == "wordRule" {
            // Nicotinic acid N-oxide
            let full = self
                .mol
                .tree
                .descendants_named(first, "word")
                .into_iter()
                .rfind(|&w| word_type(&self.mol.tree, w) == Some("full"))
                .ok_or_else(|| Error::new("Unable to tell where the oxide goes"))?;
            self.right_most_group(full)?
        } else {
            self.right_most_group(first)?
        };
        let target = self.mol.group_frag(right_most)?;
        let multipliers = self.mol.tree.descendants_named(term, "multiplier").len();
        let mut count = self.take_word_multiplier(term)?;
        if multipliers == 0 && self.mol.tree.attr(right_most, "type") == Some("elementaryAtom") {
            let atom = self.mol.first_atom(target)?;
            let a = self.mol.atom(atom);
            if a.charge > 0 && a.charge % 2 == 0 {
                count = (a.charge / 2) as usize;
            } else if let Some(oxidation) = a.oxidation_number {
                let free = oxidation - self.mol.incoming_valency(atom);
                if free > 0 && free % 2 == 0 {
                    count = (free / 2) as usize;
                }
            }
        }
        let group = self.descendant_one(term, "functionalGroup")?;
        let mut oxides = Vec::new();
        for _ in 0..count {
            oxides.push(self.functional_fragment(group)?);
        }
        let locants = self.take_word_locants(term)?;
        if !locants.is_empty() && locants.len() != oxides.len() {
            return Err(Error::new(
                "Mismatch between number of locants and number of oxides",
            ));
        }
        for (i, &oxide) in oxides.iter().enumerate() {
            let oxygen = self.mol.first_atom(oxide)?;
            self.add_one_oxide(target, oxygen, locants.get(i))?;
        }
        for oxide in oxides {
            self.mol.incorporate(oxide, target)?;
        }
        Ok(())
    }

    fn add_one_oxide(
        &mut self,
        target: FragId,
        oxygen: AtomId,
        locant: Option<&String>,
    ) -> Result<()> {
        let elementary = self.mol.frag_type(target) == "elementaryAtom";
        if let Some(locant) = locant {
            let atom = self.mol.require_locant(target, locant)?;
            if self.mol.atom(atom).element == CARBON && !elementary {
                return Err(Error::new(format!(
                    "Locant {locant} indicated oxide applied to carbon, which would be hypervalent"
                )));
            }
            return self.bond_oxide(atom, oxygen);
        }
        if elementary {
            // e.g. carbon dioxide
            let atom = self.mol.first_atom(target)?;
            self.bond_oxide(atom, oxygen)?;
            let a = self.mol.atom_mut(atom);
            if a.charge >= 2 {
                a.charge -= 2;
            }
            return Ok(());
        }
        let atoms = self.mol.frag(target).atoms.clone();
        let pick = |skip_carbon_only: bool| {
            atoms
                .iter()
                .copied()
                .find(|&a| {
                    let atom = self.mol.atom(a);
                    atom.kind == "suffix"
                        && atom.element != CARBON
                        && (skip_carbon_only || atom.element != OXYGEN)
                })
                .or_else(|| {
                    atoms.iter().copied().find(|&a| {
                        let e = self.mol.atom(a).element;
                        e != CARBON && (skip_carbon_only || e != OXYGEN)
                    })
                })
        };
        if let Some(atom) = pick(false) {
            return self.bond_oxide(atom, oxygen);
        }
        let bonds = self.mol.frag(target).bonds.clone();
        let carbons = |state: &Self, bond| {
            let b = state.mol.bond(bond);
            state.mol.atom(b.from).element == CARBON && state.mol.atom(b.to).element == CARBON
        };
        let double = bonds
            .iter()
            .copied()
            .find(|&b| self.mol.bond(b).order == 2 && carbons(self, b));
        let aromatic = bonds.iter().copied().find(|&b| {
            let bond = self.mol.bond(b);
            self.mol.atom(bond.from).spare_valency
                && self.mol.atom(bond.to).spare_valency
                && carbons(self, b)
        });
        if let Some(bond) = double.or(aromatic) {
            let (from, to) = (self.mol.bond(bond).from, self.mol.bond(bond).to);
            if double.is_some() {
                self.mol.bond_mut(bond).order = 1;
            } else {
                self.mol.atom_mut(from).spare_valency = false;
                self.mol.atom_mut(to).spare_valency = false;
            }
            self.mol.create_bond(from, oxygen, 1)?;
            self.mol.create_bond(to, oxygen, 1)?;
            return Ok(());
        }
        let pick = |_: bool| {
            atoms
                .iter()
                .copied()
                .find(|&a| {
                    let atom = self.mol.atom(a);
                    atom.kind == "suffix" && atom.element != CARBON
                })
                .or_else(|| {
                    atoms
                        .iter()
                        .copied()
                        .find(|&a| self.mol.atom(a).element != CARBON)
                })
        };
        match pick(true) {
            Some(atom) => self.bond_oxide(atom, oxygen),
            None => Err(Error::new(
                "Unable to find suitable atom or a double bond to add oxide to",
            )),
        }
    }

    fn maximum_for(element: u8, charge: i32) -> Option<i32> {
        valency::possible_valencies(element, charge).and_then(|v| v.last().copied())
    }

    fn bond_oxide(&mut self, atom: AtomId, oxygen: AtomId) -> Result<()> {
        let insufficient =
            || Error::new("Oxide appeared to refer to an atom with insufficient valency");
        let a = self.mol.atom(atom);
        let used = self.mol.incoming_valency(atom) + a.out_valency;
        if Self::maximum_for(a.element, a.charge).is_none_or(|max| used + 2 <= max) {
            let room = self
                .mol
                .maximum_valency(atom)
                .is_none_or(|max| self.mol.incoming_valency(atom) + 2 <= max);
            // Usually two protons are added; lambda may already allow for it.
            if a.lambda.is_none() || !room {
                self.charge_and_protons(atom, 0, 2);
            }
            self.mol.create_bond(atom, oxygen, 2)?;
        } else {
            if a.charge != 0 || self.mol.atom(oxygen).charge != 0 {
                return Err(insufficient());
            }
            self.charge_and_protons(atom, 1, 1);
            self.charge_and_protons(oxygen, -1, -1);
            let a = self.mol.atom(atom);
            let used = self.mol.incoming_valency(atom) + a.out_valency;
            if Self::maximum_for(a.element, a.charge).is_some_and(|max| used + 1 > max) {
                return Err(insufficient());
            }
            self.mol.create_bond(atom, oxygen, 1)?;
        }
        Ok(())
    }

    fn carbonyl_oxygens(&self, frag: FragId, locants: &[String]) -> Result<Vec<AtomId>> {
        let mut found = Vec::new();
        for &atom in &self.mol.frag(frag).atoms {
            let a = self.mol.atom(atom);
            if a.element != OXYGEN || a.charge != 0 {
                continue;
            }
            let &[carbon] = &self.mol.neighbours(atom)[..] else {
                continue;
            };
            if self.mol.atom(carbon).element != CARBON {
                continue;
            }
            if !locants.is_empty() {
                // The carbon itself or, in carbaldehydes, the ring.
                let Some(numbered) = self.mol.search_numeric_locant(atom) else {
                    continue;
                };
                if !locants
                    .iter()
                    .any(|l| self.mol.atom_has_locant(numbered, l))
                {
                    continue;
                }
            }
            let bond = self.mol.bond_between(atom, carbon).ok_or_else(missing)?;
            if self.mol.bond(bond).order == 2 {
                found.push(atom);
            }
        }
        Ok(found)
    }

    fn carbonyl_derivative(&mut self, words: &[NodeId]) -> Result<()> {
        let first = Self::word_at(words, 0)?;
        self.require_word_type(first, "full")?;
        let second = Self::word_at(words, 1)?;
        let mut replacements = Vec::new();
        let mut locants = Vec::new();
        if word_type(&self.mol.tree, second) != Some("functionalTerm") {
            // acetone O-ethyloxime
            for &word in &words[1..] {
                let group = self.group_of_word_or_rule(word)?;
                let frag = self.mol.group_frag(group)?;
                replacements.push(frag);
                let children = self.mol.tree.children(word).to_vec();
                let locant_of =
                    |state: &Self, n: NodeId| state.mol.tree.attr(n, "locant").map(str::to_string);
                match children[..] {
                    [only] if self.mol.tree.name(only) == "bracket" => {
                        locants.extend(locant_of(self, only));
                    }
                    [one, two] => {
                        // 1,3-benzothiazole-2-carbaldehyde 2-phenylhydrazone
                        if let Some(locant) = locant_of(self, one)
                            && self.mol.tree.name(two) == "root"
                            && self.mol.atom_by_locant(frag, &locant).is_none()
                            && is_numeric_locant(&locant)
                        {
                            locants.push(locant);
                            self.mol.tree.remove_attr(one, "locant");
                        }
                    }
                    _ => {}
                }
            }
        } else {
            // butan-2,3-dione dioxime
            let count = self.take_word_multiplier(second)?;
            let group = self.descendant_one(second, "functionalGroup")?;
            for i in 0..count {
                let frag = self.functional_fragment(group)?;
                let atoms = self.mol.frag(frag).atoms.clone();
                if i > 0 {
                    self.mol.relabel_locants(&atoms, &"'".repeat(i));
                }
                for atom in atoms {
                    self.mol.remove_locants_other_than_element_symbols(atom);
                }
                replacements.push(frag);
            }
            locants.extend(self.take_word_locants(second)?);
        }
        if !locants.is_empty() && locants.len() != replacements.len() {
            return Err(Error::new(
                "Mismatch between number of locants and carbonyl replacements",
            ));
        }
        let right_most = self.group_of_word_or_rule(first)?;
        let mut multiplied = false;
        let mut parent = self.mol.tree.parent(right_most);
        while let Some(p) = parent
            && p != first
        {
            multiplied |= self.has_attr(p, "multiplier");
            parent = self.mol.tree.parent(p);
        }
        replacements.reverse();
        let mut used = 0;
        if !multiplied {
            let frag = self.mol.group_frag(right_most)?;
            let mut oxygens = self.carbonyl_oxygens(frag, &locants)?;
            let count = replacements.len().min(oxygens.len());
            self.replace_carbonyls(words, &mut replacements, &mut oxygens, count, &mut used)?;
        }
        self.resolve_word_or_bracket(first)?;
        if !replacements.is_empty() {
            let built = BuildResults::new(&self.mol, first)?;
            let mut oxygens = Vec::new();
            // Right most groups preferred.
            for &frag in built.fragments().iter().rev() {
                oxygens.extend(self.carbonyl_oxygens(frag, &locants)?);
            }
            let count = replacements.len();
            self.replace_carbonyls(words, &mut replacements, &mut oxygens, count, &mut used)?;
        }
        Ok(())
    }

    /// `replacements` holds the fragments still to place, the next one last.
    fn replace_carbonyls(
        &mut self,
        words: &[NodeId],
        replacements: &mut Vec<FragId>,
        oxygens: &mut Vec<AtomId>,
        count: usize,
        used: &mut usize,
    ) -> Result<()> {
        if count > oxygens.len() {
            return Err(Error::new("Insufficient carbonyl groups found"));
        }
        let term = Self::word_at(words, 1)?;
        for i in 0..count {
            let oxygen = oxygens.remove(0);
            let carbonyl = self.frag_of(oxygen);
            let replacement = replacements.pop().ok_or_else(missing)?;
            let atoms = self.mol.frag(replacement).atoms.clone();
            if atoms.len() == 2
                && let Some(numbered) = self.mol.search_numeric_locant(oxygen)
                && let Some(locant) = self.mol.atom(numbered).locants().first()
            {
                let locant = format!("{}{locant}", self.mol.symbol(atoms[1]));
                self.mol.add_locant(atoms[1], locant);
            }
            if word_type(&self.mol.tree, term) != Some("functionalTerm") {
                let word = Self::word_at(words, 1 + i)?;
                self.resolve_word_or_bracket(word)?;
            }
            for &atom in &atoms {
                self.mol.remove_locants_other_than_element_symbols(atom);
                for locant in self.mol.atom(atom).locants().to_vec().iter().rev() {
                    if self.mol.atom_by_locant(carbonyl, locant).is_some() {
                        self.mol.remove_locant(atom, locant);
                    }
                }
            }
            if self.mol.frag(replacement).out_atoms.len() == 2 {
                let &carbon = self.mol.neighbours(oxygen).first().ok_or_else(missing)?;
                let out = self.mol.frag(replacement).out_atoms[1].clone();
                self.mol.remove_out_atom(replacement, 1);
                if self.mol.incoming_valency(carbon) >= 4 {
                    return Err(Error::new(
                        "Insufficient substitutable hydrogen for haloxime",
                    ));
                }
                self.mol.create_bond(carbon, out.atom, out.valency)?;
            }
            let [out] = &self.mol.frag(replacement).out_atoms[..] else {
                return Err(Error::new(
                    "Carbonyl replacement fragment expected to have one outatom",
                ));
            };
            let new = out.atom;
            self.mol.remove_out_atom(replacement, 0);
            let kind = self.mol.atom(oxygen).kind.clone();
            self.mol.replace_with_existing_atom(oxygen, new)?;
            self.mol.atom_mut(new).kind = kind;
            let token = self.mol.frag(replacement).token;
            if self.mol.tree.parent(token).is_none() {
                // A fragment from a functional class term.
                self.mol.incorporate(replacement, carbonyl)?;
            }
            *used += 1;
        }
        Ok(())
    }

    fn form_anhydride_between(
        &mut self,
        smiles: &str,
        one: &mut BuildResults,
        two: Option<&mut BuildResults>,
    ) -> Result<()> {
        let first = one.functional_atom(0)?;
        one.remove_functional_atom(&mut self.mol, 0)?;
        let other = match two {
            Some(two) => two,
            None => one,
        };
        let second = other.functional_atom(0)?;
        other.remove_functional_atom(&mut self.mol, 0)?;
        self.anhydride_link(smiles, first, second)
    }

    fn anhydride_link(&mut self, smiles: &str, one: AtomId, two: AtomId) -> Result<()> {
        let terminal = |state: &Self, a: AtomId| {
            state.mol.atom(a).element == OXYGEN && state.mol.atom(a).bonds.len() == 1
        };
        if !terminal(self, one) || !terminal(self, two) {
            return Err(Error::new("Problem building anhydride"));
        }
        let &other = self.mol.neighbours(two).first().ok_or_else(missing)?;
        self.mol.remove_atom_and_bonds(two);
        let anhydride = self.smiles_fragment(smiles, "functionalClass", "none")?;
        let acid = self.frag_of(one);
        let head = self.mol.first_atom(anhydride)?;
        self.mol.replace_with_existing_atom(one, head)?;
        let &tail = self.mol.frag(anhydride).atoms.last().ok_or_else(missing)?;
        self.mol.create_bond(tail, other, 1)?;
        self.mol.incorporate(anhydride, acid)
    }

    fn anhydride(&mut self, words: &[NodeId]) -> Result<()> {
        if words.len() != 2 && words.len() != 3 {
            return Err(Error::new("Unexpected number of words in anhydride"));
        }
        let term = words[words.len() - 1];
        let group = self.descendant_one(term, "functionalGroup")?;
        let smiles = self
            .mol
            .tree
            .attr(group, "value")
            .ok_or_else(missing)?
            .to_string();
        let linkages = self.take_word_multiplier(term)?;
        let mut locants = self.mol.tree.descendants_named(term, "locant");
        locants.extend(
            self.mol
                .tree
                .descendants_named(term, "colonOrSemiColonDelimitedLocant"),
        );
        if locants.len() > 1 {
            return Err(Error::new("Expected 0 or 1 anhydride locants"));
        }
        let locant = locants.first().map(|&l| {
            let text = self.mol.tree.value(l);
            self.mol.tree.detach(l);
            text
        });
        let first = words[0];
        self.resolve_word_or_bracket(first)?;
        let mut one = BuildResults::new(&self.mol, first)?;
        let none_left = || Error::new("Cannot find functionalAtom to form anhydride");
        if one.functional_atom_count() == 0 {
            return Err(none_left());
        }
        let unsupported = || Error::new("Unsupported or invalid anhydride");
        if words.len() == 3 {
            if locant.is_some() {
                return Err(unsupported());
            }
            self.resolve_word_or_bracket(words[1])?;
            let mut two = BuildResults::new(&self.mol, words[1])?;
            if two.functional_atom_count() == 0 {
                return Err(none_left());
            }
            if linkages > 1 {
                for i in (0..linkages).rev() {
                    if two.functional_atom_count() == 0 {
                        return Err(none_left());
                    }
                    if i != 0 {
                        let acid = self.mol.clone_element(first, 0)?;
                        self.mol.tree.insert_after(first, acid);
                        let mut new = BuildResults::new(&self.mol, acid)?;
                        self.form_anhydride_between(&smiles, &mut new, Some(&mut two))?;
                    } else {
                        self.form_anhydride_between(&smiles, &mut one, Some(&mut two))?;
                    }
                }
                return Ok(());
            }
            if one.functional_atom_count() != 1 && two.functional_atom_count() != 1 {
                return Err(Error::new("Invalid anhydride description"));
            }
            return self.form_anhydride_between(&smiles, &mut one, Some(&mut two));
        }
        match one.functional_atom_count() {
            2 => {
                if linkages != 1 || locant.is_some() {
                    return Err(unsupported());
                }
                self.form_anhydride_between(&smiles, &mut one, None)
            }
            n if n > 2 => {
                let locant = locant
                    .ok_or_else(|| Error::new("Anhydride formation appears to be ambiguous"))?;
                let locant = locant.strip_suffix('-').unwrap_or(&locant);
                let pairs: Vec<&str> = locant.split([':', ';']).collect();
                if pairs.len() != linkages || n < linkages * 2 {
                    return Err(Error::new(
                        "Mismatch between locants, acid atoms and anhydride linkages",
                    ));
                }
                let mut atoms = (0..n)
                    .map(|i| one.functional_atom(i))
                    .collect::<Result<Vec<_>>>()?;
                for pair in pairs {
                    let (a, b) = pair.split_once(',').ok_or_else(unsupported)?;
                    let mut take = |locant: &str| {
                        let at = atoms.iter().rposition(|&atom| {
                            self.mol
                                .search_numeric_locant(atom)
                                .is_some_and(|n| self.mol.atom_has_locant(n, locant))
                        })?;
                        Some(atoms.remove(at))
                    };
                    let (Some(a), Some(b)) = (take(a), take(b)) else {
                        return Err(Error::new(
                            "Unable to find locanted atom for anhydride formation",
                        ));
                    };
                    self.anhydride_link(&smiles, a, b)?;
                }
                Ok(())
            }
            _ => {
                if linkages != 1 || locant.is_some() {
                    return Err(unsupported());
                }
                let acid = self.mol.clone_element(first, 0)?;
                self.mol.tree.insert_after(first, acid);
                let mut two = BuildResults::new(&self.mol, acid)?;
                self.form_anhydride_between(&smiles, &mut one, Some(&mut two))
            }
        }
    }

    fn acid_halide(&mut self, words: &[NodeId]) -> Result<()> {
        let first = Self::word_at(words, 0)?;
        self.require_word_type(first, "full")?;
        self.resolve_word_or_bracket(first)?;
        let mut acid = BuildResults::new(&self.mol, first)?;
        let acids = acid.functional_atom_count();
        if acids == 0 {
            return Err(Error::new("No functionalAtoms detected"));
        }
        let (mut fragments, mono) = self.functional_groups_of(&words[1..])?;
        let mut count = fragments.len();
        if count < acids && count == 1 && !mono {
            let only = fragments[0];
            for _ in count..acids {
                fragments.push(self.mol.copy_fragment(only, 0)?);
            }
            count = acids;
        } else if count > acids || (!mono && count < acids) {
            return Err(Error::new(
                "Mismatch between number of halide fragments and acidic oxygens",
            ));
        }
        for i in (0..count).rev() {
            let ide = fragments[i];
            let ide_atom = self.default_or_first(ide)?;
            let atom = acid.functional_atom(i)?;
            if self.mol.atom(atom).element != OXYGEN {
                return Err(Error::new("Atom type expected to be oxygen"));
            }
            acid.remove_functional_atom(&mut self.mol, i)?;
            let parent = self.frag_of(atom);
            self.mol.replace_with_existing_atom(atom, ide_atom)?;
            self.mol.incorporate(ide, parent)?;
        }
        Ok(())
    }

    fn addition_compound(&mut self, words: &[NodeId]) -> Result<()> {
        let first = Self::word_at(words, 0)?;
        self.require_word_type(first, "full")?;
        self.resolve_word_or_bracket(first)?;
        let group = self.right_most_group(first)?;
        let frag = self.mol.group_frag(group)?;
        let element = self.mol.first_atom(frag)?;
        let charge = self.mol.atom(element).charge;
        let mut fragments = Vec::new();
        for &word in &words[1..] {
            let functional = self.descendant_one(word, "functionalGroup")?;
            let ide = self.standalone_group(functional)?;
            fragments.push(ide);
            if let Some(multiplier) = self.mol.tree.previous_sibling(functional) {
                let count = self.multiplier_value(multiplier)?;
                for _ in 1..count {
                    fragments.push(self.mol.copy_fragment(ide, 0)?);
                }
                self.mol.tree.detach(multiplier);
            } else if words.len() == 2 {
                // silicon chloride is silicon tetrachloride
                let incoming = self.mol.incoming_valency(element);
                let a = self.mol.atom(element);
                let expected = if charge > 0 {
                    incoming + charge
                } else if let Some(oxidation) = a.oxidation_number {
                    oxidation
                } else if let Some(states) =
                    self.mol.tree.attr(group, "commonOxidationStatesAndMax")
                {
                    states
                        .split([':', ','])
                        .next()
                        .and_then(|s| s.parse().ok())
                        .ok_or_else(missing)?
                } else {
                    valency::possible_valencies(a.element, charge)
                        .and_then(|v| v.first().copied())
                        .ok_or_else(missing)?
                };
                for _ in 1..(expected - incoming).max(1) {
                    fragments.push(self.mol.copy_fragment(ide, 0)?);
                }
            }
        }
        if charge > 0 {
            self.mol.atom_mut(element).charge = charge - fragments.len() as i32;
        }
        self.aluminium_hydride_case(first, element, &mut fragments)?;
        let a = self.mol.atom(element);
        if Self::maximum_for(a.element, a.charge).is_some_and(|max| fragments.len() as i32 > max) {
            return Err(Error::new("Too many halides or pseudo halides added"));
        }
        for &ide in fragments.iter().rev() {
            let ide_atom = self.default_or_first(ide)?;
            self.mol
                .incorporate_bonded(ide, ide_atom, frag, element, 1)?;
        }
        Ok(())
    }

    /// `lithium aluminium hydride` has four hydrogens.
    fn aluminium_hydride_case(
        &mut self,
        first: NodeId,
        element: AtomId,
        fragments: &mut Vec<FragId>,
    ) -> Result<()> {
        let a = self.mol.atom(element);
        if !matches!(a.element, ALUMINIUM | BORON) || a.charge != 0 {
            return Ok(());
        }
        let mut hydrides = true;
        for &f in fragments.iter() {
            hydrides &= self.mol.atom(self.default_or_first(f)?).element == HYDROGEN;
        }
        if !hydrides {
            return Ok(());
        }
        if fragments.len() == 4 {
            self.mol.atom_mut(element).charge = -1;
        } else if fragments.len() == 3 && self.follows_alkali_metal(first) {
            fragments.push(self.mol.copy_fragment(fragments[0], 0)?);
            self.mol.atom_mut(element).charge = -1;
        }
        Ok(())
    }

    fn follows_alkali_metal(&self, word: NodeId) -> bool {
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

    fn glycol(&mut self, words: &[NodeId]) -> Result<()> {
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

    fn glycol_ether(&mut self, words: &[NodeId]) -> Result<()> {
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

    fn acetal(&mut self, words: &[NodeId]) -> Result<()> {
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

    fn replace_acetal_chalcogens(&self, class: NodeId, elements: &mut [String]) -> Result<()> {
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

    fn form_acetal(&mut self, oxygens: &mut Vec<AtomId>, elements: &[String]) -> Result<FragId> {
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

    fn connect_to_acetals(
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

    fn alcohol_ester(&mut self, words: &[NodeId], rule_count: usize) -> Result<bool> {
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
            if let Some(locant) = self.mol.tree.attr(word, "locant") {
                let usable =
                    |a: AtomId, chosen: &[AtomId]| hydroxy.contains(&a) && !chosen.contains(&a);
                let mut atom = self.mol.require_locant(alcohol, locant)?;
                if !usable(atom, &chosen) {
                    atom = self.mol.require_locant(alcohol, &format!("O{locant}"))?;
                }
                if !usable(atom, &chosen) {
                    return Err(Error::new(format!(
                        "{locant} did not point to a hydroxy group to be used for ester formation"
                    )));
                }
                chosen.push(atom);
            } else if words.len() == 2
                && let Some(atom) = self.mol.atom_by_locant(alcohol, "O5'")
                && hydroxy.contains(&atom)
            {
                chosen.push(atom);
            }
            built.push(results);
        }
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

    fn is_ate_group_for_alcohol(&self, word: NodeId, results: &BuildResults) -> Result<bool> {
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

    fn split_into_simple_rules(&mut self, words: &[NodeId]) -> Result<()> {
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

    fn cyclic_peptide(&mut self, words: &[NodeId]) -> Result<()> {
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

    fn amine_di_conjunctive(&mut self, words: &[NodeId]) -> Result<()> {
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
    fn functional_atom_at(&mut self, locant: &str, built: &mut BuildResults) -> Result<AtomId> {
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
    fn forget_ambiguous(&mut self, atom: AtomId) {
        let Some(group) = self.mol.atom(atom).ambiguous_elements.clone() else {
            return;
        };
        for member in group {
            if let Some(list) = self.mol.atom_mut(member).ambiguous_elements.as_mut() {
                list.retain(|&a| a != atom);
            }
        }
    }

    fn group_of_word_or_rule(&self, element: NodeId) -> Result<NodeId> {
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
    fn special_cases(&mut self, groups: &[NodeId]) -> Result<()> {
        for &group in groups {
            let tree = &self.mol.tree;
            let subtype = tree.attr(group, "subType");
            let kind = tree.attr(group, "type");
            if subtype == Some("oxidoLike") {
                self.oxido(self.mol.group_frag(group)?)?;
            } else if kind == Some("aminoAcid") {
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
            } else if subtype == Some("biochemical") {
                let name = tree.value(group);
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

    /// `oxido` is an oxo when bonded to some atoms.
    fn oxido(&mut self, frag: FragId) -> Result<()> {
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

    fn oxidation_numbers(&mut self, groups: &[NodeId]) -> Result<()> {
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
