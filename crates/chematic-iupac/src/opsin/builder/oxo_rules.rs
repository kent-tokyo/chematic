//! Word rules that add to or replace the oxygens of a finished word: oxides,
//! carbonyl derivatives, anhydrides, acid halides and addition compounds.

use super::super::Error;
use super::super::build_state::BuildState;
use super::super::chem::{AtomId, FragId};
use super::super::fragment_tools::is_numeric_locant;
use super::super::tree::NodeId;
use super::super::valency;
use super::word_rules::word_type;
use super::{BuildResults, Result, missing};

const HYDROGEN: u8 = 1;
const BORON: u8 = 5;
const CARBON: u8 = 6;
const OXYGEN: u8 = 8;
const ALUMINIUM: u8 = 13;

impl BuildState {
    pub(super) fn oxide(&mut self, words: &[NodeId]) -> Result<()> {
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
        let count = self.oxide_count(term, right_most)?;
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

    pub(super) fn oxide_count(&mut self, term: NodeId, right_most: NodeId) -> Result<usize> {
        let multipliers = self.mol.tree.descendants_named(term, "multiplier").len();
        let mut count = self.take_word_multiplier(term)?;
        if multipliers == 0 && self.mol.tree.attr(right_most, "type") == Some("elementaryAtom") {
            let atom = self.mol.first_atom(self.mol.group_frag(right_most)?)?;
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
        Ok(count)
    }

    pub(super) fn add_one_oxide(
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
        if self.epoxidise(target, oxygen)? {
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

    /// Add the oxygen across a double or aromatic C-C bond, if there is one.
    pub(super) fn epoxidise(&mut self, target: FragId, oxygen: AtomId) -> Result<bool> {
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
            return Ok(true);
        }
        Ok(false)
    }

    pub(super) fn maximum_for(element: u8, charge: i32) -> Option<i32> {
        valency::possible_valencies(element, charge).and_then(|v| v.last().copied())
    }

    pub(super) fn bond_oxide(&mut self, atom: AtomId, oxygen: AtomId) -> Result<()> {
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

    pub(super) fn carbonyl_oxygens(&self, frag: FragId, locants: &[String]) -> Result<Vec<AtomId>> {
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

    pub(super) fn carbonyl_derivative(&mut self, words: &[NodeId]) -> Result<()> {
        let first = Self::word_at(words, 0)?;
        self.require_word_type(first, "full")?;
        let second = Self::word_at(words, 1)?;
        let mut replacements = Vec::new();
        let mut locants = Vec::new();
        if word_type(&self.mol.tree, second) != Some("functionalTerm") {
            self.carbonyl_words(words, &mut replacements, &mut locants)?;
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
        let multiplied = self.multiplied_below(right_most, first);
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

    pub(super) fn multiplied_below(&self, group: NodeId, word: NodeId) -> bool {
        let mut multiplied = false;
        let mut parent = self.mol.tree.parent(group);
        while let Some(p) = parent
            && p != word
        {
            multiplied |= self.has_attr(p, "multiplier");
            parent = self.mol.tree.parent(p);
        }
        multiplied
    }

    pub(super) fn carbonyl_words(
        &mut self,
        words: &[NodeId],
        replacements: &mut Vec<FragId>,
        locants: &mut Vec<String>,
    ) -> Result<()> {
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
        Ok(())
    }

    /// `replacements` holds the fragments still to place, the next one last.
    pub(super) fn replace_carbonyls(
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

    pub(super) fn form_anhydride_between(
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

    pub(super) fn anhydride_link(&mut self, smiles: &str, one: AtomId, two: AtomId) -> Result<()> {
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

    pub(super) fn anhydride(&mut self, words: &[NodeId]) -> Result<()> {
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
            return self.mixed_anhydride(&smiles, words, one, linkages);
        }
        match one.functional_atom_count() {
            2 => {
                if linkages != 1 || locant.is_some() {
                    return Err(unsupported());
                }
                self.form_anhydride_between(&smiles, &mut one, None)
            }
            n if n > 2 => self.locanted_anhydride(&smiles, &one, locant, linkages),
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

    pub(super) fn locanted_anhydride(
        &mut self,
        smiles: &str,
        one: &BuildResults,
        locant: Option<String>,
        linkages: usize,
    ) -> Result<()> {
        let unsupported = || Error::new("Unsupported or invalid anhydride");
        let n = one.functional_atom_count();
        let locant =
            locant.ok_or_else(|| Error::new("Anhydride formation appears to be ambiguous"))?;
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
            self.anhydride_link(smiles, a, b)?;
        }
        Ok(())
    }

    pub(super) fn mixed_anhydride(
        &mut self,
        smiles: &str,
        words: &[NodeId],
        mut one: BuildResults,
        linkages: usize,
    ) -> Result<()> {
        let first = words[0];
        let none_left = || Error::new("Cannot find functionalAtom to form anhydride");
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
                    self.form_anhydride_between(smiles, &mut new, Some(&mut two))?;
                } else {
                    self.form_anhydride_between(smiles, &mut one, Some(&mut two))?;
                }
            }
            return Ok(());
        }
        if one.functional_atom_count() != 1 && two.functional_atom_count() != 1 {
            return Err(Error::new("Invalid anhydride description"));
        }
        return self.form_anhydride_between(smiles, &mut one, Some(&mut two));
    }

    pub(super) fn acid_halide(&mut self, words: &[NodeId]) -> Result<()> {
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

    pub(super) fn addition_compound(&mut self, words: &[NodeId]) -> Result<()> {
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
                for _ in 1..self.implied_halide_count(group, element, charge)? {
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

    pub(super) fn implied_halide_count(
        &self,
        group: NodeId,
        element: AtomId,
        charge: i32,
    ) -> Result<i32> {
        // silicon chloride is silicon tetrachloride
        let incoming = self.mol.incoming_valency(element);
        let a = self.mol.atom(element);
        let expected = if charge > 0 {
            incoming + charge
        } else if let Some(oxidation) = a.oxidation_number {
            oxidation
        } else if let Some(states) = self.mol.tree.attr(group, "commonOxidationStatesAndMax") {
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
        Ok((expected - incoming).max(1))
    }

    /// `lithium aluminium hydride` has four hydrogens.
    pub(super) fn aluminium_hydride_case(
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
}
