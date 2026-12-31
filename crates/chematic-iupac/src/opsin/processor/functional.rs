//! Functional replacement nomenclature (`FunctionalReplacement`): "thio",
//! "imido", "hydrazide" and infixes such as "-dithio-".

use std::collections::HashSet;

use crate::opsin::Error;
use crate::opsin::build_state::BuildState;
use crate::opsin::builder::{Result, missing};
use crate::opsin::chem::{AtomId, FragId};
use crate::opsin::processor::nav::previous_group;
use crate::opsin::tree::NodeId;

const OXYGEN: u8 = 8;
const PHOSPHORUS: u8 = 15;

fn is_chalcogen(element: u8) -> bool {
    matches!(element, 8 | 16 | 34 | 52 | 84)
}

struct AcidReplacingTerm {
    group: NodeId,
    count: usize,
    locants: Option<Vec<String>>,
}

#[derive(Clone, Copy, PartialEq)]
enum Replacement {
    /// Ambiguous: also a substituent.
    Chalcogen,
    /// Functional replacement only on acids other than carboxylic ones.
    Halide,
    /// Only ever functional replacement.
    Dedicated,
    Hydrazono,
    /// Also replaces etheric oxygen.
    Peroxy,
}

fn misplaced(prefix: &str) -> Error {
    Error::new(format!(
        "dedicated Functional Replacement Prefix used in an inappropriate position: {prefix}"
    ))
}

/// Terminal oxygens by the order of their bond.
#[derive(Default)]
struct Oxygens {
    single: Vec<AtomId>,
    double: Vec<AtomId>,
}

fn cannot_modify(smiles: &str) -> Error {
    Error::new(format!(
        "Cannot find an oxygen for infix with SMILES: {smiles} to modify!"
    ))
}

/// The oxygen an infix with these `inputs` replaces, whether it brings a
/// nitrido bond, and whether another oxygen would have done as well.
fn infix_oxygen(
    inputs: &str,
    smiles: &str,
    oxygens: &mut Oxygens,
    available: usize,
) -> Result<(AtomId, bool, bool)> {
    let (mut double, mut single, mut nitrido) = (false, false, false);
    for input in inputs.split(',') {
        match input.as_bytes() {
            [b'=', b'O', ..] => double = true,
            [b'-', b'O', ..] => single = true,
            [b'#', b'O', ..] => nitrido = true,
            _ => return Err(Error::new("Only replacement of oxygen is supported")),
        }
    }
    let cannot = || cannot_modify(smiles);
    let mut ambiguous = false;
    if (single || nitrido) && !double {
        if oxygens.single.is_empty() {
            return Err(cannot());
        }
        ambiguous |= oxygens.single.len() != 1;
    }
    if !single && (double || nitrido) {
        if oxygens.double.is_empty() {
            return Err(cannot());
        }
        ambiguous |= oxygens.double.len() != 1;
    }
    if single && double {
        if available == 0 {
            return Err(cannot());
        }
        ambiguous |= available != 1;
    }
    let used = if (double || nitrido) && !oxygens.double.is_empty() {
        oxygens.double.remove(0)
    } else if single && !oxygens.single.is_empty() {
        oxygens.single.remove(0)
    } else {
        return Err(cannot());
    };
    Ok((used, nitrido, ambiguous))
}

/// Locant element, multiplier element and count.
type PrefixLocant = (Option<NodeId>, Option<NodeId>, usize);

/// A replacement prefix and the group it is in front of.
struct Prefixed {
    group: NodeId,
    target: NodeId,
    next: NodeId,
    kind: Replacement,
    locant: Option<NodeId>,
    count: usize,
}

impl BuildState {
    fn terminal_oxygens(&self, atoms: &[AtomId]) -> Result<Oxygens> {
        let mut found = Oxygens::default();
        for &a in atoms {
            if self.mol.element(a) == OXYGEN && self.mol.atom(a).bonds.len() == 1 {
                match self.mol.incoming_valency(a) {
                    2 => found.double.push(a),
                    1 => found.single.push(a),
                    other => {
                        return Err(Error::new(format!(
                            "Unexpected bond order to oxygen; expected 1 or 2 found: {other}"
                        )));
                    }
                }
            }
        }
        Ok(found)
    }

    fn replacement_fragment(&mut self, smiles: &str, token: Option<NodeId>) -> Result<FragId> {
        let token = token.unwrap_or_else(|| self.mol.detached_token("suffix", ""));
        self.mol.build_smiles(smiles, token, "none")
    }

    /// Make every atom of `atoms` a candidate for the same replacement.
    fn share_ambiguity(&mut self, atoms: &[AtomId]) {
        for &a in atoms {
            self.mol.atom_mut(a).ambiguous_elements = Some(atoms.to_vec());
        }
    }

    fn remove_functional_atom(&mut self, atom: AtomId) -> Result<()> {
        let frag = self.mol.atom(atom).frag;
        let list = &mut self.mol.frag_mut(frag).functional_atoms;
        let at = list
            .iter()
            .rposition(|&a| a == atom)
            .ok_or_else(|| Error::new("Unable to find associated functional atom"))?;
        list.remove(at);
        Ok(())
    }

    fn take_charge(&mut self, from: AtomId, to: AtomId) {
        let (charge, protons) = {
            let a = self.mol.atom(from);
            (a.charge, a.protons)
        };
        let to = self.mol.atom_mut(to);
        to.charge = charge;
        to.protons = protons;
    }

    fn neutralise_charge(&mut self, atom: AtomId) {
        let a = self.mol.atom_mut(atom);
        a.charge = 0;
        a.protons = 0;
    }

    /// Carry the acidity and charge of `replaced` over to the replacement.
    fn move_functional_atoms(&mut self, replaced: AtomId, replacement: FragId) -> Result<()> {
        let atoms = self.mol.frag(replacement).atoms.clone();
        let terminal = *atoms.last().ok_or_else(missing)?;
        let chalcogen = is_chalcogen(self.mol.element(terminal));
        let original = self.mol.atom(replaced).frag;
        let functional = &mut self.mol.frag_mut(original).functional_atoms;
        if let Some(at) = functional.iter().rposition(|&a| a == replaced) {
            functional.remove(at);
            if (self.mol.incoming_valency(terminal) == 1 || atoms.len() == 1) && chalcogen {
                self.mol
                    .frag_mut(replacement)
                    .functional_atoms
                    .push(terminal);
                self.take_charge(replaced, terminal);
            }
            self.neutralise_charge(replaced);
        }
        if self.mol.atom(replaced).charge < 0
            && atoms.len() > 1
            && self.mol.incoming_valency(terminal) == 1
            && chalcogen
        {
            self.take_charge(replaced, terminal);
            self.neutralise_charge(replaced);
        }
        Ok(())
    }

    fn move_out_atoms(&mut self, replaced: AtomId, replacement: FragId) -> Result<()> {
        if self.mol.atom(replaced).out_valency <= 0 {
            return Ok(());
        }
        let original = self.mol.atom(replaced).frag;
        let terminal = *self
            .mol
            .frag(replacement)
            .atoms
            .last()
            .ok_or_else(missing)?;
        for i in (0..self.mol.frag(original).out_atoms.len()).rev() {
            let out = self.mol.frag(original).out_atoms[i].clone();
            if out.atom == replaced {
                self.mol.remove_out_atom(original, i);
                self.mol
                    .add_out_atom(replacement, terminal, out.valency, out.explicit);
            }
        }
        Ok(())
    }

    // ------------------------------------------------------------ infixes

    /// "butandithiate" multiplies the infix; "butandithione" the suffix.
    fn multiplied_infix(
        &mut self,
        suffixes: &mut Vec<NodeId>,
        suffix_frags: &mut Vec<FragId>,
        suffix: NodeId,
        transformations: &mut Vec<String>,
        available: usize,
    ) -> Result<()> {
        let tree = &self.mol.tree;
        let infix = tree.previous_sibling(suffix).ok_or_else(missing)?;
        // The infix is only left in place when it is ambiguous.
        if tree.name(infix) != "infix" {
            return Ok(());
        }
        let multiplier = tree
            .previous_sibling(infix)
            .filter(|&m| tree.name(m) == "multiplier")
            .ok_or_else(|| Error::new("Multiplier expected in front of ambiguous infix"))?;
        let value: usize = tree
            .attr(multiplier, "value")
            .and_then(|v| v.parse().ok())
            .filter(|&v| v <= 100)
            .ok_or_else(|| Error::new("Unreadable multiplier value"))?;
        if transformations.len() + value <= available + 1 {
            let first = transformations.first().cloned().ok_or_else(missing)?;
            for _ in 1..value {
                transformations.insert(0, first.clone());
            }
        } else {
            let locant = tree
                .previous_sibling(multiplier)
                .filter(|&l| tree.name(l) == "locant");
            let locants: Option<Vec<String>> =
                locant.map(|l| tree.value(l).split(',').map(str::to_string).collect());
            if let Some(locants) = &locants {
                if locants.len() != value {
                    return Err(Error::new(
                        "Multiplier/locant disagreement when multiplying infixed suffix",
                    ));
                }
                self.mol.tree.set_attr(suffix, "locant", locants[0].clone());
            }
            self.mol.tree.set_attr(suffix, "multiplied", "multiplied");
            for j in 1..value {
                let copy = self.mol.tree.deep_copy(suffix);
                let frag = self.mol.group_frag(suffix)?;
                let new = self.mol.copy_fragment(frag, 0)?;
                self.mol.group_frags.insert(copy, new);
                suffix_frags.push(new);
                self.mol.tree.insert_after(suffix, copy);
                suffixes.push(copy);
                if let Some(locants) = &locants {
                    self.mol.tree.set_attr(copy, "locant", locants[j].clone());
                }
            }
            if let Some(locant) = locant {
                self.mol.tree.detach(locant);
            }
        }
        self.mol.tree.detach(multiplier);
        self.mol.tree.detach(infix);
        Ok(())
    }

    /// `processInfixFunctionalReplacementNomenclature`.
    pub(crate) fn replace_by_infixes(
        &mut self,
        suffixes: &mut Vec<NodeId>,
        suffix_frags: &mut Vec<FragId>,
    ) -> Result<()> {
        let mut i = 0;
        while i < suffixes.len() {
            let suffix = suffixes[i];
            i += 1;
            let Some(infix) = self.mol.tree.attr(suffix, "infix").map(str::to_string) else {
                continue;
            };
            let mut target = self.mol.group_frag(suffix).ok();
            let tree = &self.mol.tree;
            if let Some(acid) =
                tree.previous_sibling_ignoring(suffix, &["multiplier", "infix", "suffix"])
                && tree.name(acid) == "group"
                && matches!(
                    tree.attr(acid, "type"),
                    Some("nonCarboxylicAcid" | "chalcogenAcidStem")
                )
            {
                target = Some(self.mol.group_frag(acid)?);
            }
            let target = target.ok_or_else(|| {
                Error::new("infix assigned to a suffix without a suffix fragment")
            })?;
            let mut transformations: Vec<String> = infix.split(';').map(str::to_string).collect();
            let atoms = self.mol.frag(target).atoms.clone();
            let mut oxygens = self.terminal_oxygens(&atoms)?;
            let available = oxygens.single.len() + oxygens.double.len();
            let first_available = if transformations[0].starts_with("-O-:") {
                oxygens.single.len()
            } else {
                available
            };
            self.multiplied_infix(
                suffixes,
                suffix_frags,
                suffix,
                &mut transformations,
                first_available,
            )?;
            // The transformations with the fewest choices go first.
            transformations.sort_by_key(|t| t.split(',').count());
            for transformation in &transformations {
                self.apply_infix(suffix, transformation, &mut oxygens, available)?;
            }
        }
        Ok(())
    }

    fn apply_infix(
        &mut self,
        suffix: NodeId,
        transformation: &str,
        oxygens: &mut Oxygens,
        available: usize,
    ) -> Result<()> {
        let Some((inputs, smiles)) = transformation.split_once(':') else {
            return Err(Error::new("Malformed infix transformation"));
        };
        let cannot = || cannot_modify(smiles);
        let (used, nitrido, ambiguous) = infix_oxygen(inputs, smiles, oxygens, available)?;
        let replacement = self.replacement_fragment(smiles, None)?;
        // The SMILES may state the bond order as an out atom.
        if !self.mol.frag(replacement).out_atoms.is_empty() {
            self.mol.remove_out_atom(replacement, 0);
        }
        let incoming = self.mol.first_atom(replacement)?;
        if self.mol.frag(replacement).atoms.len() == 1 && is_chalcogen(self.mol.element(incoming)) {
            self.take_charge(used, incoming);
        }
        self.move_functional_atoms(used, replacement)?;
        self.move_out_atoms(used, replacement)?;
        if nitrido {
            let bond = *self.mol.atom(used).bonds.first().ok_or_else(missing)?;
            self.mol.bond_mut(bond).order = 3;
            if oxygens.single.is_empty() {
                return Err(cannot());
            }
            let hydroxy = oxygens.single.remove(0);
            // Acyl and acylium suffixes convert OH groups to out atoms or charge later.
            // Unlike acid suffixes they don't register functional atoms here.
            let frag = self.mol.atom(hydroxy).frag;
            let deferred = self.mol.frag(frag).functional_atoms.is_empty()
                && self.mol.frag_type(frag) == "nonCarboxylicAcid"
                && self.rules_for(suffix, frag)?.iter().any(|rule| {
                    matches!(
                        rule.0,
                        "convertHydroxyGroupsToOutAtoms" | "convertHydroxyGroupsToPositiveCharge"
                    )
                });
            if !deferred {
                self.remove_functional_atom(hydroxy)?;
            }
            self.mol.remove_atom_and_bonds(hydroxy);
        }
        let earlier = self.mol.atom(used).ambiguous_elements.clone();
        let host = self.mol.atom(used).frag;
        self.mol.incorporate(replacement, host)?;
        self.mol.replace_with_existing_atom(used, incoming)?;
        if let Some(mut group) = earlier {
            // It was also a candidate for an earlier infix.
            group.retain(|&a| a != used && a != incoming);
            group.push(incoming);
            self.share_ambiguity(&group);
        }
        if ambiguous {
            self.share_infix_choice(incoming, oxygens);
        }
        Ok(())
    }

    fn share_infix_choice(&mut self, incoming: AtomId, oxygens: &Oxygens) {
        let mut group = Vec::new();
        let mut seen = HashSet::new();
        let candidates = std::iter::once(incoming)
            .chain(oxygens.double.iter().copied())
            .chain(oxygens.single.iter().copied());
        for atom in candidates {
            let others = self.mol.atom(atom).ambiguous_elements.clone();
            for a in std::iter::once(atom).chain(others.into_iter().flatten()) {
                if seen.insert(a) {
                    group.push(a);
                }
            }
        }
        self.share_ambiguity(&group);
    }

    // ------------------------------------------------------------ prefixes

    fn is_chalcogen_substituent(&self, group: NodeId) -> Result<bool> {
        let tree = &self.mol.tree;
        let hyphenated = tree
            .next_sibling(group)
            .is_some_and(|n| tree.name(n) == "hyphen");
        if !hyphenated || tree.previous_sibling(group).is_some() {
            return Ok(false);
        }
        let Some(previous) = previous_group(tree, group) else {
            return Ok(false);
        };
        if tree
            .next_sibling_named(previous, "suffix")
            .is_some_and(|s| self.mol.group_frags.contains_key(&s))
        {
            return Ok(false);
        }
        let frag = self.mol.group_frag(previous)?;
        Ok(self
            .mol
            .frag(frag)
            .atoms
            .iter()
            .any(|&a| self.mol.element(a) == 6))
    }

    fn blocks_prefix_replacement(&self, group: NodeId) -> bool {
        let tree = &self.mol.tree;
        let mut previous = tree.previous_sibling(group);
        while let Some(p) = previous {
            let skipped = tree.name(p) == "subtractivePrefix"
                || (tree.name(p) == "stereoChemistry"
                    && tree.attr(p, "type") == Some("carbohydrateConfigurationalPrefix"));
            if !skipped {
                break;
            }
            previous = tree.previous_sibling(p);
        }
        previous.is_some()
    }

    fn replacement_kind(&self, group: NodeId) -> Result<Option<Replacement>> {
        let tree = &self.mol.tree;
        let value = tree.value(group);
        let subtype = tree.attr(group, "subType");
        Ok(
            if (matches!(value.as_str(), "thio" | "seleno" | "telluro")
                && !self.is_chalcogen_substituent(group)?)
                || value == "thiono"
            {
                Some(Replacement::Chalcogen)
            } else if subtype == Some("halideOrPseudoHalide") {
                Some(Replacement::Halide)
            } else if subtype == Some("dedicatedFunctionalReplacementPrefix") {
                Some(Replacement::Dedicated)
            } else if value == "hydrazono" {
                Some(Replacement::Hydrazono)
            } else if value == "peroxy" {
                Some(Replacement::Peroxy)
            } else {
                None
            },
        )
    }

    /// `processPrefixFunctionalReplacementNomenclature`: whether any prefix
    /// was used up, taking its substituent with it.
    pub(crate) fn replace_by_prefixes(
        &mut self,
        groups: &mut Vec<NodeId>,
        substituents: &mut Vec<NodeId>,
    ) -> Result<bool> {
        let before = groups.len();
        for i in (0..before).rev() {
            let Some(&group) = groups.get(i) else {
                continue;
            };
            self.replace_by_prefix(group, groups, substituents)?;
        }
        Ok(groups.len() != before)
    }

    fn replace_by_prefix(
        &mut self,
        group: NodeId,
        groups: &mut Vec<NodeId>,
        substituents: &mut Vec<NodeId>,
    ) -> Result<()> {
        let Some(kind) = self.replacement_kind(group)? else {
            return Ok(());
        };
        let prefix = self.mol.tree.value(group);
        let tree = &self.mol.tree;
        let substituent = tree.parent(group).ok_or_else(missing)?;
        let Some(next) = tree
            .next_sibling(substituent)
            .filter(|&n| matches!(tree.name(n), "root" | "substituent"))
        else {
            if kind == Replacement::Dedicated {
                return Err(misplaced(&prefix));
            }
            return Ok(());
        };
        let target = tree.first_child_named(next, "group").ok_or_else(missing)?;
        if self.blocks_prefix_replacement(target) {
            // Not as in 2,2'-thiodipyran.
            if kind == Replacement::Dedicated {
                return Err(misplaced(&prefix));
            }
            return Ok(());
        }
        let Some((locant, multiplier, count)) = self.prefix_locant(group, kind, &prefix)? else {
            return Ok(());
        };
        let tree = &self.mol.tree;
        let smiles = tree.attr(group, "value").unwrap_or("").to_string();
        let acid = tree.attr(target, "type") == Some("nonCarboxylicAcid");
        let prefixed = Prefixed {
            group,
            target,
            next,
            kind,
            locant,
            count,
        };
        let replaced = self.perform_prefix_replacement(&prefixed, &prefix, &smiles, acid)?;
        if replaced == 0 {
            return Ok(());
        }
        let frag = self.mol.group_frag(group)?;
        self.mol.remove_fragment(frag)?;
        self.mol.tree.detach(group);
        groups.retain(|&g| g != group);
        // A locant may have to move on.
        for child in self
            .mol
            .tree
            .children(substituent)
            .to_vec()
            .into_iter()
            .rev()
        {
            self.mol.tree.detach(child);
            self.mol.tree.insert_child(next, 0, child);
        }
        substituents.retain(|&s| s != substituent);
        self.mol.tree.detach(substituent);
        if replaced > 1
            && let Some(multiplier) = multiplier
        {
            self.mol.tree.detach(multiplier);
        }
        Ok(())
    }

    fn perform_prefix_replacement(
        &mut self,
        prefixed: &Prefixed,
        prefix: &str,
        smiles: &str,
        acid: bool,
    ) -> Result<usize> {
        let &Prefixed {
            group,
            target,
            next,
            kind,
            locant,
            count,
        } = prefixed;
        let replaced = match kind {
            Replacement::Chalcogen => self.chalcogen_replacement(target, locant, count, smiles)?,
            Replacement::Peroxy => {
                if self.mol.tree.name(next) == "substituent" {
                    return Ok(0);
                }
                self.peroxy_replacement(target, locant, count)?
            }
            Replacement::Dedicated => {
                if !acid && !(self.mol.tree.value(target) == "form" && prefix == "imido") {
                    return Err(misplaced(prefix));
                }
                let replaced = self.acid_replacement(target, locant, count, smiles)?;
                if replaced == 0 {
                    return Err(misplaced(prefix));
                }
                replaced
            }
            Replacement::Hydrazono | Replacement::Halide => {
                let frag = self.mol.group_frag(target)?;
                let own = self.mol.group_frag(group)?;
                let needed = self
                    .mol
                    .frag(own)
                    .out_atoms
                    .first()
                    .ok_or_else(missing)?
                    .valency;
                if !acid || self.enough_hydrogen(frag, needed, locant)? {
                    return Ok(0);
                }
                self.acid_replacement(target, locant, count, smiles)?
            }
        };
        Ok(replaced)
    }

    /// The locant, multiplier and count in front of a replacement prefix.
    fn prefix_locant(
        &self,
        group: NodeId,
        kind: Replacement,
        prefix: &str,
    ) -> Result<Option<PrefixLocant>> {
        let tree = &self.mol.tree;
        let (mut locant, mut multiplier) = (None, None);
        let mut count = 1;
        if let Some(before_group) = tree.previous_sibling(group) {
            let possible = if tree.name(before_group) == "multiplier" {
                count = tree
                    .attr(before_group, "value")
                    .and_then(|v| v.parse().ok())
                    .ok_or_else(|| Error::new("Unreadable multiplier value"))?;
                multiplier = Some(before_group);
                tree.previous_sibling(before_group)
            } else {
                Some(before_group)
            };
            if let Some(l) = possible
                && tree.name(l) == "locant"
                && tree.attr(l, "type").is_none()
            {
                if tree.value(l).split(',').count() == count {
                    locant = Some(l);
                } else if count > 1 {
                    if kind == Replacement::Dedicated {
                        return Err(misplaced(prefix));
                    }
                    return Ok(None);
                }
            }
        }
        Ok(Some((locant, multiplier, count)))
    }

    /// Whether the acid could instead take the group as a substituent.
    fn enough_hydrogen(&self, acid: FragId, needed: i32, locant: Option<NodeId>) -> Result<bool> {
        let fragment = self.mol.frag(acid);
        let fallback = match fragment.default_in_atom {
            Some(atom) => atom,
            None => self.mol.first_atom(acid)?,
        };
        let mut atoms = Vec::new();
        match locant {
            Some(locant) => {
                for l in self.mol.tree.value(locant).split(',') {
                    match self.mol.atom_by_locant(acid, l) {
                        Some(atom) => atoms.push(atom),
                        None => {
                            atoms = vec![fallback];
                            break;
                        }
                    }
                }
            }
            None => atoms.push(fallback),
        }
        Ok(atoms
            .iter()
            .all(|&a| self.mol.substitutable_hydrogens(a) >= needed))
    }

    // ------------------------------------------------------- oxygen search

    fn suffix_fragments_after(&self, group: NodeId) -> Vec<(NodeId, FragId)> {
        let tree = &self.mol.tree;
        let mut found = Vec::new();
        let mut current = group;
        while let Some(next) = tree.next_sibling_named(current, "suffix") {
            if let Some(&frag) = self.mol.group_frags.get(&next) {
                found.push((next, frag));
            }
            current = next;
        }
        found
    }

    fn functional_oxygens(&self, frag: FragId) -> Vec<AtomId> {
        self.mol
            .frag(frag)
            .functional_atoms
            .iter()
            .copied()
            .filter(|&a| self.mol.element(a) == OXYGEN)
            .collect()
    }

    fn oxygens_in(&self, frag: FragId) -> Vec<AtomId> {
        self.mol
            .frag(frag)
            .atoms
            .iter()
            .copied()
            .filter(|&a| self.mol.element(a) == OXYGEN)
            .collect()
    }

    /// Oxygens of the suffixes of an acid, else of the group itself.
    fn acid_oxygens(&self, group: NodeId) -> Result<Vec<AtomId>> {
        let acid_stem = self.mol.tree.attr(group, "type") == Some("acidStem");
        let mut found = Vec::new();
        for (suffix, frag) in self.suffix_fragments_after(group) {
            if !self.mol.frag(frag).functional_atoms.is_empty()
                || acid_stem
                || self.mol.tree.attr(suffix, "value") == Some("aldehyde")
            {
                found.extend(self.oxygens_in(frag));
            }
        }
        if found.is_empty() {
            found = self.oxygens_in(self.mol.group_frag(group)?);
        }
        Ok(found)
    }

    fn numeric_locant_atom(&self, start: AtomId) -> Option<AtomId> {
        let mut stack = vec![start];
        let mut visited = HashSet::new();
        while let Some(current) = stack.pop() {
            visited.insert(current);
            for neighbour in self.mol.neighbours(current) {
                if visited.contains(&neighbour) {
                    continue;
                }
                if self
                    .mol
                    .atom(neighbour)
                    .locants()
                    .iter()
                    .any(|l| l.starts_with(|c: char| c.is_ascii_digit()))
                {
                    return Some(neighbour);
                }
                stack.push(neighbour);
            }
        }
        None
    }

    fn oxygens_with_locants(&self, locant: NodeId, oxygens: &[AtomId]) -> Vec<AtomId> {
        let text = self.mol.tree.value(locant);
        let wanted: Vec<&str> = text.split(',').collect();
        let all_p = wanted.iter().all(|&l| l == "P");
        let named = |atom: AtomId| {
            self.mol
                .atom(atom)
                .locants()
                .iter()
                .any(|l| wanted.contains(&l.as_str()))
        };
        oxygens
            .iter()
            .copied()
            .filter(|&atom| {
                if !self.mol.atom(atom).locants().is_empty() {
                    named(atom)
                } else if all_p {
                    self.mol
                        .neighbours(atom)
                        .iter()
                        .any(|&n| self.mol.element(n) == PHOSPHORUS)
                } else {
                    self.numeric_locant_atom(atom).is_some_and(named)
                }
            })
            .collect()
    }

    // ------------------------------------------------- performing replacement

    fn chalcogen_replacement(
        &mut self,
        group: NodeId,
        locant: Option<NodeId>,
        mut count: usize,
        smiles: &str,
    ) -> Result<usize> {
        let mut oxygens = self.acid_oxygens(group)?;
        if let Some(locant) = locant {
            let named = self.oxygens_with_locants(locant, &oxygens);
            if named.len() < count {
                count = 1;
            } else {
                self.mol.tree.detach(locant);
                oxygens = named;
            }
        }
        let (smiles, double_only) = match smiles.strip_prefix('=') {
            Some(rest) => (rest, true),
            None => (smiles, false),
        };
        let shape = |a: AtomId| (self.mol.atom(a).bonds.len(), self.mol.incoming_valency(a));
        let shapes: &[(usize, i32)] = if double_only {
            &[(1, 2)]
        } else {
            &[(1, 2), (1, 1), (2, 2)]
        };
        let replaceable: Vec<AtomId> = shapes
            .iter()
            .flat_map(|&wanted| oxygens.iter().copied().filter(move |&a| shape(a) == wanted))
            .collect();
        if count > 1 && replaceable.len() < count {
            count = 1;
        }
        if replaceable.len() < count {
            return Ok(0);
        }
        for &atom in &replaceable[..count] {
            self.mol.replace_atom_with_smiles(atom, smiles)?;
        }
        // Which oxygen was meant is often settled later: S-methyl thioacetate.
        if replaceable.len() != count {
            self.share_ambiguity(&replaceable);
        }
        Ok(count)
    }

    fn peroxy_replacement(
        &mut self,
        group: NodeId,
        locant: Option<NodeId>,
        mut count: usize,
    ) -> Result<usize> {
        let frag = self.mol.group_frag(group)?;
        let mut oxygens: Vec<AtomId> = self
            .suffix_fragments_after(group)
            .into_iter()
            .flat_map(|(_, f)| self.functional_oxygens(f))
            .collect();
        if oxygens.is_empty() {
            oxygens = self
                .oxygens_in(frag)
                .into_iter()
                .filter(|&a| {
                    self.mol.atom(a).bonds.len() == 2
                        && self.mol.atom(a).charge == 0
                        && self.mol.incoming_valency(a) == 2
                })
                .collect();
            oxygens.extend(self.functional_oxygens(frag));
        }
        if let Some(locant) = locant {
            let named = self.oxygens_with_locants(locant, &oxygens);
            if named.len() < count {
                count = 1;
            } else {
                self.mol.tree.detach(locant);
                oxygens = named;
            }
        }
        if count > 1 && oxygens.len() < count {
            count = 1;
        }
        if oxygens.len() < count {
            return Ok(0);
        }
        for &oxygen in &oxygens[..count] {
            let host = self.mol.group_frag(group)?;
            if self.mol.atom(oxygen).bonds.len() == 2 {
                let new = self.replacement_fragment("O", None)?;
                let added = self.mol.first_atom(new)?;
                let bond = self.mol.atom(oxygen).bonds[0];
                let neighbour = self.mol.bond(bond).other(oxygen);
                self.mol.incorporate(new, host)?;
                self.mol.create_bond(neighbour, added, 1)?;
                self.mol.create_bond(added, oxygen, 1)?;
                self.mol.remove_bond(bond);
            } else {
                let new = self.replacement_fragment("OO", None)?;
                let first = self.mol.first_atom(new)?;
                self.move_functional_atoms(oxygen, new)?;
                self.mol.incorporate(new, host)?;
                self.mol.replace_with_existing_atom(oxygen, first)?;
            }
        }
        Ok(count)
    }

    fn acid_replacement(
        &mut self,
        group: NodeId,
        locant: Option<NodeId>,
        mut count: usize,
        smiles: &str,
    ) -> Result<usize> {
        let order = match smiles.chars().next() {
            Some('-') => 1,
            Some('=') => 2,
            Some('#') => 3,
            _ => return Err(Error::new("Unexpected valency on replacement fragment")),
        };
        let smiles = &smiles[1..];
        let (oxygens, mut terminal) = self.oxygens_to_replace(group, locant, &mut count, order)?;
        if count > 1 && oxygens.len() < count {
            count = 1;
        }
        if oxygens.len() < count {
            return Ok(0);
        }
        for &atom in &oxygens[..count] {
            self.replace_acid_oxygen(atom, smiles, order, &mut terminal)?;
        }
        Ok(count)
    }
    /// The oxygens a replacement of bond order `order` may take, and which of
    /// the candidates are terminal. Lowers `count` if the locant belongs to
    /// something else.
    fn oxygens_to_replace(
        &mut self,
        group: NodeId,
        locant: Option<NodeId>,
        count: &mut usize,
        order: u8,
    ) -> Result<(Vec<AtomId>, Oxygens)> {
        let mut oxygens = self.acid_oxygens(group)?;
        if let Some(locant) = locant {
            let mut named = self.oxygens_with_locants(locant, &oxygens);
            let terminal = self.terminal_oxygens(&named)?;
            if order == 1 {
                named.retain(|a| !terminal.double.contains(a));
            } else if order == 2 {
                named.retain(|a| !terminal.single.contains(a));
            }
            if named.len() < *count {
                *count = 1;
            } else {
                self.mol.tree.detach(locant);
                oxygens = named;
            }
        }
        let terminal = self.terminal_oxygens(&oxygens)?;
        match order {
            1 => oxygens.retain(|a| !terminal.double.contains(a)),
            2 => {
                oxygens.retain(|a| !terminal.single.contains(a) && !terminal.double.contains(a));
                oxygens.extend(&terminal.double);
            }
            _ => {
                if terminal.single.is_empty() || terminal.double.is_empty() {
                    return Err(Error::new(
                        "Both a -OH and =O are required for nitrido prefix functional replacement",
                    ));
                }
                oxygens.retain(|a| !terminal.single.contains(a));
            }
        }
        Ok((oxygens, terminal))
    }
    fn replace_acid_oxygen(
        &mut self,
        atom: AtomId,
        smiles: &str,
        order: u8,
        terminal: &mut Oxygens,
    ) -> Result<()> {
        let host = self.mol.atom(atom).frag;
        let token = self.mol.frag(host).token;
        let new = self.replacement_fragment(smiles, Some(token))?;
        let first = self.mol.first_atom(new)?;
        if order == 3 {
            let bond = *self.mol.atom(atom).bonds.first().ok_or_else(missing)?;
            self.mol.bond_mut(bond).order = 3;
            if terminal.single.is_empty() {
                return Err(missing());
            }
            let hydroxy = terminal.single.remove(0);
            self.remove_functional_atom(hydroxy)?;
            self.mol.remove_atom_and_bonds(hydroxy);
        }
        if order == 1 {
            self.move_functional_atoms(atom, new)?;
        }
        self.move_out_atoms(atom, new)?;
        self.mol.incorporate(new, host)?;
        self.mol.replace_with_existing_atom(atom, first)?;
        Ok(())
    }

    // ------------------------------------------------- acid replacing words

    /// `processAcidReplacingFunctionalClassNomenclature`: "acetic acid
    /// hydrazide".
    pub(crate) fn replace_acid_oxygens_by_words(
        &mut self,
        root: NodeId,
        word: NodeId,
    ) -> Result<()> {
        if self.word_rule != "acidReplacingFunctionalGroup" {
            return Ok(());
        }
        let tree = &self.mol.tree;
        let rule = tree.parent(word).ok_or_else(missing)?;
        let [first, others @ ..] = tree.children(rule) else {
            return Ok(());
        };
        if *first != word {
            return Ok(());
        }
        let others = others.to_vec();
        for other in others {
            let tree = &self.mol.tree;
            match (tree.name(other), tree.attr(other, "type")) {
                ("word", Some("full")) => self.acid_replacing_word(root, other)?,
                ("word", Some("functionalTerm")) => self.acid_replacing_term(root, other)?,
                _ => return Err(Error::new("Problem with acidReplacingFunctionalGroup rule")),
            }
        }
        Ok(())
    }

    /// Oxygens of an acid that a following word may replace.
    fn replaceable_oxygens(&self, group: NodeId) -> Result<Vec<AtomId>> {
        let mut found: Vec<AtomId> = self
            .suffix_fragments_after(group)
            .into_iter()
            .flat_map(|(_, f)| self.functional_oxygens(f))
            .collect();
        if found.is_empty() {
            found = self.functional_oxygens(self.mol.group_frag(group)?);
        }
        if found.is_empty() {
            let mut current = group;
            while let Some(next) = self
                .mol
                .tree
                .next_sibling_named(current, "conjunctiveSuffixGroup")
            {
                found.extend(self.functional_oxygens(self.mol.group_frag(next)?));
                current = next;
            }
        }
        Ok(found)
    }

    fn take_oxygen(&self, oxygens: &mut Vec<AtomId>, locant: Option<&str>) -> Result<AtomId> {
        let Some(locant) = locant else {
            if oxygens.is_empty() {
                return Err(Error::new("Insufficient oxygen to replace"));
            }
            return Ok(oxygens.remove(0));
        };
        let at = oxygens
            .iter()
            .position(|&a| self.mol.atom_has_locant(a, locant))
            .or_else(|| {
                oxygens
                    .iter()
                    .position(|&a| self.mol.depth_first_non_suffix_locant(a, locant).is_some())
            })
            .ok_or_else(|| Error::new(format!("Failed to find acid group at locant: {locant}")))?;
        Ok(oxygens.remove(at))
    }

    fn acid_replacing_word(&mut self, root: NodeId, word: NodeId) -> Result<()> {
        let locant = self.mol.tree.attr(word, "locant").map(str::to_string);
        let group = self.right_most_group(word)?;
        let name = self.mol.tree.value(group);
        let frag = self.mol.group_frag(group)?;
        let parent = self.mol.tree.parent(group).ok_or_else(missing)?;
        if self.mol.tree.children(parent).len() != 1 {
            return Err(Error::new(format!("Unexpected qualifier to: {name}")));
        }
        let acid = self
            .mol
            .tree
            .first_child_named(root, "group")
            .ok_or_else(missing)?;
        let mut oxygens = self.replaceable_oxygens(acid)?;
        if oxygens.is_empty() {
            return Err(Error::new(format!(
                "Insufficient oxygen to replace with {name}s"
            )));
        }
        if name == "amide" || name == "amid" {
            let &[nitrogen] = self.mol.frag(frag).atoms.as_slice() else {
                return Err(Error::new("Amide not found where expected"));
            };
            self.neutralise_charge(nitrogen);
            self.mol.clear_locants(nitrogen);
            self.mol.add_locant(nitrogen, "N");
        }
        let chosen = self.take_oxygen(&mut oxygens, locant.as_deref())?;
        let first = self.mol.first_atom(frag)?;
        // The oxygen's fragment is asked before it goes.
        self.remove_functional_atom(chosen)?;
        self.mol.replace_with_existing_atom(chosen, first)?;
        Ok(())
    }

    fn acid_replacing_term(&mut self, root: NodeId, word: NodeId) -> Result<()> {
        let term = self.acid_replacing_qualifiers(word)?;
        let AcidReplacingTerm {
            group,
            count,
            locants,
        } = term;
        let name = self.mol.tree.value(group);
        let acid = self
            .mol
            .tree
            .first_child_named(root, "group")
            .ok_or_else(missing)?;
        let mut oxygens = self.replaceable_oxygens(acid)?;
        if count > oxygens.len() {
            return Err(Error::new("Insufficient oxygen to replace with nitrogen"));
        }
        let locant = |i: usize| -> Result<Option<&str>> {
            match &locants {
                Some(list) => list
                    .get(i)
                    .map(|l| Some(l.as_str()))
                    .ok_or_else(|| Error::new("Too few locants for the multiplier")),
                None => Ok(None),
            }
        };
        if name == "amide" || name == "amid" {
            for i in 0..count {
                let oxygen = self.take_oxygen(&mut oxygens, locant(i)?)?;
                self.remove_functional_atom(oxygen)?;
                self.mol.atom_mut(oxygen).element = 7;
            }
            return Ok(());
        }
        self.replace_oxygens_with_group(group, acid, count, &mut oxygens, locant)
    }
    fn replace_oxygens_with_group<'a>(
        &mut self,
        group: NodeId,
        acid: NodeId,
        count: usize,
        oxygens: &mut Vec<AtomId>,
        locant: impl Fn(usize) -> Result<Option<&'a str>>,
    ) -> Result<()> {
        let smiles = self.mol.tree.attr(group, "value").unwrap_or("").to_string();
        let labels = self
            .mol
            .tree
            .attr(group, "labels")
            .unwrap_or("none")
            .to_string();
        let token = self.mol.detached_token("suffix", "");
        let replacing = self.mol.build_smiles(&smiles, token, &labels)?;
        let acid_frag = self.mol.group_frag(acid)?;
        if self.mol.atom_by_locant(acid_frag, "2").is_some() {
            // The acid's numeric locants are preferred.
            for atom in self.mol.frag(replacing).atoms.clone() {
                self.mol.clear_locants(atom);
            }
        }
        let first_oxygen = self.take_oxygen(oxygens, locant(0)?)?;
        let host = self.mol.atom(first_oxygen).frag;
        let first = self.mol.first_atom(replacing)?;
        let mut copies = Vec::new();
        for i in 1..count {
            copies.push(self.mol.copy_fragment(replacing, i)?);
        }
        self.remove_functional_atom(first_oxygen)?;
        self.mol.replace_with_existing_atom(first_oxygen, first)?;
        for (i, copy) in copies.into_iter().enumerate() {
            let oxygen = self.take_oxygen(oxygens, locant(i + 1)?)?;
            let host = self.mol.atom(oxygen).frag;
            let first = self.mol.first_atom(copy)?;
            self.remove_functional_atom(oxygen)?;
            self.mol.replace_with_existing_atom(oxygen, first)?;
            self.mol.incorporate(copy, host)?;
        }
        self.mol.incorporate(replacing, host)?;
        Ok(())
    }
    /// The functional group of an acid replacing term with its multiplier and
    /// locants, which are removed from the tree.
    fn acid_replacing_qualifiers(&mut self, word: NodeId) -> Result<AcidReplacingTerm> {
        let tree = &self.mol.tree;
        let term = tree
            .first_child_named(word, "functionalTerm")
            .ok_or_else(|| Error::new("functionalTerm word not found where expected"))?;
        let group = tree
            .first_child_named(term, "functionalGroup")
            .ok_or_else(missing)?;
        let mut before = tree.previous_sibling(group);
        let mut count = 1;
        let mut locants: Option<Vec<String>> = None;
        if let Some(m) = before
            && tree.name(m) == "multiplier"
        {
            count = tree
                .attr(m, "value")
                .and_then(|v| v.parse().ok())
                .filter(|&v: &usize| v <= 100)
                .ok_or_else(|| Error::new("Unreadable multiplier value"))?;
            self.mol.tree.detach(m);
            before = self.mol.tree.previous_sibling(group);
        }
        if let Some(l) = before {
            let tree = &self.mol.tree;
            if tree.name(l) != "locant" {
                return Err(Error::new(
                    "Unexpected qualifier to acidReplacingFunctionalGroup functionalTerm",
                ));
            }
            let text = tree.value(l);
            let text = text.strip_suffix('-').unwrap_or(&text);
            locants = Some(text.split(',').map(str::to_string).collect());
            self.mol.tree.detach(l);
        }
        if self.mol.tree.children(term).len() != 1 {
            return Err(Error::new(
                "Unexpected qualifier to acidReplacingFunctionalGroup functionalTerm",
            ));
        }
        Ok(AcidReplacingTerm {
            group,
            count,
            locants,
        })
    }
}
